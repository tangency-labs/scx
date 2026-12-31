// Written for solidcorex. Apache-2.0.
//! Crumbs of a face taken to a corner (PF10170; Brett's 12-12 sub-resolution ruling: under the
//! resolution is gone, with a warning, never refused).
//!
//! A tool's flat side may lie on a flat side of its target and stand up to the resolution off it: a
//! trim whose side is at `1e-5` over a box's bottom. The two bodies' corners there are then up to
//! `sqrt(2)` resolutions apart, two places to the merge ([`crate::points`]), though the tool's corner
//! lies on two of the box's edges, each less than the resolution from the box's corner. The box's
//! third face there is left with a crumb between the two corners, bounded by those two pieces of
//! edge alone. No body holds an edge that short, so the finish refused the whole result
//! ([`crate::error::BooleanRefusal::ShorterThanResolution`]). The two pieces part by more than the resolution at
//! their ends, so they are no lens either ([`super::lens`]).
//!
//! A crumb is a plane face of the result with one loop, no edge of it reaching farther than twice the
//! resolution, and one at least that the finish refuses as too short ([`Draft::edge_short`]). Not every
//! one: a side at the resolution itself is over it or not by its last bits. A result without a short edge
//! is not touched, and the lenses are taken first ([`super::lens`]), so only a result the finish would
//! refuse changes. Crumbs that meet, along an edge or at a corner, go together or not at all, so no order
//! of the faces counts. They go to one vertex where
//!
//! - they are one patch without a hole, and not a body's whole boundary (its corners less its edges
//!   plus its faces are 1);
//! - all their edges, each enclosed along its whole length, and the ends of the other edges there lie
//!   within the resolution of the vertex: a spread of twice it, the merge's own cap. Both are enclosed
//!   against the vertex with every rounding counted ([`enclosed`]), and what that leaves open is refused;
//! - every loop beside them keeps at least three edges the finish takes, and passes the vertex once.
//!   So a wall that is thin all along, whose sides would close up, is refused as before (`PF1574`);
//! - no other vertex is within the coincidence of the new one.
//!
//! Else nothing is changed, and the finish refuses the result. The vertex records how far the farthest
//! of what it stands for is, and the removal is named and recorded as a corner's is
//! ([`Imprint::record_reached`](crate::imprint::Imprint::record_reached)).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Raise, Removal, Warning, WarningKind};
use scx_brep::{Document, Draft, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::frame::Sense;
use scx_num::interval::round_up;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::defect;
use crate::enclosed;
use crate::error::BooleanError;
use crate::imprint::ball_removed;

/// The fewest edges a loop beside a crumb keeps.
const LEAST: usize = 3;

/// Takes every crumb of `draft` that may go to a corner there (module docs). Gives each face gone with a face beside
/// it, and adds the warnings. One with an edge the operation `raised` stays: the report names that edge.
///
/// # Errors
///
/// The budget out, a stop asked, and a draft that does not hold its own entities (a defect).
// perf: the distance of its two vertices for each edge, a stop asked for between them; the finish's measure of an
// edge only where that is within their reach. From there on one unit of work for each edge measured, each use and vertex read, and
// those of [`Curve::walk_hull`](scx_curve::Curve::walk_hull) for each piece of a hull, taken before it is made. Crumbs are joined by their vertices and each is read with the edges at its own, so many
// crumbs apart cost a multiple of their number, but for the loops they share.
pub(super) fn close(
    draft: &mut Draft,
    doc: Document,
    raised: &[Raise],
    warnings: &mut Vec<Warning>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, FaceId>, BooleanError> {
    let mut gone = BTreeMap::new();
    let short = short_edges(draft, doc, budget, stop)?;
    let patches = patches(draft, &short, doc, budget, stop)?;
    if patches.is_empty() {
        return Ok(gone);
    }
    let around = Around::of(draft, budget, stop)?;
    let raised: BTreeSet<EdgeId> = raised
        .iter()
        .filter_map(|r| match r.entity {
            Entity::Edge(e) => Some(e),
            _ => None,
        })
        .collect();
    for faces in patches {
        stop.check()?;
        let Some(patch) = Patch::read(draft, faces, (&short, &around), doc, budget, stop)? else {
            continue;
        };
        if !patch.edges.is_disjoint(&raised) {
            continue;
        }
        let across = *patch.beside.first().ok_or_else(defect)?;
        gone.extend(patch.faces.iter().map(|&f| (f, across)));
        patch.close(draft, doc, warnings, budget, stop)?;
    }
    Ok(gone)
}

/// `n` units of work.
pub(super) fn units(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

/// The accuracy vertex `v` records, in mm.
fn accuracy(draft: &Draft, v: VertexId) -> Option<f64> {
    let rec = draft.vertex(v)?.record();
    Some(rec.accuracy.as_deref().map_or(0.0, |a| a.acc.length().mm()))
}

/// The edges between two vertices that the finish refuses as too short.
fn short_edges(
    draft: &Draft,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, BooleanError> {
    let zone = doc.resolution().zone().mm();
    let near = |e: &scx_brep::Edge<'_, scx_brep::Drafting<'_>>| -> Option<bool> {
        let geom = e.geometry();
        let [a, b] = geom.ends;
        let (p, q) = (draft.vertex(a)?.point(), draft.vertex(b)?.point());
        let own = geom.accuracy.as_deref();
        let own = own.map_or(0.0, |r| r.acc.length().mm()).max(zone);
        // the edge's ends stand off its vertices by no more than their records and its own
        let off = accuracy(draft, a)?.max(zone) + accuracy(draft, b)?.max(zone);
        Some(a != b && p.distance(q) <= 3.0 * own + off)
    };
    let mut out = BTreeSet::new();
    let mut at = None;
    for e in draft.edges() {
        stop.check()?;
        if near(&e) == Some(true) {
            budget.charge(1)?;
            // No rounding makes the bar longer than at the origin: an edge past it there is long enough.
            // perf: so the pass over the vertices is for a body with an edge about the resolution long.
            if draft.edge_short(e.id(), &doc, [0.0; 3]).is_none() {
                continue;
            }
            let at = if let Some(at) = at {
                at
            } else {
                *at.insert(draft.farthest_vertex(|n| {
                    stop.check()?;
                    // one by one: a budget that ends here is not left far past its limit for places not read
                    (0..n).try_for_each(|_| budget.charge(1).map_err(BooleanError::from))
                })?)
            };
            if draft.edge_short(e.id(), &doc, at).is_some() {
                out.insert(e.id());
            }
        }
    }
    Ok(out)
}

/// Whether `x` is over `limit`; not a number is.
fn past(x: f64, limit: f64) -> bool {
    x.is_nan() || x > limit
}

/// The vertices of `edges`.
fn ends_of(draft: &Draft, edges: impl IntoIterator<Item = EdgeId>) -> BTreeSet<VertexId> {
    edges
        .into_iter()
        .filter_map(|e| draft.edge(e))
        .flat_map(|e| e.geometry().ends)
        .collect()
}

/// Whether `edge` stays within twice the resolution of its start, as its hull reads: whether a crumb goes is
/// decided by [`Patch::read`], this only leaves out what cannot.
fn small(
    draft: &Draft,
    edge: EdgeId,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    budget.charge(1)?;
    let Some(e) = draft.edge(edge) else {
        return Ok(false);
    };
    let Some(EdgeShape::Curve { curve, interval }) = e.shape() else {
        return Ok(false);
    };
    let from = curve.point(interval.min());
    let reach = 2.0 * doc.resolution().zone().mm();
    // its far end first, which leaves out most without a hull
    if past(curve.point(interval.max()).distance(from), reach) {
        return Ok(false);
    }
    let over = (interval.min(), interval.max());
    let within = enclosed::walk(curve, over, budget, stop, |hull, _| {
        hull.iter().all(|p| p.distance(from) <= reach)
    })?;
    Ok(within == Some(true))
}

/// The plane faces bounded by one loop of small edges, one of them `short`, those that meet at a vertex
/// together, however many lie between them.
fn patches(
    draft: &Draft,
    short: &BTreeSet<EdgeId>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<BTreeSet<FaceId>>, BooleanError> {
    let beside: BTreeSet<FaceId> = short
        .iter()
        .filter_map(|&e| draft.edge(e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect();
    let mut crumbs: Vec<FaceId> = Vec::new();
    // the crumb each was joined to, itself for the first of its patch; and the first crumb at each vertex
    let mut joined: Vec<usize> = Vec::new();
    let mut at: BTreeMap<VertexId, usize> = BTreeMap::new();
    'faces: for f in beside {
        stop.check()?;
        let Some(face) = draft.face(f) else {
            continue;
        };
        let [one] = face.record().loops.as_slice() else {
            continue;
        };
        if !matches!(face.surface(), Surface::Plane(_)) {
            continue;
        }
        for u in &one.uses {
            if !small(draft, u.edge, doc, budget, stop)? {
                continue 'faces;
            }
        }
        let k = crumbs.len();
        crumbs.push(f);
        joined.push(k);
        for v in ends_of(draft, one.uses.iter().map(|u| u.edge)) {
            budget.charge(1)?;
            let first = *at.entry(v).or_insert(k);
            scx_base::union_find::join(&mut joined, first, k);
        }
    }
    let mut out: BTreeMap<usize, BTreeSet<FaceId>> = BTreeMap::new();
    for (k, f) in crumbs.into_iter().enumerate() {
        out.entry(scx_base::union_find::root(&mut joined, k))
            .or_default()
            .insert(f);
    }
    Ok(out.into_values().collect())
}

/// The draft's edges by vertex and its vertices by place, read once for all the patches.
struct Around {
    edges: BTreeMap<VertexId, Vec<EdgeId>>,
    /// Each vertex with its x, in order of x.
    along_x: Vec<(f64, VertexId)>,
    /// The widest accuracy a vertex records, in mm.
    widest: f64,
}

impl Around {
    fn of(draft: &Draft, budget: &mut Budget, stop: &Stop) -> Result<Self, BooleanError> {
        let mut edges: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for e in draft.edges() {
            stop.check()?;
            budget.charge(1)?;
            let [a, b] = e.geometry().ends;
            edges.entry(a).or_default().push(e.id());
            if a != b {
                edges.entry(b).or_default().push(e.id());
            }
        }
        let mut along_x = Vec::new();
        let mut widest = 0.0_f64;
        for v in draft.vertices() {
            stop.check()?;
            budget.charge(1)?;
            along_x.push((v.point().x, v.id()));
            widest = widest.max(accuracy(draft, v.id()).unwrap_or(0.0));
        }
        along_x.sort_by(|a, b| a.0.total_cmp(&b.0));
        Ok(Self {
            edges,
            along_x,
            widest,
        })
    }

    /// The edges with an end at one of `corners`. A patch closed since moves an edge's end to another vertex
    /// of the same patch, and no two patches share one, so what this read of the others still holds.
    fn at(&self, corners: &BTreeSet<VertexId>) -> BTreeSet<EdgeId> {
        let of = corners.iter().filter_map(|v| self.edges.get(v));
        of.flatten().copied().collect()
    }

    /// The vertices whose x was within `reach` of `x`.
    fn near(&self, x: f64, reach: f64) -> impl Iterator<Item = VertexId> + '_ {
        let from = self.along_x.partition_point(|v| v.0 < x - reach);
        let rest = self.along_x.get(from..).unwrap_or(&[]).iter();
        rest.take_while(move |v| !past(v.0, x + reach)).map(|v| v.1)
    }
}

/// Crumbs that meet, and the vertex they go to.
struct Patch {
    faces: BTreeSet<FaceId>,
    edges: BTreeSet<EdgeId>,
    corners: BTreeSet<VertexId>,
    /// The other edges with an end at one of `corners`.
    others: Vec<EdgeId>,
    /// The faces that lose an edge to them.
    beside: BTreeSet<FaceId>,
    at: Point3,
    /// The farthest from `at` that anything the vertex stands for is, in mm.
    gap: f64,
}

impl Patch {
    /// The crumbs `faces` as one patch, or `None` where they may not go (module docs).
    fn read(
        draft: &Draft,
        faces: BTreeSet<FaceId>,
        (short, around): (&BTreeSet<EdgeId>, &Around),
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, BooleanError> {
        let zone = doc.resolution().zone().mm();
        let mut edges = BTreeSet::new();
        for &f in &faces {
            let face = draft.face(f).ok_or_else(defect)?;
            edges.extend(face.uses().map(|u| u.record().edge));
        }
        let corners = ends_of(draft, edges.iter().copied());
        if corners.len() + faces.len() != edges.len() + 1 {
            return Ok(None);
        }
        let mut beside = BTreeSet::new();
        for &e in &edges {
            budget.charge(1)?;
            let edge = draft.edge(e).ok_or_else(defect)?;
            let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            let &[f, g] = fins.as_slice() else {
                return Ok(None);
            };
            if f == g {
                return Ok(None);
            }
            beside.extend([f, g].into_iter().filter(|f| !faces.contains(f)));
        }
        let there = around.at(&corners);
        if !passed_once(
            draft,
            &faces,
            (&edges, short, &there),
            &corners,
            budget,
            stop,
        )? {
            return Ok(None);
        }

        // what the vertex will stand for: the edges gone, and the ends of the others there
        let mut pieces = Vec::new();
        let mut others = Vec::new();
        for &e in &there {
            let edge = draft.edge(e).ok_or_else(defect)?;
            let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
                return Ok(None);
            };
            if edges.contains(&e) {
                pieces.push((curve, (interval.min(), interval.max())));
                continue;
            }
            others.push(e);
            let end = match edge.geometry().ends.map(|v| corners.contains(&v)) {
                [true, false] => interval.min(),
                [false, true] => interval.max(),
                _ => return Ok(None),
            };
            pieces.push((curve, (end, end)));
        }
        let mut own = Vec::new();
        for &v in &corners {
            let at = draft.vertex(v).ok_or_else(defect)?.point();
            own.push((at, accuracy(draft, v).ok_or_else(defect)?));
        }
        // the place is a proposal: what it is far from is enclosed against it below
        let mut points: Vec<Point3> = own.iter().map(|&(p, _)| p).collect();
        for &(curve, (a, b)) in &pieces {
            if a == b {
                points.push(curve.point(a));
                continue;
            }
            let whole = enclosed::walk(curve, (a, b), budget, stop, |hull, _| {
                points.extend_from_slice(hull);
                true
            })?;
            if whole != Some(true) {
                return Ok(None);
            }
        }
        let Some(at) = middle(&points) else {
            return Ok(None);
        };
        let mut far = 0.0_f64;
        for &(curve, over) in &pieces {
            stop.check()?;
            let d = enclosed::farthest(curve, over, at, budget, stop)?;
            if past(d, zone) {
                return Ok(None);
            }
            far = far.max(d);
        }
        let mut gap = far;
        for &(p, by) in &own {
            let d = enclosed::off(p, 0.0, at);
            let said = round_up(d + by);
            if past(d, zone) || past(said, 2.0 * zone) {
                return Ok(None);
            }
            gap = gap.max(said);
        }
        // a vertex this pass has moved was within twice the resolution of its x
        let window = around.widest.max(2.0 * zone) + 2.0 * zone;
        for v in around.near(at.x, window) {
            stop.check()?;
            budget.charge(1)?;
            let Some(other) = draft.vertex(v).filter(|_| !corners.contains(&v)) else {
                continue;
            };
            let reach = accuracy(draft, v).ok_or_else(defect)?.max(gap).max(zone);
            // a few roundings of the distance, and a NaN, are within it
            let off = other.point().distance(at) * (1.0 - 1e-15);
            if off.is_nan() || off <= reach {
                return Ok(None);
            }
        }
        Ok(Some(Self {
            faces,
            edges,
            corners,
            others,
            beside,
            at,
            gap,
        }))
    }

    /// Takes the patch out of `draft`, its corners one vertex, the first of them.
    fn close(
        &self,
        draft: &mut Draft,
        doc: Document,
        warnings: &mut Vec<Warning>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        for &f in &self.faces {
            draft.remove_face(f).ok_or_else(defect)?;
            warnings.push(Warning {
                entity: Entity::Face(f),
                kind: WarningKind::FeatureRemoved {
                    how: Removal::Collapsed,
                },
            });
        }
        for &f in &self.beside {
            draft
                .edit_face(f, |rec| {
                    for l in &mut rec.loops {
                        l.uses.retain(|u| !self.edges.contains(&u.edge));
                    }
                })
                .ok_or_else(defect)?;
        }
        for &e in &self.edges {
            draft.remove_edge(e).ok_or_else(defect)?;
        }
        let &kept = self.corners.first().ok_or_else(defect)?;
        for &e in &self.others {
            let geom = draft.edge_mut(e).ok_or_else(defect)?;
            for v in &mut geom.ends {
                if self.corners.contains(v) {
                    *v = kept;
                }
            }
        }
        let rec = draft.vertex_mut(kept).ok_or_else(defect)?;
        rec.point = self.at;
        scx_brep::op::rewrite(
            &mut rec.accuracy,
            Some(
                Recorded::measured(Length::from_mm(self.gap))
                    .map(Arc::new)
                    .ok_or_else(defect)?,
            ),
        );
        let gone: Vec<VertexId> = self.corners.iter().skip(1).copied().collect();
        let merged = draft.merge_vertices(&gone, kept, &mut || {
            stop.check()?;
            budget.charge(1)?;
            Ok::<(), BooleanError>(())
        })?;
        merged.ok_or_else(defect)?;
        draft.note_removed(ball_removed(self.gap, doc.resolution().zone().mm()));
        Ok(())
    }
}

/// Whether each face but `faces` passes `corners` once at most, and each loop that loses one of `edges`
/// keeps at least [`LEAST`] that are not `short`; `there`, the edges with an end at a corner, `edges` among
/// them. A loop's uses are in its order, so the ones it keeps run on as they did.
fn passed_once(
    draft: &Draft,
    faces: &BTreeSet<FaceId>,
    (edges, short, there): (&BTreeSet<EdgeId>, &BTreeSet<EdgeId>, &BTreeSet<EdgeId>),
    corners: &BTreeSet<VertexId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let round: BTreeSet<FaceId> = there
        .iter()
        .filter_map(|&e| draft.edge(e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| !faces.contains(f))
        .collect();
    for f in round {
        stop.check()?;
        let mut leaves = 0;
        for l in &draft.face(f).ok_or_else(defect)?.record().loops {
            budget.charge(units(l.uses.len()))?;
            let mut loses = false;
            let mut keeps = 0;
            for u in &l.uses {
                if edges.contains(&u.edge) {
                    loses = true;
                    continue;
                }
                if !short.contains(&u.edge) {
                    keeps += 1;
                }
                let [a, b] = draft.edge(u.edge).ok_or_else(defect)?.geometry().ends;
                let from = if u.sense == Sense::Forward { a } else { b };
                if corners.contains(&from) {
                    leaves += 1;
                }
            }
            if loses && keeps < LEAST {
                return Ok(false);
            }
        }
        if leaves > 1 {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The middle of the box of `points`.
fn middle(points: &[Point3]) -> Option<Point3> {
    let &first = points.first()?;
    let (lo, hi) = points.iter().fold((first, first), |(lo, hi), p| {
        (
            Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
            Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
        )
    });
    Some(lo.midpoint(hi))
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, FinishCause, GeometryCause};
    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

    use super::*;

    /// The document the bodies are made in: what is a crumb to the default one it holds.
    fn fine() -> Document {
        Document::with_resolution(Resolution::new(Length::from_mm(1e-9)).unwrap())
    }

    fn block(at: &Frame, lo: [f64; 3], hi: [f64; 3]) -> Brep {
        let p = [
            [lo[0], lo[1]],
            [hi[0], lo[1]],
            [hi[0], hi[1]],
            [lo[0], hi[1]],
        ]
        .map(|[x, y]| Point2::new(x, y));
        let segs = (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect();
        let region = Region::new(segs, vec![], fine().resolution()).unwrap();
        let span = Span::new(Length::from_mm(lo[2]), Length::from_mm(hi[2]));
        extrude(&region, at, span, &fine()).unwrap().body
    }

    /// `body` less all that is on the origin's side of the plane through `p`.
    fn cut(body: &Brep, p: [[f64; 3]; 3]) -> Brep {
        cut_from(body, p, Point3::ORIGIN)
    }

    /// `body` less all that is on `off`'s side of the plane through `p`.
    fn cut_from(body: &Brep, p: [[f64; 3]; 3], off: Point3) -> Brep {
        let [a, b, c] = p.map(|[x, y, z]| Point3::new(x, y, z));
        let n = (b - a).cross(c - a);
        let n = if n.dot(a - off) > 0.0 { -n } else { n };
        let at = Frame::new(a, n / n.length(), b - a).unwrap();
        let tool = block(&at, [-9.0, -9.0, 0.0], [9.0, 9.0, 9.0]);
        let (doc, settings) = (fine(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        crate::boolean(body, &tool, crate::BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body
    }

    /// The faces taken out of `body` under the default document, the warnings, and the body finished there.
    fn closed(body: &Brep) -> (usize, usize, Result<Brep, FinishCause>) {
        let doc = Document::default();
        let mut draft = body.edit();
        let mut warnings = Vec::new();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let gone = close(&mut draft, doc, &[], &mut warnings, &mut budget, &stop).unwrap();
        let made = draft.finish(&doc).map(|(b, _)| b).map_err(|e| e.cause);
        (gone.len(), warnings.len(), made)
    }

    fn cube() -> Brep {
        block(&Frame::WORLD, [0.0; 3], [20.0; 3])
    }

    /// Two crumbs side by side at a cube's corner, an edge between them: both go, to one place, whichever
    /// was made first.
    #[test]
    fn two_crumbs_with_an_edge_between_them_go_together() {
        let s = 6e-6;
        let (top, side) = ([0.0, 0.0, s], [0.4 * s, 0.4 * s, 0.0]);
        let first = [[s, 0.0, 0.0], side, top];
        let second = [side, [0.0, s, 0.0], top];
        let made = [[first, second], [second, first]].map(|[p, q]| {
            let b = cut(&cut(&cube(), p), q);
            assert_eq!((b.faces().count(), b.vertices().count()), (8, 11));
            let (gone, said, made) = closed(&b);
            assert_eq!((gone, said), (2, 2));
            made.unwrap()
        });
        let corner = |b: &Brep| {
            assert_eq!(
                (b.faces().count(), b.edges().count(), b.vertices().count()),
                (6, 12, 8)
            );
            let v = b
                .vertices()
                .min_by(|v, w| {
                    let by = |v: &scx_brep::Vertex<'_>| v.point().to_vec().length();
                    by(v).total_cmp(&by(w))
                })
                .unwrap();
            let gap = v.accuracy().unwrap().acc.length().mm();
            // every corner of the two crumbs is within what the vertex records
            for p in [first, second].into_iter().flatten() {
                let far = v.point().distance(Point3::new(p[0], p[1], p[2]));
                assert!(far <= gap && gap <= 1e-5, "{far} of {gap}");
            }
            v.point()
        };
        let [p, q] = made.each_ref().map(corner);
        assert!(p.distance(q) < 1e-14, "{p:?} {q:?}");
        assert_eq!(made[0].removed().len(), 1);
    }

    /// #652. The runs of crossings at a crumb's corners are paid for as they are read: a thousand at the
    /// corner that stays only where another brings one of the place the crumb closes to, and once
    /// however many do. A grant one short of them ends the pass.
    #[test]
    fn the_runs_at_a_crumbs_corners_are_paid_for() {
        let s = 6e-6;
        let b = cut(&cube(), [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]]);
        let near = |v: &scx_brep::Vertex<'_>| v.point().to_vec().length() < 1e-4;
        let (_, _, made) = closed(&b);
        let place = made.unwrap().vertices().find(near).unwrap().point();
        let corners: Vec<VertexId> = (b.vertices().filter(near))
            .map(scx_brep::Vertex::id)
            .collect();
        assert_eq!(corners.len(), 3);
        let wall = |x: f64, r: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let r = Length::from_mm(r);
            scx_surface::Cylinder::new(f, r, Sense::Forward).unwrap()
        };
        let run = |at, i: u32| {
            let walls = [wall(0.0, 5.0), wall(f64::from(i), 4.0)];
            scx_brep::CrossingRun::new(at, walls, Length::from_mm(1e-4)).unwrap()
        };
        let aside = Point3::new(1.0, 2.0, 3.0);
        let pass = |at: Option<Point3>, limit| {
            let mut draft = b.edit();
            if let Some(at) = at {
                let old = (0..1000).map(|i| run(aside, i)).collect();
                draft.vertex_mut(corners[0]).unwrap().set_crossing_runs(old);
                for (&v, i) in corners[1..].iter().zip(1000..) {
                    let one = [run(at, i)].into_iter().collect();
                    draft.vertex_mut(v).unwrap().set_crossing_runs(one);
                }
            }
            let (mut budget, stop, mut said) = (Budget::new(limit), Stop::new(), Vec::new());
            let doc = Document::default();
            let got = close(&mut draft, doc, &[], &mut said, &mut budget, &stop);
            let runs = draft.vertex(corners[0]).unwrap().crossing_runs().len();
            (got.map(|gone| gone.len()), budget.used(), runs)
        };
        let (bare, none, runs) = pass(None, u64::MAX);
        assert_eq!((bare.unwrap(), runs), (1, 0));
        for (at, more, left) in [(aside, 2, 1000), (place, 2 + 1000, 1002)] {
            let (gone, used, runs) = pass(Some(at), u64::MAX);
            assert_eq!((gone.unwrap(), used, runs), (1, none + more, left));
            let (gone, ..) = pass(Some(at), none + more - 1);
            assert!(matches!(gone, Err(BooleanError::Exhausted { .. })));
        }
    }

    /// A side a bit over the resolution beside one under it: the finish refuses the one alone, and the
    /// crumb goes all the same.
    #[test]
    fn a_crumb_with_one_edge_at_the_resolution_goes() {
        let (s, over) = (6e-6, 1e-5 + 2e-15);
        let b = cut(&cube(), [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, over]]);
        let (gone, said, made) = closed(&b);
        assert_eq!((gone, said, made.unwrap().faces().count()), (1, 1, 6));
    }

    /// A crumb wider than twice the resolution holds edges the finish takes, and stays.
    #[test]
    fn a_corners_cut_wider_than_the_resolution_stays() {
        let s = 1.1e-5;
        let b = cut(&cube(), [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]]);
        let (gone, _, made) = closed(&b);
        assert_eq!((gone, made.unwrap().faces().count()), (0, 7));
    }

    /// A slab as thick as the resolution is a body (PF10945).
    #[test]
    fn a_slab_as_thick_as_the_resolution_is_kept() {
        let slab = block(&Frame::WORLD, [0.0; 3], [20.0, 20.0, 1e-5]);
        let (gone, said, made) = closed(&slab);
        assert_eq!((gone, said, made.unwrap().faces().count()), (0, 0, 6));
    }

    /// A slab thinner than the resolution (`PF1574`) is refused as before, and so is one with a corner of
    /// it cut off, though that cut is a crumb: its walls would keep two edges.
    #[test]
    fn a_slab_thinner_than_the_resolution_stays_refused() {
        let slab = block(&Frame::WORLD, [0.0; 3], [20.0, 20.0, 9.9e-6]);
        let s = 6e-6;
        let cornered = cut(&slab, [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, s, 1.0]]);
        for (b, faces) in [(slab, 6), (cornered, 7)] {
            assert_eq!(b.faces().count(), faces);
            let (gone, said, made) = closed(&b);
            assert_eq!((gone, said), (0, 0));
            assert!(matches!(
                made,
                Err(FinishCause::Geometry(GeometryCause::EdgeTooShort { .. }))
            ));
        }
    }

    /// A solid under the resolution all round is no corner of anything.
    #[test]
    fn a_grain_is_not_taken_to_a_point() {
        let grain = block(&Frame::WORLD, [0.0; 3], [6e-6; 3]);
        let (gone, _, made) = closed(&grain);
        assert_eq!(gone, 0);
        assert!(made.is_err());
    }

    /// A prism over a regular polygon of `n` sides, each corner of it cut off by 5e-6: `2 n` crumbs, none
    /// near another.
    fn clipped(n: u32) -> Brep {
        let s = 5e-6;
        let corner = |k: u32| {
            let turn = core::f64::consts::TAU * f64::from(k % n) / f64::from(n);
            Point2::new(5.0 * fmath::cos(turn), 5.0 * fmath::sin(turn))
        };
        let segs = (0..n)
            .map(|k| Segment::line(corner(k), corner(k + 1)))
            .collect();
        let region = Region::new(segs, vec![], fine().resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(3.0));
        let mut body = extrude(&region, &Frame::WORLD, span, &fine()).unwrap().body;
        for k in 0..n {
            let (p, q, r) = (corner(k), corner(k + n - 1), corner(k + 1));
            let to = |q: Point2| p + (q - p) * (s / (q - p).length());
            let (q, r) = (to(q), to(r));
            for (z, up) in [(0.0, s), (3.0, -s)] {
                let ends = [[q.x, q.y, z], [r.x, r.y, z], [p.x, p.y, z + up]];
                body = cut_from(&body, ends, Point3::new(p.x, p.y, z));
            }
        }
        body
    }

    /// Many crumbs apart: all go, for work in step with their number, not its square; a budget too short
    /// for them and a stop are answered while they are being found.
    #[test]
    fn many_crumbs_apart_are_charged_for_and_stop() {
        let doc = Document::default();
        let run = |body: &Brep, limit: u64, stop: &Stop| {
            let mut draft = body.edit();
            let mut budget = Budget::new(limit);
            let gone = close(&mut draft, doc, &[], &mut Vec::new(), &mut budget, stop);
            (gone.map(|g| g.len()), budget.used())
        };
        let (few, many) = (clipped(6), clipped(24));
        let go = Stop::new();
        let (gone, small) = run(&few, u64::MAX, &go);
        assert_eq!(gone.unwrap(), 12);
        let (gone, large) = run(&many, u64::MAX, &go);
        assert_eq!(gone.unwrap(), 48);
        println!("crumbs: 12 for {small}, 48 for {large}");
        // four times the crumbs; the prism's two ends, a loop of four times the uses, are read by each
        assert!(large <= 10 * small, "{large} for {small}");
        for limit in [0, 1, 40, large / 2, large - 1] {
            let (gone, used) = run(&many, limit, &go);
            assert!(
                matches!(gone, Err(BooleanError::Exhausted { .. })),
                "{limit}: {gone:?}"
            );
            assert!(used <= limit + 200, "{used} of {limit}");
        }
        let (stop, mut free) = (Stop::new(), Budget::unlimited());
        let draft = many.edit();
        let short = short_edges(&draft, doc, &mut free, &stop).unwrap();
        assert_eq!(short.len(), 3 * 48);
        stop.set();
        let halted = |e: BooleanError| matches!(e, BooleanError::Cancelled);
        assert!(short_edges(&draft, doc, &mut free, &stop).is_err_and(halted));
        assert!(patches(&draft, &short, doc, &mut free, &stop).is_err_and(halted));
        assert!(Around::of(&draft, &mut free, &stop).is_err());
        let mut short_of = Budget::new(20);
        assert!(short_edges(&draft, doc, &mut short_of, &go).is_err());
        let mut short_of = Budget::new(20);
        assert!(patches(&draft, &short, doc, &mut short_of, &go).is_err());
    }

    /// A crumb with one side a spline of many knots goes as with the line; a budget that ends within that one
    /// side's hull, in either read of it, and a stop are that and never an answer about the crumb.
    #[test]
    fn a_crumbs_side_of_many_knots_is_charged_for_and_stops() {
        const SPANS: u32 = 5000;
        let doc = Document::default();
        let s = 6e-6;
        let body = cut(&cube(), [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]]);
        let mut draft = body.edit();
        let (go, mut free) = (Stop::new(), Budget::unlimited());
        let short = short_edges(&draft, doc, &mut free, &go).unwrap();
        let &long = short.first().unwrap();
        let [p, q] = draft.edge(long).unwrap().geometry().ends;
        let [p, q] = [p, q].map(|v| draft.vertex(v).unwrap().point());
        let mut knots = vec![0.0];
        knots.extend((0..=SPANS).map(|i| f64::from(i) / f64::from(SPANS)));
        knots.push(1.0);
        let on = |i: u32| p + (q - p) * (f64::from(i) / f64::from(SPANS));
        let points = (0..=SPANS).map(|i| [on(i).x, on(i).y, on(i).z]).collect();
        let net = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        draft.edge_mut(long).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(net)),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let run = |limit: u64, stop: &Stop| {
            let (mut draft, mut budget) = (draft.clone(), Budget::new(limit));
            let gone = close(&mut draft, doc, &[], &mut Vec::new(), &mut budget, stop);
            (gone.map(|g| g.len()), budget.used())
        };
        let (gone, all) = run(u64::MAX, &go);
        assert_eq!(gone, Ok(1));
        // the listing and the pieces, in `small` and twice in `Patch::read`
        assert!(all >= 6 * u64::from(SPANS), "{all}");
        for k in 0..60 {
            let limit = all / 60 * k;
            let (gone, used) = run(limit, &go);
            assert_eq!(gone, Err(BooleanError::Exhausted { limit }), "{limit}");
            // no more than one listing over it
            assert!(used <= limit + u64::from(SPANS) + 2, "{used} of {limit}");
        }
        let stop = Stop::new();
        stop.set();
        let halted = small(&draft, long, doc, &mut free, &stop);
        assert_eq!(halted, Err(BooleanError::Cancelled));
        let around = Around::of(&draft, &mut free, &go).unwrap();
        let faces = patches(&draft, &short, doc, &mut free, &go).unwrap();
        for faces in faces {
            let halted = Patch::read(&draft, faces, (&short, &around), doc, &mut free, &stop);
            assert!(halted.is_err_and(|e| e == BooleanError::Cancelled));
        }
    }

    /// One crumb's vertex stands in the middle of its corners' box.
    #[test]
    fn a_crumb_goes_to_the_middle_of_its_corners() {
        let s = 6e-6;
        let b = cut(&cube(), [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]]);
        let (gone, said, made) = closed(&b);
        assert_eq!((gone, said), (1, 1));
        let middle = Point3::ORIGIN + Vec3::new(0.5 * s, 0.5 * s, 0.5 * s);
        let made = made.unwrap();
        assert!(made.vertices().any(|v| v.point().distance(middle) < 1e-13));
    }
}
