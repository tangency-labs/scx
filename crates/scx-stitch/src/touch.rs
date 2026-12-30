// Written for solidcorex. Apache-2.0.
//! [`join_touching`]: a finished body's copies of one edge joined where the body touches
//! itself along a line (pin #26967, `split_end_joins` and `glue_copies_sharing_ends` in
//! `api_brep.rs`).
//!
//! A record saved by a kernel that keeps the two sides of a self-touch apart opens as a valid
//! body holding the touch line twice, once for each side, in one of two spellings:
//!
//! - two solids touching along a line, saved as two shells with a copy of the line and a
//!   vertex at each of its ends each: the two vertices at each end lie within coincidence of
//!   each other, and a Boolean meeting them refuses them
//!   ([`VerticesWithinCoincidence`](crate::StitchRefusal::VerticesWithinCoincidence) on the
//!   Boolean's side);
//! - a solid pinched along a line (two holes of a plate touching, `booleans/307`), saved as
//!   two copies of the line between the same two vertices, each joining one side's faces:
//!   the full check reads them as one edge held twice (`EdgesWithinCoincidence`, PF2119).
//!
//! scx's spelling of both is one edge of four fins. Operands are finished bodies and the
//! caller pays, so the join is made once, where such a body is opened, not scanned for by
//! every Boolean.
//!
//! The join is all or nothing:
//!
//! 1. Vertices within coincidence of each other (the Boolean's rule,
//!    [`coincidence_reach_3d`] of their accuracies, the rounding of copies read at the
//!    vertices' largest coordinate) form classes, which must be pairwise within it; a
//!    vertex with none is a class of its own.
//! 2. Two curve edges are copies when each has two fins, they share no face, their ends lie
//!    in the same two classes and their Hausdorff distance is proved within the pair's
//!    coincidence (no assumed correspondence): by the pin's bound
//!    ([`Curve::coincident_within`](scx_curve::Curve::coincident_within), a few hull reads),
//!    else by both directed [`curve_curve_gap`]s. A pair with a stretch proved farther
//!    ([`Curve::proved_beyond`](scx_curve::Curve::proved_beyond)) is none, unsearched. An
//!    edge with two or more possible partners, or a gap the search cannot decide, leaves the
//!    body as it is.
//! 3. Only classes at the ends of copies are merged, so vertices that merely touch (two
//!    cubes saved meeting at a corner) stay apart, and no edge may have both ends in one
//!    merged class.
//! 4. Each pair is one edge of four fins, put in radial order by the angle each face leaves
//!    it at (`d = σ N × T` at the edge's middle) and, where faces leave in one direction
//!    (tangent along the line), by their bends: [`Draft::order_fins`], the Boolean's and
//!    the stitch's one radial rule (PF2259). The shells meeting across each sector are one
//!    shell, which must lie in one region. Faces whose bends tie too leave the body as it
//!    is.
//!
//! A body with nothing to join comes back as `None`, untouched: no draft is made.
//!
//! | solidcore at the pin (`api_brep.rs`) | here |
//! |---|---|
//! | `split_end_joins`: a grid of vertices per `tolerance_scale` (`power_of_two`, `grid_cell`), close pairs by distance to the least tolerance, classes by `join_root` | one sweep along the vertices' widest axis at the largest coincidence, pairs by [`coincidence_reach_3d`] (the Boolean's own rule), classes by union-find |
//! | `classes_coincide` | the same: every pair of a class within coincidence |
//! | copy pairs: `edge_faces`, `copy_of` (same curve kind, coincident ends, body tolerance), `coincidence_bound` (a pair it does not bound is not joined) | two fins each, no shared face, the same end classes (any curve kinds); the same bound ([`Curve::coincident_within`](scx_curve::Curve::coincident_within)), then, where it does not prove the pair and no stretch is proved farther, both certified directed gaps within coincidence |
//! | `copies_all_glued`, else restore and glue only copies already sharing ends | all or nothing: the body is returned untouched |
//! | `glue_self_touching_edges` / `glue_copies_sharing_ends` | one edge of four fins in radial order, the sectors' shells linked |

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::union_find;
use scx_brep::op::{Cx, Done, Raise, Report, Warning, WarningKind};
use scx_brep::{
    Brep, Draft, EdgeId, EdgeShape, Entity, FaceId, Fin, FinOrderError, FitCause, PcurveWriteError,
    ShellId, VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::frame::Sense;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_surface::{Aim, GapError, Short, curve_curve_gap};

use crate::error::{StitchDefect, StitchError};
use crate::report::NoItems;
use crate::stitch::ends_off;

/// Work charged per entity read.
const UNIT: u64 = 1;

/// A body whose self-touching copies [`join_touching`] joined.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Touching {
    /// The joined body and its [`Changes`](scx_brep::Changes): each dropped copy and vertex
    /// absorbed into the one kept. Its report warns
    /// [`Coincident`](WarningKind::Coincident) on each kept edge and vertex, and
    /// [`AccuracyRaised`](WarningKind::AccuracyRaised) where a join moved past a reach.
    pub done: Done<NoItems>,
    /// Each joined pair: the edge kept, then the copy absorbed into it.
    pub joined: Vec<(EdgeId, EdgeId)>,
}

/// The body's copies of one edge joined where it touches itself along a line (see the
/// [module](self)); `None`, with nothing built, where there is no such pair or the join
/// cannot be made whole.
///
/// # Errors
///
/// [`StitchError::Exhausted`] and [`StitchError::Cancelled`] from `cx`;
/// [`StitchError::Defect`] for the method's own failure (a draft it cannot finish).
pub fn join_touching(body: &Brep, cx: &mut Cx<'_>) -> Result<Option<Touching>, StitchError> {
    let mut budget = cx.budget();
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    // The rounding of copies is read at the largest coordinate of the places compared: the
    // vertices (the body's box would fill every face box and the box tree for a term of
    // about 1e-14 of the size).
    let size = body
        .vertices()
        .map(scx_brep::Vertex::point)
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0, |m: f64, x| m.max(x.abs()));
    let acc = |r: Option<&Recorded>| r.map_or(Accuracy::ZERO, |r| r.acc);
    let reach = |a: Accuracy, b: Accuracy| coincidence_reach_3d(res, a, b, size).mm();
    // 1. Vertex classes.
    let verts: Vec<(VertexId, Point3, Accuracy)> = body
        .vertices()
        .map(|v| (v.id(), v.point(), acc(v.accuracy())))
        .collect();
    let widest = verts
        .iter()
        .map(|v| v.2)
        .max_by(|a, b| a.length().mm().total_cmp(&b.length().mm()));
    let Some(widest) = widest else {
        return Ok(None);
    };
    // perf: every body opened pays this sweep (about 2,000 instructions a vertex, 2.8% of
    // opening 64 separate boxes) and step 2's grouping of edges by end classes (PF2119:
    // 0.41M instructions an open of 64 separate boxes, 1.0%, about 530 an edge).
    // A sweep along the axis the vertices spread furthest on: two points within the widest
    // reach differ by at most it there.
    let widest = reach(widest, widest);
    let spread = |c: fn(&Point3) -> f64| {
        let (lo, hi) = verts
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| {
                (l.min(c(&v.1)), h.max(c(&v.1)))
            });
        hi - lo
    };
    let axes: [fn(&Point3) -> f64; 3] = [|p| p.x, |p| p.y, |p| p.z];
    let axis = axes
        .into_iter()
        .max_by(|&a, &b| spread(a).total_cmp(&spread(b)))
        .unwrap_or(|p| p.x);
    let mut by_x: Vec<usize> = (0..verts.len()).collect();
    by_x.sort_by(|&i, &j| {
        let x = |k: usize| verts.get(k).map_or(0.0, |v| axis(&v.1));
        x(i).total_cmp(&x(j))
    });
    let mut pairs = Vec::new();
    for (k, &i) in by_x.iter().enumerate() {
        budget.charge(UNIT)?;
        let Some(&(_, p, a)) = verts.get(i) else {
            continue;
        };
        for &j in by_x.iter().skip(k + 1) {
            let Some(&(_, q, b)) = verts.get(j) else {
                continue;
            };
            if axis(&q) - axis(&p) > widest {
                break;
            }
            if p.distance(q) <= reach(a, b) {
                pairs.push((i.min(j), i.max(j)));
            }
        }
    }
    // No vertex pair within reach: copies can still share their two vertices (the pin's
    // `glue_self_touching_edges` then glues them alone, `glue_copies_sharing_ends`), so
    // step 2 runs over classes of one vertex each (PF2119).
    let mut parent: Vec<usize> = (0..verts.len()).collect();
    for &(i, j) in &pairs {
        union_find::join(&mut parent, i, j);
    }
    let mut classes: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in (0..verts.len()).filter(|_| !pairs.is_empty()) {
        let r = union_find::root(&mut parent, i);
        classes.entry(r).or_default().push(i);
    }
    for members in classes.values().filter(|m| m.len() > 1) {
        for (k, &i) in members.iter().enumerate() {
            for &j in members.iter().skip(k + 1) {
                budget.charge(UNIT)?;
                let (Some(&(_, p, a)), Some(&(_, q, b))) = (verts.get(i), verts.get(j)) else {
                    return Err(StitchError::Defect(StitchDefect::Draft));
                };
                if p.distance(q) > reach(a, b) {
                    return Ok(None);
                }
            }
        }
    }
    // Each vertex's place in `verts`, by its id's slot (a dense side table).
    let mut index: Vec<Option<usize>> =
        vec![None; verts.iter().map(|v| v.0.index() + 1).max().unwrap_or(0)];
    for (i, v) in verts.iter().enumerate() {
        if let Some(slot) = index.get_mut(v.0.index()) {
            *slot = Some(i);
        }
    }
    let class = |parent: &mut Vec<usize>, v: VertexId| {
        index
            .get(v.index())
            .copied()
            .flatten()
            .map(|i| union_find::root(parent, i))
    };
    // 2. Copies: edges grouped by their (unordered) end classes (the pin's buckets by vertex
    // pair, `glue_copies_sharing_ends`, after the vertex joins).
    let mut keyed: Vec<([usize; 2], EdgeId)> = Vec::new();
    for e in body.edges() {
        budget.charge(UNIT)?;
        if e.fins().len() != 2 || !matches!(e.shape(), EdgeShape::Curve { .. }) {
            continue;
        }
        let [v0, v1] = e.ends();
        let (Some(c0), Some(c1)) = (class(&mut parent, v0), class(&mut parent, v1)) else {
            return Err(StitchError::Defect(StitchDefect::Draft));
        };
        if c0 != c1 {
            keyed.push(([c0.min(c1), c0.max(c1)], e.id()));
        }
    }
    keyed.sort_unstable();
    let mut joined: Vec<(EdgeId, EdgeId, f64)> = Vec::new();
    for run in keyed.chunk_by(|x, y| x.0 == y.0).filter(|g| g.len() > 1) {
        let edges: Vec<EdgeId> = run.iter().map(|x| x.1).collect();
        let mut found: Vec<(EdgeId, EdgeId, f64)> = Vec::new();
        for (k, &x) in edges.iter().enumerate() {
            for &y in edges.iter().skip(k + 1) {
                budget.charge(UNIT)?;
                match copies(body, x, y, &reach, &mut budget, cx.stop)? {
                    Copy::Yes(gap) => found.push((x, y, gap)),
                    Copy::No => {}
                    Copy::Undecided => return Ok(None),
                }
            }
        }
        // An edge with two possible partners is no pair.
        let mut seen = BTreeSet::new();
        for &(x, y, _) in &found {
            if !seen.insert(x) || !seen.insert(y) {
                return Ok(None);
            }
        }
        joined.extend(found);
    }
    if joined.is_empty() {
        return Ok(None);
    }
    // 3. The classes the copies need, and no edge closed on one.
    let mut needed = BTreeSet::new();
    for &(x, _, _) in &joined {
        if let Some(e) = body.edge(x) {
            for v in e.ends() {
                needed.extend(class(&mut parent, v));
            }
        }
    }
    for e in body.edges() {
        let [v0, v1] = e.ends();
        if v0 != v1
            && class(&mut parent, v0) == class(&mut parent, v1)
            && class(&mut parent, v0).is_some_and(|c| needed.contains(&c))
        {
            return Ok(None);
        }
    }
    let mut draft = body.edit();
    let mut warnings = Vec::new();
    let mut raised = Vec::new();
    for c in &needed {
        let Some(members) = classes.get(c) else {
            continue;
        };
        let (Some(&first), true) = (members.first(), members.len() > 1) else {
            continue;
        };
        let &(v0, p0, a0) = verts
            .get(first)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let (mut far, mut gone) = (0.0_f64, Vec::new());
        for &m in members.iter().skip(1) {
            let &(w, q, _) = verts
                .get(m)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            let taken = body
                .vertex(w)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            // As far as its point, and as the ends of its edges, which it may have reached
            // by an accuracy the kept vertex does not have.
            far = far
                .max(p0.distance(q))
                .max(ends_off(taken, p0, &mut budget, cx.stop)?);
            let edges: Vec<EdgeId> = taken.edges().map(scx_brep::Edge::id).collect();
            for e in edges {
                budget.charge(UNIT)?;
                cx.stop.check()?;
                let g = draft
                    .edge_mut(e)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?;
                for end in &mut g.ends {
                    if *end == w {
                        *end = v0;
                    }
                }
            }
            gone.push(w);
        }
        crate::stitch::merge(&mut draft, &gone, v0, &mut budget, cx.stop)?;
        warnings.push(Warning {
            entity: Entity::Vertex(v0),
            kind: WarningKind::Coincident,
        });
        if far > a0.length().mm().max(zone) {
            let after = Recorded::measured(Length::from_mm(far))
                .map(Arc::new)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            raised.push(Raise {
                entity: Entity::Vertex(v0),
                before: a0,
                after: after.acc,
            });
            warnings.push(Warning {
                entity: Entity::Vertex(v0),
                kind: WarningKind::AccuracyRaised,
            });
            scx_brep::op::rewrite(
                &mut draft
                    .vertex_mut(v0)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?
                    .accuracy,
                Some(after),
            );
        }
    }
    // 4. Each pair one edge of four fins, radially ordered, the sectors' shells linked.
    let mut out = Vec::with_capacity(joined.len());
    let mut links: Vec<[ShellId; 2]> = Vec::new();
    for &(x, y, gap) in &joined {
        let (s, a) = (x.min(y), x.max(y));
        let (Some(es), Some(ea)) = (draft.edge(s), draft.edge(a)) else {
            return Err(StitchError::Defect(StitchDefect::Draft));
        };
        let reversed = es.ends()[0] != ea.ends()[0];
        let same = !reversed && es.shape() == ea.shape();
        let carried = ea.accuracy().map_or(0.0, |r| r.acc.length().mm());
        let faces: BTreeSet<FaceId> = ea.fins().map(|f| f.face).collect();
        for &f in &faces {
            draft
                .edit_face(f, |rec| {
                    for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                        if u.edge == a {
                            u.edge = s;
                            if reversed {
                                u.sense = u.sense.reversed();
                            }
                        }
                    }
                })
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        }
        draft
            .merge_edge(a, s)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        // The same curve over the same interval: the copy's uses keep their pcurves and
        // bounds. Otherwise they are written again on the kept curve, projected within the
        // certified gap (fitted where no projection is exact), and the kept edge reaches the
        // farthest.
        let mut far = carried.max(if same { 0.0 } else { gap });
        if !same {
            for &f in &faces {
                for g in rewrite(&mut draft, f, s, gap, cx, &mut budget)? {
                    far = far.max(g);
                }
            }
        }
        let rec = draft
            .edge_mut(s)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let before = rec.accuracy.as_ref().map_or(Accuracy::ZERO, |r| r.acc);
        if far > before.length().mm().max(zone) {
            let after = Recorded::measured(Length::from_mm(far))
                .map(Arc::new)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            raised.push(Raise {
                entity: Entity::Edge(s),
                before,
                after: after.acc,
            });
            warnings.push(Warning {
                entity: Entity::Edge(s),
                kind: WarningKind::AccuracyRaised,
            });
            scx_brep::op::rewrite(&mut rec.accuracy, Some(after));
        }
        // The one radial rule (the Boolean's and the stitch's): faces leaving in one
        // direction are ordered by their bends; a tie, or a curve that stands still there,
        // leaves the body as it is.
        match draft.order_fins(s, zone) {
            Ok(()) => {}
            Err(FinOrderError::Tied { .. } | FinOrderError::Still { .. }) => return Ok(None),
            Err(_) => return Err(StitchError::Defect(StitchDefect::Draft)),
        }
        let order: Vec<Fin> = draft
            .edge(s)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?
            .fins()
            .collect();
        for (i, fin) in order.iter().enumerate() {
            let next = *order
                .get((i + 1) % order.len())
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            let side = |f: Fin, after: bool| {
                draft.face(f.face).and_then(|v| {
                    let k = usize::from((f.sense == Sense::Reversed) == after);
                    v.record().sides.get(k).copied()
                })
            };
            let (Some(p), Some(q)) = (side(*fin, true), side(next, false)) else {
                return Err(StitchError::Defect(StitchDefect::Draft));
            };
            if p != q {
                links.push([p, q]);
            }
        }
        warnings.push(Warning {
            entity: Entity::Edge(s),
            kind: WarningKind::Coincident,
        });
        out.push((s, a));
    }
    if !link(&mut draft, &links)? {
        return Ok(None);
    }
    let (joined_body, changes) = draft
        .finish(cx.doc)
        .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))?;
    warnings.sort();
    warnings.dedup();
    raised.sort_by_key(|r| r.entity);
    let mut report = Report::empty(budget.used());
    report.warnings = warnings;
    report.raised = raised;
    Ok(Some(Touching {
        done: Done::new(joined_body, changes, report),
        joined: out,
    }))
}

/// What a pair of edges proved.
enum Copy {
    /// Both directed gaps within the pair's coincidence; the larger upper bound.
    Yes(f64),
    No,
    /// A gap the search left straddling the coincidence.
    Undecided,
}

/// Whether edges `x` and `y` of `body` are copies of one line (see the [module](self)).
fn copies(
    body: &Brep,
    x: EdgeId,
    y: EdgeId,
    reach: &impl Fn(Accuracy, Accuracy) -> f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Copy, StitchError> {
    let (Some(ex), Some(ey)) = (body.edge(x), body.edge(y)) else {
        return Err(StitchError::Defect(StitchDefect::Draft));
    };
    let fx: BTreeSet<FaceId> = ex.fins().map(|f| f.face).collect();
    if ey.fins().any(|f| fx.contains(&f.face)) {
        return Ok(Copy::No);
    }
    let (
        EdgeShape::Curve {
            curve: cx,
            interval: ix,
        },
        EdgeShape::Curve {
            curve: cy,
            interval: iy,
        },
    ) = (ex.shape(), ey.shape())
    else {
        return Ok(Copy::No);
    };
    let acc = |r: Option<&Recorded>| r.map_or(Accuracy::ZERO, |r| r.acc);
    let allowance = reach(acc(ex.accuracy()), acc(ey.accuracy()));
    // The pin's bound proves a copy, and a stretch proved far a pair that is none, each in a
    // few hull and box reads; the searched gaps only where neither does.
    if cx
        .proved_beyond(ix, cy, iy, allowance, stop)
        .map_err(|_| StitchError::Cancelled)?
    {
        return Ok(Copy::No);
    }
    if let Some(gap) = cx.coincident_within(ix, cy, iy, allowance) {
        return Ok(Copy::Yes(gap));
    }
    let mut worst = 0.0_f64;
    for (a, ia, b, ib) in [(cx, ix, cy, iy), (cy, iy, cx, ix)] {
        let r = curve_curve_gap(a, ia, b, ib, Aim::Against(allowance), budget, stop);
        let bracket = match r {
            Ok(b) => b,
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(StitchError::Cancelled),
            Err(GapError::Undecided { reached, .. }) => reached,
            Err(_) => {
                return Err(StitchError::Defect(StitchDefect::Query {
                    operand: scx_brep::Operand::from_raw(0),
                    at: Entity::Edge(x),
                }));
            }
        };
        match bracket.exceeds(allowance) {
            Some(true) => return Ok(Copy::No),
            Some(false) => worst = worst.max(bracket.upper()),
            None => return Ok(Copy::Undecided),
        }
    }
    Ok(Copy::Yes(worst))
}

/// The uses of `face` written again after its copy's uses moved onto `kept`: projected
/// within `gap`, else fitted; the certified gaps of `kept`'s uses.
fn rewrite(
    draft: &mut Draft,
    face: FaceId,
    kept: EdgeId,
    gap: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<f64>, StitchError> {
    let doc = cx.doc;
    let within = Length::from_mm(gap.max(doc.resolution().zone().mm()));
    match draft.write_pcurves_projecting(face, doc, within, budget, cx.stop) {
        Ok(projected) => Ok(projected
            .iter()
            .filter(|p| p.edge == kept)
            .map(|p| p.gap.upper())
            .collect()),
        Err(PcurveWriteError::NeedsFit { .. } | PcurveWriteError::OffSurface { .. }) => {
            match draft.write_pcurves_fitting(face, doc, cx.settings.proofs, budget, cx.stop) {
                Ok(fitted) => Ok(fitted
                    .iter()
                    .filter(|u| u.edge == kept)
                    .map(|u| u.bound)
                    .collect()),
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Stopped,
                    ..
                }) => Err(StitchError::Cancelled),
                Err(cause) => Err(StitchError::Defect(StitchDefect::Pcurve { face, cause })),
            }
        }
        Err(cause) => Err(StitchError::Defect(StitchDefect::Pcurve { face, cause })),
    }
}

/// The shells `links` pairs made one, each class into its least shell: faces' sides
/// renamed, wires and lone vertices moved, the others removed. `false` where a link joins
/// shells of two regions (a sector cannot lie in two spaces).
fn link(draft: &mut Draft, links: &[[ShellId; 2]]) -> Result<bool, StitchError> {
    if links.is_empty() {
        return Ok(true);
    }
    let mut up: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    let root = |up: &BTreeMap<ShellId, ShellId>, mut s: ShellId| {
        while let Some(&p) = up.get(&s) {
            if p == s {
                break;
            }
            s = p;
        }
        s
    };
    for &[a, b] in links {
        let region = |s: ShellId| draft.shell(s).map(|v| v.record().region);
        if region(a) != region(b) || region(a).is_none() {
            return Ok(false);
        }
        let (ra, rb) = (root(&up, a), root(&up, b));
        if ra != rb {
            let (lo, hi) = (ra.min(rb), ra.max(rb));
            up.insert(hi, lo);
            up.entry(lo).or_insert(lo);
        }
    }
    let gone: Vec<(ShellId, ShellId)> = up
        .keys()
        .map(|&s| (s, root(&up, s)))
        .filter(|(s, r)| s != r)
        .collect();
    let faces: Vec<FaceId> = draft.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        let sides = draft
            .face(f)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?
            .record()
            .sides;
        if sides.iter().any(|s| gone.iter().any(|(g, _)| g == s)) {
            let new = sides.map(|s| root(&up, s));
            draft
                .face_mut(f)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?
                .sides = new;
        }
    }
    for (g, r) in gone {
        let rec = draft
            .remove_shell(g)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let keep = draft
            .shell_mut(r)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        keep.wires.extend(rec.wires);
        keep.lone_vertices.extend(rec.lone_vertices);
    }
    Ok(true)
}
