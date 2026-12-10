// Written for solidcorex. Apache-2.0.
//! The edge stage (74 §4.3 steps 2 and 3): each sheet edge cut at the other sheets' vertices
//! that lie within coincidence of its inside, then each pair of edges of two sheets with the
//! same ends joined where the certified symmetric Hausdorff distance of their curves is
//! within coincidence. Every distance is a [`Bracket`] from `scx_surface`'s gaps (SU6), so
//! a pair is proved within, proved beyond, or left [`Left::Undecided`]: never sampled.
//!
//! | solidcore at the pin (`heal/stitch`) | here |
//! |---|---|
//! | `bounds.rs`: `curves`, both directed gaps under an endpoint correspondence (64 cells of a centred mean-value form) | two [`curve_curve_gap`] calls, each the one-sided Hausdorff distance with no assumed correspondence, aimed [`Aim::Against`] the coincidence |
//! | `bounds.rs`: `curve_to_point`, `point_at_curve` | [`point_curve_gap`] for a vertex against an edge's inside |
//! | p2 split pass: a box tree of edges, each vertex's box grown by the tolerance, up to 10 loops | one [`BoxTree`] of edge boxes, one pass: a cut point is an existing vertex, so a cut makes no new point to cut at |
//! | p2 `glue_edges_at_vertex`: greedy per vertex, a 5-sample distance (0 for two lines) | candidates from identified ends and box overlap, accepted from a heap in (bound, ids) order; an edge with two possible partners is left open ([`Left::Ambiguous`]) |
//! | `MAX_PIECES`-style caps | a budget share per edge; a pair or touch left at it is [`Left::Undecided`] |

use core::cmp::{Ordering, Reverse};
use std::collections::{BTreeMap, BinaryHeap};

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_brep::op::{Raise, Warning, WarningKind};
use scx_brep::{
    Document, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Fin, FinOrderError, FitCause,
    Operand, Origin, PcurveWriteError, RegionId, ShellId, UseGeom, VertexId,
};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::invert::Inversion;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::{Aim, Bracket, GapError, Short, curve_curve_gap, point_curve_gap};

use crate::error::{
    EdgePending, StitchDefect, StitchError, StitchRefusal, StitchUnsupported, too_large,
};
use crate::report::{Joined, Left, Split};
use crate::stitch::{Build, measured};

/// Work charged per box candidate.
const UNIT: u64 = 1;

/// The largest group of pieces with the same ends whose pairs are all tested; a larger one
/// is searched through a box tree.
const SMALL: usize = 8;

/// A sheet edge with a curve.
struct SheetEdge<'a> {
    sheet: usize,
    /// The sheet's id.
    id: EdgeId,
    /// The draft's id.
    at: EdgeId,
    curve: &'a Curve,
    interval: Extent1d,
    reach: f64,
    /// The draft's vertices, start then end.
    ends: [VertexId; 2],
    fins: usize,
    bx: Extent3d,
}

impl SheetEdge<'_> {
    fn operand(&self) -> Operand {
        Operand::from_raw(self.sheet as u32)
    }

    fn pending(&self, why: EdgePending) -> StitchError {
        StitchError::Unsupported(StitchUnsupported::Edges {
            operand: self.operand(),
            edge: self.id,
            why,
        })
    }
}

/// A vertex of the draft, as a cut point.
struct Node {
    point: Point3,
    reach: f64,
    /// The sheets it stands for a vertex of, ascending.
    sheets: Vec<usize>,
}

/// A cut of an edge at a vertex.
struct Cut {
    at: f64,
    vertex: VertexId,
    gap: f64,
    /// How far the cut's curve and pcurve ends lie from the vertex.
    far: f64,
}

/// A piece of a sheet edge: the whole edge, or the part between two cuts.
struct Piece {
    edge: usize,
    interval: Extent1d,
    ends: [VertexId; 2],
    /// The draft's edge, once the cuts are made.
    at: EdgeId,
}

/// What a gap test proved.
#[derive(Clone, Copy)]
pub(crate) enum Test {
    /// Within the allowance, the gap at most this.
    Within(f64),
    Beyond,
    /// Straddling the allowance where the search ended: (lower, upper).
    Open(f64, f64),
}

/// The test a gap search gives against `allowance`.
pub(crate) fn test(
    r: Result<Bracket, GapError>,
    allowance: f64,
    operand: Operand,
    at: Entity,
) -> Result<Test, StitchError> {
    match r {
        Ok(b) => Ok(match b.exceeds(allowance) {
            Some(false) => Test::Within(b.upper()),
            Some(true) => Test::Beyond,
            None => Test::Open(b.lower(), b.upper()),
        }),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(StitchError::Cancelled),
        Err(GapError::Undecided { reached, .. }) => Ok(match reached.exceeds(allowance) {
            Some(true) => Test::Beyond,
            Some(false) => Test::Within(reached.upper()),
            None => Test::Open(reached.lower(), reached.upper()),
        }),
        Err(_) => Err(StitchError::Defect(StitchDefect::Query { operand, at })),
    }
}

/// Runs `f` on the edge's share and charges the main budget what it used.
/// The test of the larger of two gaps: beyond if either is, else within if both are, else
/// open between the larger of each bound.
pub(crate) fn larger(x: Test, y: Test) -> Test {
    match (x, y) {
        (_, Test::Beyond) | (Test::Beyond, _) => Test::Beyond,
        (Test::Within(a), Test::Within(b)) => Test::Within(a.max(b)),
        (Test::Open(a, b), Test::Open(c, d)) => Test::Open(a.max(c), b.max(d)),
        (Test::Open(a, b), Test::Within(c)) | (Test::Within(c), Test::Open(a, b)) => {
            Test::Open(a, b.max(c))
        }
    }
}

pub(crate) fn on_share<T>(
    share: &mut Budget,
    budget: &mut Budget,
    f: impl FnOnce(&mut Budget) -> T,
) -> Result<T, StitchError> {
    let before = share.used();
    let out = f(share);
    budget.charge(share.used().saturating_sub(before))?;
    Ok(out)
}

/// The foot of `p` on `curve` over `interval`, charged to the edge's `share` (and through it
/// to `budget`): [`Curve::invert_within`], so a NURBS curve of any degree is answered by its
/// certified search, as the pin's split pass inverts every curve kind. The analytic kinds
/// are closed forms and charge nothing.
///
/// # Errors
///
/// [`StitchError::Exhausted`] when the share or `budget` runs out and
/// [`StitchError::Cancelled`] when `stop` is set. The inversion's own refusal (a NURBS
/// curve with a weight that is not positive) is the inner `Err`.
pub(crate) fn foot(
    curve: &Curve,
    p: Point3,
    interval: &Extent1d,
    share: &mut Budget,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Inversion, CurveError>, StitchError> {
    match on_share(share, budget, |m| {
        curve.invert_within(p, Some(interval), m, stop)
    })? {
        Err(CurveError::Exhausted(e)) => Err(e.into()),
        Err(CurveError::Stopped) => Err(StitchError::Cancelled),
        r => Ok(r),
    }
}

/// The share each of `n` edges gets of what is left of `budget`.
pub(crate) fn share(budget: &Budget, n: usize) -> u64 {
    budget.remaining() / (n.max(1) as u64)
}

/// The width a joined pair's gap is bracketed to: the join was decided against the
/// coincidence, which leaves a curved pair's bracket as wide as the allowance.
const GAP_WIDTH: f64 = 1.0e-9;

/// A joined curved pair's gap tightened from the `bound` its join was decided by: both
/// directed gaps searched to [`GAP_WIDTH`], the larger upper bound. Where either search
/// ends short, its bracket's upper bound still holds, and the result is never above `bound`.
fn tightened(
    bound: f64,
    (ei, pi): (&SheetEdge<'_>, &Piece),
    (ej, pj): (&SheetEdge<'_>, &Piece),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, StitchError> {
    let mut mine = Budget::new(share(budget, 2));
    let mut upper = 0.0_f64;
    for (a, ia, b, ib) in [(ei, pi, ej, pj), (ej, pj, ei, pi)] {
        let r = on_share(&mut mine, budget, |m| {
            curve_curve_gap(
                a.curve,
                &ia.interval,
                b.curve,
                &ib.interval,
                Aim::Width(GAP_WIDTH),
                m,
                stop,
            )
        })?;
        upper = upper.max(match r {
            Ok(b) => b.upper(),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(StitchError::Cancelled),
            Err(GapError::Undecided { reached, .. }) => reached.upper(),
            Err(_) => return Ok(bound),
        });
    }
    Ok(upper.min(bound))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// What the edge stage did: the report's parts.
pub(crate) struct Edges {
    pub(crate) split: Vec<Split>,
    pub(crate) joined: Vec<Joined>,
    pub(crate) left: Vec<Left>,
}

impl Build<'_> {
    /// The edge stage over the built draft: cuts, then joins. Raises a cut vertex's accuracy
    /// to the cut's farthest end where that is beyond its reach, into `warnings` and
    /// `raised`.
    pub(crate) fn edges(
        &mut self,
        zone: f64,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
        warnings: &mut Vec<Warning>,
        raised: &mut Vec<Raise>,
    ) -> Result<Edges, StitchError> {
        let sheets = self.sheets;
        let reach =
            |a: Option<&scx_num::cert::Recorded>| a.map_or(zone, |r| r.acc.length().mm().max(zone));
        let mut edges = Vec::new();
        for (i, s) in sheets.iter().enumerate() {
            let operand = Operand::from_raw(i as u32);
            for e in s.edges() {
                budget.charge(UNIT)?;
                let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
                    continue;
                };
                // An edge the own pass squeezed away is no longer in the draft.
                if self.own && self.draft.edge(e.id()).is_none() {
                    continue;
                }
                let at = Entity::Edge(e.id());
                let bx = e
                    .bounding_box()
                    .ok_or(StitchError::Defect(StitchDefect::Query { operand, at }))?;
                let [a, b] = e.ends().map(|v| self.vertex_of(i, v));
                edges.push(SheetEdge {
                    sheet: i,
                    id: e.id(),
                    at: self.edge_of(i, e.id())?,
                    curve,
                    interval: *interval,
                    // Within a gap (RP5) an open edge reaches as far as the gap.
                    reach: match self.gap {
                        Some(g) if e.fins().len() == 1 => reach(e.accuracy()).max(g),
                        _ => reach(e.accuracy()),
                    },
                    ends: [a?, b?],
                    fins: e.fins().len(),
                    bx,
                });
            }
        }
        // A sheet's own pass cuts nothing: its cuts are at other sheets' vertices.
        let (cuts, mut left) = if self.own {
            (edges.iter().map(|_| Vec::new()).collect(), Vec::new())
        } else {
            let nodes = self.nodes(zone)?;
            self.cuts(&edges, &nodes, budget, stop)?
        };
        let (pieces, split) = self.cut(&edges, &cuts, zone, warnings, raised)?;
        for p in &pieces {
            let e = edges
                .get(p.edge)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            self.edge_name.insert(p.at, (e.operand(), e.id));
        }
        let (joined, more) = self.join(&edges, &pieces, doc, budget, stop, warnings, raised)?;
        left.extend(more);
        left.sort_by(|a, b| {
            a.edge().cmp(&b.edge()).then_with(|| match (a, b) {
                (Left::Undecided { with: x, .. }, Left::Undecided { with: y, .. }) => x.cmp(y),
                _ => Ordering::Equal,
            })
        });
        Ok(Edges {
            split,
            joined,
            left,
        })
    }

    /// Each draft vertex as a cut point: its point, reach and sheets.
    fn nodes(&self, zone: f64) -> Result<BTreeMap<VertexId, Node>, StitchError> {
        let mut nodes: BTreeMap<VertexId, Node> = BTreeMap::new();
        for (k, it) in self.ix.items.iter().enumerate() {
            let v = self
                .at
                .get(k)
                .copied()
                .flatten()
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            let sheet = it.operand.index();
            if let Some(n) = nodes.get_mut(&v) {
                if !n.sheets.contains(&sheet) {
                    n.sheets.push(sheet);
                    n.sheets.sort_unstable();
                }
                continue;
            }
            let rec = self
                .draft
                .vertex(v)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            nodes.insert(
                v,
                Node {
                    point: rec.point(),
                    reach: rec
                        .accuracy()
                        .map_or(zone, |r| r.acc.length().mm().max(zone)),
                    sheets: vec![sheet],
                },
            );
        }
        Ok(nodes)
    }

    /// The cuts of each edge: a vertex of a sheet the edge's is not, within coincidence of
    /// the edge's inside, found through one box tree of the edges and proved by
    /// [`point_curve_gap`]. A vertex the gap leaves open is [`Left::Undecided`].
    fn cuts(
        &self,
        edges: &[SheetEdge<'_>],
        nodes: &BTreeMap<VertexId, Node>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Vec<Cut>>, Vec<Left>), StitchError> {
        let boxes: Vec<Extent3d> = edges.iter().map(|e| e.bx).collect();
        let tree = BoxTree::new(&boxes);
        let mut near: Vec<Vec<VertexId>> = edges.iter().map(|_| Vec::new()).collect();
        let mut tested = 0usize;
        // One space for every query: the walk's buffers are allocated once, not per vertex.
        let mut space = Overlaps::new();
        for (&v, node) in nodes {
            stop.check()?;
            let q = Extent3d::from_point(node.point).ok_or_else(|| {
                StitchError::Defect(StitchDefect::Query {
                    operand: Operand::from_raw(node.sheets.first().copied().unwrap_or(0) as u32),
                    at: Entity::Vertex(v),
                })
            })?;
            // An edge's box holds every point within its reach; a vertex reaching farther
            // grows the query by its own.
            for &k in tree.overlapping_in(&q, node.reach, &mut space) {
                budget.charge(UNIT)?;
                let (Some(e), Some(slot)) = (edges.get(k), near.get_mut(k)) else {
                    continue;
                };
                if e.ends.contains(&v) || node.sheets.contains(&e.sheet) {
                    continue;
                }
                if slot.is_empty() {
                    tested += 1;
                }
                slot.push(v);
            }
        }
        // Half of what is left goes to the cuts, so the joins after them keep a share.
        let each = share(budget, tested.saturating_mul(2));
        let mut cuts: Vec<Vec<Cut>> = edges.iter().map(|_| Vec::new()).collect();
        let mut left = Vec::new();
        for ((e, vs), out) in edges.iter().zip(&near).zip(&mut cuts) {
            if vs.is_empty() {
                continue;
            }
            stop.check()?;
            let mut mine = Budget::new(each);
            for v in vs {
                let node = nodes
                    .get(v)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?;
                let allowance = node.reach.max(e.reach);
                let r = on_share(&mut mine, budget, |b| {
                    point_curve_gap(
                        node.point,
                        e.curve,
                        &e.interval,
                        Aim::Against(allowance),
                        b,
                        stop,
                    )
                })?;
                match test(r, allowance, e.operand(), Entity::Edge(e.id))? {
                    Test::Beyond => {}
                    Test::Open(lower, upper) => left.push(Left::Undecided {
                        edge: e.at,
                        with: Entity::Vertex(*v),
                        lower: mm(lower),
                        upper: mm(upper),
                        allowance: mm(allowance),
                    }),
                    Test::Within(gap) => {
                        if e.fins == 0 {
                            return Err(e.pending(EdgePending::Wire));
                        }
                        let at = foot(e.curve, node.point, &e.interval, &mut mine, budget, stop)?;
                        let foot = match at {
                            Ok(Inversion::Inside(f)) => f,
                            Ok(_) => return Err(e.pending(EdgePending::NearEnd)),
                            Err(_) => return Err(e.pending(EdgePending::NurbsFoot)),
                        };
                        let (lo, hi) = (e.interval.min(), e.interval.max());
                        if !(foot.at > lo && foot.at < hi) {
                            return Err(e.pending(EdgePending::NearEnd));
                        }
                        out.push(Cut {
                            at: foot.at,
                            vertex: *v,
                            gap,
                            far: self.far(e, foot.at, node.point)?,
                        });
                    }
                }
            }
        }
        Ok((cuts, left))
    }

    /// How far from `p` a cut at `t` puts the edge's curve end and each use's surface point.
    fn far(&self, e: &SheetEdge<'_>, t: f64, p: Point3) -> Result<f64, StitchError> {
        let edge = self
            .sheet(e.sheet)?
            .edge(e.id)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let mut far = e.curve.point(t).distance(p);
        for u in edge.uses() {
            let at = match u.geom() {
                UseGeom::Pcurve { curve, .. } => u.face().surface().point(curve.point(t)),
                UseGeom::Point(uv) => u.face().surface().point(*uv),
            };
            far = far.max(at.distance(p));
        }
        Ok(far)
    }

    /// Makes the cuts in the draft: each cut edge keeps its id for its first piece and
    /// gains a new edge, derived from it, for each other; each face's use of it becomes
    /// the pieces' uses in its sense, the pcurve cut at the same parameters. Gives every
    /// piece of every edge, and the report's splits.
    fn cut(
        &mut self,
        edges: &[SheetEdge<'_>],
        cuts: &[Vec<Cut>],
        zone: f64,
        warnings: &mut Vec<Warning>,
        raised: &mut Vec<Raise>,
    ) -> Result<(Vec<Piece>, Vec<Split>), StitchError> {
        let mut pieces = Vec::new();
        let mut split = Vec::new();
        let mut raise: BTreeMap<VertexId, f64> = BTreeMap::new();
        for (k, (e, cs)) in edges.iter().zip(cuts).enumerate() {
            if cs.is_empty() {
                pieces.push(Piece {
                    edge: k,
                    interval: e.interval,
                    ends: e.ends,
                    at: e.at,
                });
                continue;
            }
            let mut cs: Vec<&Cut> = cs.iter().collect();
            cs.sort_by(|a, b| a.at.total_cmp(&b.at).then(a.vertex.cmp(&b.vertex)));
            let mut ts = vec![e.interval.min()];
            ts.extend(cs.iter().map(|c| c.at));
            ts.push(e.interval.max());
            let mut ends = vec![e.ends[0]];
            ends.extend(cs.iter().map(|c| c.vertex));
            ends.push(e.ends[1]);
            let mut ids = Vec::with_capacity(ts.len() - 1);
            for (j, w) in ts.windows(2).enumerate() {
                let (&[a, b], (Some(&v0), Some(&v1))) = (w, (ends.get(j), ends.get(j + 1))) else {
                    return Err(StitchError::Defect(StitchDefect::Draft));
                };
                let interval = Extent1d::new(a, b)
                    .filter(|_| a < b)
                    .ok_or_else(|| e.pending(EdgePending::SameFoot))?;
                let id = if j == 0 {
                    let g = self
                        .draft
                        .edge_mut(e.at)
                        .ok_or(StitchError::Defect(StitchDefect::Draft))?;
                    g.shape = EdgeShape::Curve {
                        curve: e.curve.clone(),
                        interval,
                    };
                    g.ends[1] = v1;
                    e.at
                } else {
                    let before = self
                        .draft
                        .edge(e.at)
                        .ok_or(StitchError::Defect(StitchDefect::Draft))?
                        .accuracy()
                        .copied();
                    let mut g = EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: e.curve.clone(),
                            interval,
                        },
                        [v0, v1],
                    );
                    g.accuracy = before.map(std::sync::Arc::new);
                    let id = self.draft.add_edge(g).map_err(too_large)?;
                    self.draft
                        .derive(id, Origin::Edge(e.at))
                        .map_err(crate::error::draft_defect)?;
                    id
                };
                ids.push(id);
                pieces.push(Piece {
                    edge: k,
                    interval,
                    ends: [v0, v1],
                    at: id,
                });
            }
            self.cut_uses(e.at, &ids, &ts)?;
            for (c, id) in cs.iter().zip(&ids) {
                split.push(Split {
                    edge: *id,
                    vertex: c.vertex,
                    from: (e.operand(), e.id),
                    gap: mm(c.gap),
                });
                let f = raise.entry(c.vertex).or_insert(0.0);
                *f = f.max(c.far);
            }
        }
        for (v, far) in raise {
            self.raise_vertex(v, far, zone, warnings, raised)?;
        }
        split.sort_by_key(|s| (s.edge, s.vertex));
        Ok((pieces, split))
    }

    /// Each face's use of `edge` replaced by the uses of its pieces `ids` (over `ts`), in
    /// the use's sense; the pieces take the edge's radial order.
    fn cut_uses(&mut self, edge: EdgeId, ids: &[EdgeId], ts: &[f64]) -> Result<(), StitchError> {
        let fins: Vec<_> = self
            .draft
            .edge(edge)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?
            .fins()
            .collect();
        let mut faces: Vec<FaceId> = fins.iter().map(|f| f.face).collect();
        faces.sort_unstable();
        faces.dedup();
        let spans: Vec<Extent1d> = ts
            .windows(2)
            .filter_map(|w| match w {
                &[a, b] => Extent1d::new(a, b),
                _ => None,
            })
            .collect();
        for f in faces {
            self.draft
                .edit_face(f, |rec| {
                    for lp in &mut rec.loops {
                        let mut uses = Vec::with_capacity(lp.uses.len() + ids.len());
                        for u in lp.uses.drain(..) {
                            if u.edge != edge {
                                uses.push(u);
                                continue;
                            }
                            let mut parts: Vec<_> = ids
                                .iter()
                                .zip(&spans)
                                .map(|(&id, &span)| {
                                    let mut w = u.clone();
                                    w.edge = id;
                                    if let UseGeom::Pcurve { interval, .. } = &mut w.geom {
                                        *interval = span;
                                    }
                                    w
                                })
                                .collect();
                            if u.sense == Sense::Reversed {
                                parts.reverse();
                            }
                            uses.extend(parts);
                        }
                        lp.uses = uses;
                    }
                })
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        }
        for &id in ids.get(1..).unwrap_or_default() {
            self.draft
                .adjacency_mut(id)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?
                .fins
                .clone_from(&fins);
        }
        Ok(())
    }

    /// Raises the draft vertex `v` to `far`, `Measured`, where that is beyond its reach;
    /// a raise the identification made is grown in place.
    fn raise_vertex(
        &mut self,
        v: VertexId,
        far: f64,
        zone: f64,
        warnings: &mut Vec<Warning>,
        raised: &mut Vec<Raise>,
    ) -> Result<(), StitchError> {
        let rec = self
            .draft
            .vertex_mut(v)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let before = rec.accuracy.as_ref().map(|r| r.acc);
        let reach = before.map_or(zone, |a| a.length().mm().max(zone));
        if far <= reach {
            return Ok(());
        }
        let after = measured(far).ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let acc = after.acc;
        rec.accuracy = Some(after);
        let entity = Entity::Vertex(v);
        if let Some(r) = raised.iter_mut().find(|r| r.entity == entity) {
            r.after = acc;
        } else {
            raised.push(Raise {
                entity,
                before: before.unwrap_or(Accuracy::ZERO),
                after: acc,
            });
            warnings.push(Warning {
                entity,
                kind: WarningKind::AccuracyRaised,
            });
        }
        Ok(())
    }

    /// Raises the draft edge `e` to `far`, `Measured`, where that is beyond its reach: the
    /// certified gap a projected pcurve of its curve leaves, which bounds the curve's
    /// distance from that face.
    fn raise_edge(
        &mut self,
        e: EdgeId,
        far: f64,
        zone: f64,
        warnings: &mut Vec<Warning>,
        raised: &mut Vec<Raise>,
    ) -> Result<(), StitchError> {
        let rec = self
            .draft
            .edge_mut(e)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let before = rec.accuracy.as_ref().map(|r| r.acc);
        let reach = before.map_or(zone, |a| a.length().mm().max(zone));
        if far <= reach {
            return Ok(());
        }
        let after = measured(far).ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let acc = after.acc;
        rec.accuracy = Some(after);
        let entity = Entity::Edge(e);
        if let Some(r) = raised.iter_mut().find(|r| r.entity == entity) {
            r.after = acc;
        } else {
            raised.push(Raise {
                entity,
                before: before.unwrap_or(Accuracy::ZERO),
                after: acc,
            });
            warnings.push(Warning {
                entity,
                kind: WarningKind::AccuracyRaised,
            });
        }
        Ok(())
    }

    /// Joins pieces of two sheets with the same ends: candidates from the ends and box
    /// overlap, each proved by both directed [`curve_curve_gap`]s on the lead piece's
    /// budget share, accepted from a heap in (bound, ids) order where neither piece has
    /// another possible partner.
    fn join(
        &mut self,
        edges: &[SheetEdge<'_>],
        pieces: &[Piece],
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
        warnings: &mut Vec<Warning>,
        raised: &mut Vec<Raise>,
    ) -> Result<(Vec<Joined>, Vec<Left>), StitchError> {
        let edge = |p: &Piece| {
            edges
                .get(p.edge)
                .ok_or(StitchError::Defect(StitchDefect::Draft))
        };
        let mut by_ends: BTreeMap<[VertexId; 2], Vec<usize>> = BTreeMap::new();
        for (k, p) in pieces.iter().enumerate() {
            let [a, b] = p.ends;
            by_ends.entry([a.min(b), a.max(b)]).or_default().push(k);
        }
        // Candidate pairs, by lead piece.
        let mut lead: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let mut space = Overlaps::new();
        for ks in by_ends.values() {
            stop.check()?;
            for (i, js) in candidates(ks, pieces, edges, self.own, budget, &mut space)? {
                lead.entry(i).or_default().extend(js);
            }
        }
        // One more than the leads: a lone lead keeps a part of the budget for the joins after it.
        let each = share(budget, lead.len() + 1);
        let mut tests: Vec<(usize, usize, Test, f64)> = Vec::new();
        for (&i, js) in &lead {
            stop.check()?;
            let mut mine = Budget::new(each);
            for &j in js {
                let (Some(pi), Some(pj)) = (pieces.get(i), pieces.get(j)) else {
                    continue;
                };
                let (ei, ej) = (edge(pi)?, edge(pj)?);
                let allowance = ei.reach.max(ej.reach);
                let aim = Aim::Against(allowance);
                // Each directed gap in turn, the symmetric one the larger: past the first
                // proved beyond, the rest cannot change it.
                let mut both = Test::Within(0.0);
                if let (Curve::Line(_), Curve::Line(_)) = (ei.curve, ej.curve) {
                    // A point's distance from a segment is convex along another segment,
                    // so each directed gap of two segments is at one of the ends: four
                    // point gaps are the whole symmetric gap.
                    let ends = |e: &SheetEdge<'_>, iv: &Extent1d| {
                        [e.curve.point(iv.min()), e.curve.point(iv.max())]
                    };
                    let probes = ends(ei, &pi.interval)
                        .map(|p| (p, ej, pj))
                        .into_iter()
                        .chain(ends(ej, &pj.interval).map(|p| (p, ei, pi)));
                    for (p, e, piece) in probes {
                        if matches!(both, Test::Beyond) {
                            break;
                        }
                        let r = on_share(&mut mine, budget, |m| {
                            point_curve_gap(p, e.curve, &piece.interval, aim, m, stop)
                        })?;
                        both = larger(both, test(r, allowance, e.operand(), Entity::Edge(e.id))?);
                    }
                } else {
                    for (a, ia, b, ib) in [(ei, pi, ej, pj), (ej, pj, ei, pi)] {
                        if matches!(both, Test::Beyond) {
                            break;
                        }
                        let r = on_share(&mut mine, budget, |m| {
                            curve_curve_gap(
                                a.curve,
                                &ia.interval,
                                b.curve,
                                &ib.interval,
                                aim,
                                m,
                                stop,
                            )
                        })?;
                        both = larger(both, test(r, allowance, a.operand(), Entity::Edge(a.id))?);
                    }
                }
                tests.push((i, j, both, allowance));
            }
        }
        // Each piece's possible partners: proved within, or open.
        let mut maybe: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &(i, j, t, _) in &tests {
            if !matches!(t, Test::Beyond) {
                maybe.entry(i).or_default().push(j);
                maybe.entry(j).or_default().push(i);
            }
        }
        let alone = |k: usize| maybe.get(&k).is_some_and(|v| v.len() == 1);
        let mut left = Vec::new();
        let mut heap = BinaryHeap::new();
        for &(i, j, t, allowance) in &tests {
            match t {
                Test::Within(gap) if alone(i) && alone(j) => {
                    heap.push(Reverse((order_key(gap), i, j, order_key(allowance))));
                }
                Test::Beyond | Test::Within(_) => {}
                Test::Open(lower, upper) => {
                    let (Some(pi), Some(pj)) = (pieces.get(i), pieces.get(j)) else {
                        continue;
                    };
                    left.push(Left::Undecided {
                        edge: pi.at.min(pj.at),
                        with: Entity::Edge(pi.at.max(pj.at)),
                        lower: mm(lower),
                        upper: mm(upper),
                        allowance: mm(allowance),
                    });
                }
            }
        }
        for (&k, partners) in &maybe {
            if partners.len() > 1 {
                let at = |k: &usize| pieces.get(*k).map(|p| p.at);
                let mut partners: Vec<EdgeId> = partners.iter().filter_map(at).collect();
                partners.sort_unstable();
                left.push(Left::Ambiguous {
                    edge: at(&k).ok_or(StitchError::Defect(StitchDefect::Draft))?,
                    partners,
                });
            }
        }
        let mut joined = Vec::new();
        let mut shells = Shells::default();
        while let Some(Reverse((key, i, j, allowance))) = heap.pop() {
            stop.check()?;
            let (Some(pi), Some(pj)) = (pieces.get(i), pieces.get(j)) else {
                return Err(StitchError::Defect(StitchDefect::Draft));
            };
            let (ei, ej) = (edge(pi)?, edge(pj)?);
            let (keep, gone) = if keep_order((ei, pi), (ej, pj)) == Ordering::Greater {
                ((ej, pj), (ei, pi))
            } else {
                ((ei, pi), (ej, pj))
            };
            let mut bound = f64::from_bits(key);
            // one curve on both sides (two pieces of one cut curve): the join's gap is the
            // closed bound of the overhangs' enclosures (`curve_curve_gap`'s same-curve bound,
            // SD300) wherever that is within the allowance, already about the overhang's own
            // chord, so it is not searched again; it is only the gap reported
            if bound > GAP_WIDTH
                && !matches!((ei.curve, ej.curve), (Curve::Line(_), Curve::Line(_)))
                && ei.curve != ej.curve
            {
                bound = tightened(bound, (ei, pi), (ej, pj), budget, stop)?;
            }
            let near = f64::from_bits(allowance) + gone.0.reach;
            let (s, sides) = self.glue(keep, gone, near, doc, budget, stop, warnings, raised)?;
            for pair in sides {
                shells.join(pair);
            }
            warnings.push(Warning {
                entity: Entity::Edge(s),
                kind: WarningKind::Coincident,
            });
            joined.push(Joined {
                edge: s,
                gap: mm(bound),
            });
        }
        self.merge_shells(&shells)?;
        joined.sort_by_key(|j| j.edge);
        Ok((joined, left))
    }

    /// Every face's sides and every wire and lone vertex moved to its shell's class's
    /// least shell, and the others removed: the joined sheets are one shell each.
    fn merge_shells(&mut self, shells: &Shells) -> Result<(), StitchError> {
        if shells.up.is_empty() {
            return Ok(());
        }
        let faces: Vec<FaceId> = self.draft.faces().map(scx_brep::Face::id).collect();
        for f in faces {
            let sides = self
                .draft
                .face(f)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?
                .record()
                .sides;
            let to = sides.map(|s| shells.root(s));
            if to != sides {
                self.draft
                    .face_mut(f)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?
                    .sides = to;
            }
        }
        for &gone in shells.up.keys() {
            let root = shells.root(gone);
            if root == gone {
                continue;
            }
            let rec = self
                .draft
                .remove_shell(gone)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            let keep = self
                .draft
                .shell_mut(root)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            keep.wires.extend(rec.wires);
            keep.lone_vertices.extend(rec.lone_vertices);
        }
        Ok(())
    }

    /// Joins the piece `gone` onto `keep`: the faces of `gone` take `keep` in its sense,
    /// with pcurves written from its curve, and `gone` is merged into it. `near` is how far
    /// the join proved `keep`'s curve from the faces of `gone`: the coincidence it was
    /// joined within, plus `gone`'s own reach from its faces. Where `keep`'s curve has no
    /// exact pcurve on such a face, the use gets its projection's, with the certified gap
    /// recorded as its bound (74 §40); a gap past the kept edge's reach raises that too.
    /// Where `gone` is the same curve as `keep` over the same interval, its faces' uses
    /// stay as they are (row PF2024).
    #[allow(clippy::too_many_arguments)]
    fn glue(
        &mut self,
        (ek, pk): (&SheetEdge<'_>, &Piece),
        (eg, pg): (&SheetEdge<'_>, &Piece),
        near: f64,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
        warnings: &mut Vec<Warning>,
        raised: &mut Vec<Raise>,
    ) -> Result<(EdgeId, Vec<[ShellId; 2]>), StitchError> {
        let (s, a) = (pk.at, pg.at);
        let fins = |d: &scx_brep::Draft, e: EdgeId| {
            d.edge(e)
                .map(|e| e.fins().collect::<Vec<_>>())
                .ok_or(StitchError::Defect(StitchDefect::Draft))
        };
        let (fs, fa) = (fins(&self.draft, s)?, fins(&self.draft, a)?);
        if fs.is_empty() {
            return Err(ek.pending(EdgePending::Wire));
        }
        if fa.is_empty() {
            return Err(eg.pending(EdgePending::Wire));
        }
        // More than two fins: the faces of `gone` go in among the kept edge's by angle once
        // their pcurves are written ([`Self::radial`]), as the pin's glue puts a face into
        // an edge's radial order (`edit_glue_edges`).
        let radial = fs.len() + fa.len() > 2;
        // A face of one fin has one shell on both sides (`finish`'s sides rule).
        let shell = |d: &scx_brep::Draft, f: FaceId| -> Result<(ShellId, RegionId), StitchError> {
            let s = d
                .face(f)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?
                .record()
                .sides[0];
            let r = d
                .shell(s)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?
                .record()
                .region;
            Ok((s, r))
        };
        let (Some(f0), Some(f1)) = (fs.first(), fa.first()) else {
            return Err(StitchError::Defect(StitchDefect::Draft));
        };
        let ((s0, r0), (s1, r1)) = (shell(&self.draft, f0.face)?, shell(&self.draft, f1.face)?);
        if !radial && r0 != r1 {
            // One shell cannot lie in two regions: the faces bound different spaces, which
            // only a face inside a solid operand gives.
            return Err(StitchError::Refused(StitchRefusal::RegionsMeet {
                edges: [(ek.operand(), ek.id), (eg.operand(), eg.id)],
            }));
        }
        let reversed = if pk.ends[0] == pk.ends[1] {
            let dir = |e: &SheetEdge<'_>, p: &Piece| {
                e.curve.tangent_dir(p.interval.min(), Approach::Above)
            };
            match (dir(ek, pk), dir(eg, pg)) {
                (Some(x), Some(y)) if x.dot(*y) > 0.5 => false,
                (Some(x), Some(y)) if x.dot(*y) < -0.5 => true,
                _ => return Err(ek.pending(EdgePending::Direction)),
            }
        } else {
            pk.ends[0] != pg.ends[0]
        };
        let mut faces: Vec<FaceId> = fa.iter().map(|f| f.face).collect();
        faces.sort_unstable();
        faces.dedup();
        for &f in &faces {
            self.draft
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
        self.draft
            .merge_edge(a, s)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        // The same curve over the same interval: the faces of `gone` keep their uses as
        // they are, each pcurve written for these very bits, with its recorded bound (the
        // pin's glue keeps the deleted edge's trims, `edit_glue_edges`). Nothing is
        // projected or fitted again; the kept edge reaches as far as those bounds.
        if !reversed && ek.curve == eg.curve && pk.interval == pg.interval {
            let zone = doc.resolution().zone().mm();
            let mut far = zone;
            for &f in &faces {
                let face = self
                    .draft
                    .face(f)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?;
                for u in face.record().loops.iter().flat_map(|l| l.uses.iter()) {
                    if let (true, Some(b)) = (u.edge == s, u.bound.as_ref()) {
                        far = far.max(b.acc.length().mm());
                    }
                }
            }
            self.raise_edge(s, far, zone, warnings, raised)?;
            return if radial {
                self.radial((ek, eg), s, zone)
            } else {
                Ok((s, vec![[s0, s1]]))
            };
        }
        let mut worst: Option<f64> = None;
        let cancelled = |c: &PcurveWriteError| {
            matches!(
                c,
                PcurveWriteError::Gap {
                    cause: GapError::Undecided {
                        why: Short::Stopped,
                        ..
                    },
                    ..
                }
            )
        };
        for f in faces {
            let gaps: Vec<f64> = match self.draft.write_pcurves_projecting(
                f,
                &doc,
                Length::from_mm(near),
                budget,
                stop,
            ) {
                Ok(projected) => projected
                    .iter()
                    .filter(|p| p.edge == s)
                    .map(|p| p.gap.upper())
                    .collect(),
                // The pin's `create_uv_trim_curve`: where the kept curve has no exact
                // trim curve on the face, it is fitted (`surface_drop_curve`), here as
                // the fitting writer fits one (BR9), its certified gap the bound.
                Err(PcurveWriteError::NeedsFit { .. } | PcurveWriteError::OffSurface { .. }) => {
                    self.draft
                        .write_pcurves_fitting(f, &doc, scx_brep::op::Proofs::Prove, budget, stop)
                        .map_err(|cause| match cause {
                            PcurveWriteError::Fit {
                                cause: FitCause::Stopped,
                                ..
                            } => StitchError::Cancelled,
                            PcurveWriteError::NeedsFit { .. }
                            | PcurveWriteError::OffSurface { .. }
                            | PcurveWriteError::Fit { .. } => ek.pending(EdgePending::Fit),
                            cause => StitchError::Defect(StitchDefect::Pcurve { face: f, cause }),
                        })?
                        .iter()
                        .filter(|u| u.edge == s)
                        .map(|u| u.bound)
                        .collect()
                }
                Err(cause) if cancelled(&cause) => return Err(StitchError::Cancelled),
                Err(cause) => {
                    return Err(StitchError::Defect(StitchDefect::Pcurve { face: f, cause }));
                }
            };
            for g in gaps {
                worst = Some(worst.map_or(g, |w| w.max(g)));
            }
        }
        let zone = doc.resolution().zone().mm();
        if let Some(far) = worst {
            self.raise_edge(s, far, zone, warnings, raised)?;
        }
        if radial {
            return self.radial((ek, eg), s, zone);
        }
        Ok((s, vec![[s0, s1]]))
    }

    /// The joined edge `s` of more than two fins put in radial order
    /// ([`Draft::order_fins`](scx_brep::Draft::order_fins)), with the shells that meet
    /// across each sector between two fins: a sector is one piece of space, so they are one
    /// shell (the pin's `edit_glue_edges` merging the shells about a glued edge).
    ///
    /// # Errors
    ///
    /// [`EdgePending::Radial`] where two faces leave the edge alike to second order (no
    /// order is proved); [`StitchRefusal::RegionsMeet`] where a sector lies between shells of
    /// two regions (a face of one operand inside another's solid).
    fn radial(
        &mut self,
        (ek, eg): (&SheetEdge<'_>, &SheetEdge<'_>),
        s: EdgeId,
        zone: f64,
    ) -> Result<(EdgeId, Vec<[ShellId; 2]>), StitchError> {
        let draft = || StitchError::Defect(StitchDefect::Draft);
        self.draft
            .order_fins(s, zone)
            .map_err(|cause| match cause {
                FinOrderError::Tied { .. } => ek.pending(EdgePending::Radial),
                _ => draft(),
            })?;
        let fins: Vec<Fin> = self.draft.edge(s).ok_or_else(draft)?.fins().collect();
        let after = |sense: Sense| match sense {
            Sense::Forward => FaceSide::Front,
            Sense::Reversed => FaceSide::Back,
        };
        let side = |d: &scx_brep::Draft,
                    f: Fin,
                    k: FaceSide|
         -> Result<(ShellId, RegionId), StitchError> {
            let sh = d.face(f.face).ok_or_else(draft)?.record().side(k);
            Ok((sh, d.shell(sh).ok_or_else(draft)?.record().region))
        };
        let mut sectors = Vec::with_capacity(fins.len());
        for (i, &fin) in fins.iter().enumerate() {
            let next = fins.get((i + 1) % fins.len()).copied().ok_or_else(draft)?;
            let (a, ra) = side(&self.draft, fin, after(fin.sense))?;
            let (b, rb) = side(&self.draft, next, after(next.sense).other())?;
            if ra != rb {
                return Err(StitchError::Refused(StitchRefusal::RegionsMeet {
                    edges: [(ek.operand(), ek.id), (eg.operand(), eg.id)],
                }));
            }
            sectors.push([a, b]);
        }
        Ok((s, sectors))
    }
}

/// The shells joins put together: a union-find, each class led by its least shell.
#[derive(Default)]
struct Shells {
    up: BTreeMap<ShellId, ShellId>,
}

impl Shells {
    fn root(&self, mut s: ShellId) -> ShellId {
        while let Some(&p) = self.up.get(&s) {
            if p == s {
                break;
            }
            s = p;
        }
        s
    }

    fn join(&mut self, [a, b]: [ShellId; 2]) {
        let (ra, rb) = (self.root(a), self.root(b));
        let (lo, hi) = (ra.min(rb), ra.max(rb));
        self.up.entry(lo).or_insert(lo);
        self.up.insert(hi, lo);
        self.up.entry(a).or_insert(lo);
        self.up.entry(b).or_insert(lo);
    }
}

/// Pieces sharing both ends, grouped by `ks` (ascending): each piece with the later pieces
/// of another sheet that can be its partner, as `(lead, partners ascending)`, leads
/// ascending.
///
/// A pair can be within the larger reach only if each piece's midpoint (a point of its
/// curve) lies within that reach of the other's edge box, which holds the whole curve.
/// Boxes alone do not separate pieces that share ends (every meridian of a sphere spans
/// the pole to pole box), but a midpoint does: a group of more than [`SMALL`] pieces
/// searches a box tree over the edge boxes for each midpoint, the rest test each pair. The
/// pairs kept are the pairs of the box test over the edge boxes that also pass the
/// midpoint test, in the same order whichever way they were found.
fn candidates(
    ks: &[usize],
    pieces: &[Piece],
    edges: &[SheetEdge<'_>],
    own: bool,
    budget: &mut Budget,
    space: &mut Overlaps,
) -> Result<Vec<(usize, Vec<usize>)>, StitchError> {
    let draft = || StitchError::Defect(StitchDefect::Draft);
    // Each piece's edge and the point at its midpoint.
    let mut ms: Vec<(&SheetEdge<'_>, Extent3d)> = Vec::with_capacity(ks.len());
    for &k in ks {
        let p = pieces.get(k).ok_or_else(draft)?;
        let e = edges.get(p.edge).ok_or_else(draft)?;
        let m = Extent3d::from_point(e.curve.point(p.interval.mid())).ok_or_else(draft)?;
        ms.push((e, m));
    }
    let reach = ms.iter().fold(0.0f64, |r, (e, _)| r.max(e.reach));
    // Whether the pair (x, y) of the group, x before y, can be partners.
    let possible = |x: usize, y: usize| -> bool {
        let (Some((ex, mx)), Some((ey, my))) = (ms.get(x), ms.get(y)) else {
            return false;
        };
        let t = ex.reach.max(ey.reach);
        // Two sheets' edges between sheets; in a sheet's own pass, two of its open edges
        // (a seam the face then uses twice).
        let partners = if own {
            ex.fins == 1 && ey.fins == 1
        } else {
            ex.sheet != ey.sheet
        };
        partners
            && !ex.bx.are_disjoint(&ey.bx, t)
            && !ey.bx.are_disjoint(mx, t)
            && !ex.bx.are_disjoint(my, t)
    };
    let mut out = Vec::new();
    if ks.len() <= SMALL {
        for (x, &i) in ks.iter().enumerate() {
            let mut js = Vec::new();
            for (y, &j) in ks.iter().enumerate().skip(x + 1) {
                budget.charge(UNIT)?;
                if possible(x, y) {
                    js.push(j);
                }
            }
            if !js.is_empty() {
                out.push((i, js));
            }
        }
        return Ok(out);
    }
    let boxes: Vec<Extent3d> = ms.iter().map(|(e, _)| e.bx).collect();
    let tree = BoxTree::new(&boxes);
    for (x, (_, m)) in ms.iter().enumerate() {
        let mut js = Vec::new();
        // The tree's answer is ascending in the group's order, which is the pieces'.
        for &y in tree.overlapping_in(m, reach, space) {
            if y > x {
                budget.charge(UNIT)?;
                if possible(x, y)
                    && let Some(&j) = ks.get(y)
                {
                    js.push(j);
                }
            }
        }
        if let (false, Some(&i)) = (js.is_empty(), ks.get(x)) {
            out.push((i, js));
        }
    }
    Ok(out)
}

/// A gap's heap key: a bound not below zero orders as its bits.
fn order_key(gap: f64) -> u64 {
    if gap > 0.0 { gap.to_bits() } else { 0 }
}

/// The order a joined pair's kept piece is chosen by: the smallest reach, then the lowest
/// curve midpoint, then sheet, id and place along the edge (as the vertices' rule, so
/// permuted sheets keep the same curve).
fn keep_order((ea, pa): (&SheetEdge<'_>, &Piece), (eb, pb): (&SheetEdge<'_>, &Piece)) -> Ordering {
    let (ma, mb) = (
        ea.curve.point(pa.interval.mid()),
        eb.curve.point(pb.interval.mid()),
    );
    ea.reach
        .total_cmp(&eb.reach)
        .then(ma.x.total_cmp(&mb.x))
        .then(ma.y.total_cmp(&mb.y))
        .then(ma.z.total_cmp(&mb.z))
        .then(ea.sheet.cmp(&eb.sheet))
        .then(ea.id.cmp(&eb.id))
        .then(pa.interval.min().total_cmp(&pb.interval.min()))
}
