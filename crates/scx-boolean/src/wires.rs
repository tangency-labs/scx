// Written for solidcorex. Apache-2.0.
//! Wire edges and isolated vertices of the operands of a Boolean or a merge (PT60; the pin's
//! `merge/p5.rs` `collect_wires_and_shell_vertices`, `intersect_wire_lamina_edges` and
//! `intersect_shell_vertices` of `topology_intersector/p1.rs`).
//!
//! An edge no face uses (a *wire*) and a vertex no edge uses are not boundary of any region,
//! so the six stages that build a solid never meet them. They are kept or dropped by where
//! they lie against the other operands, after the stages have run on the operands without them:
//!
//! 1. The wires and lone vertices of an operand are taken out of a copy of it
//!    ([`Wires::of`]): a shell that holds nothing else goes with them, a shell that also
//!    holds faces stays with its faces (PF1294; the pin's `intersect_topology` meets wire
//!    edges in any shell). A wire's end at a vertex a face's edge also uses stays in the
//!    copy: the wire is *attached* there. The stages run on the copies.
//! 2. Each wire edge is cut where it meets each other operand
//!    ([`wire_cuts`](crate::contact): the stage 2 tests of an edge against the other's faces,
//!    edges and vertices), and the stretches between the cuts are each placed by the class of
//!    the point in the middle of the stretch: no stretch crosses a face, so one point places it.
//!    A wire that passes a place where it would be cut more than once is refused ([`cuts`]).
//! 3. The selection decides which stay, by one rule for every operation: a stretch of operand
//!    `i` lying where the other operands make the cell `m` stays when adding `i` to `m` changes
//!    whether the cell is solid in the result (`rule.solid(m + i) != rule.solid(m)`), so the
//!    stretch lies on the boundary between solid and void that `i` would make. For two operands
//!    this is the pin's rule: `a`'s wires are removed by a union or a subtraction where they lie
//!    in `b`'s material and by an intersection where they lie in `b`'s void; `b`'s are kept by a
//!    union in `a`'s void and by a subtraction or an intersection in `a`'s material (the pin
//!    keeps a tool's wires inside the target).
//!    - On a face of another operand: operand 0's take the region in front of that face; the
//!      others' are dropped.
//!    - On an edge or vertex of another operand: operand 0's stay; another's stay where the
//!      selection keeps that operand's material alone or in common with operand 0 (a union or
//!      an intersection, not a subtraction), unless the result already has the edge there: a `b`
//!      wire along an `a` edge that the operation removes is kept as a wire, as the pin keeps
//!      its mate.
//!    - Lone vertices follow the same rule; on the boundary they are operand 0's kept and the
//!      others' dropped.
//! 4. Each kept stretch is written into the result in the region it lies in (the class of its
//!    middle against the result), the stretches that touch in one region joined into one shell.
//!    Neighbouring stretches kept in one region are one edge, unless a vertex of the result's
//!    faces lies between them. Which ends are one vertex is decided for all of them together
//!    (the `junction` module, PF7354): an end within coincidence of a vertex of the result's
//!    faces, whichever operand it came from, is at that vertex, and the stretches
//!    joined to it go into the result's shell in their region that holds a face at the vertex.
//!    Ends within coincidence of each other in one region are one vertex. Stretches
//!    that join two such shells make them one.
//!
//! The selection is the rule of [`merge`](crate::merge())'s `select`, `combine`, `boolean` and
//! `boolean_all`, which fold through `boolean`. No sample places a stretch.

use std::collections::BTreeMap;

use scx_base::union_find::Sets;
use scx_bodyq::{BodyqError, PointClass, classify_point_under, classify_witness_under};
use scx_brep::op::{Done, carried};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, EntityKind, FaceSide,
    Operand, Origin, Region, RegionId, ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::Curve;
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

use crate::boolean::NoItems;
use crate::cells::{Membership, Rule};
use crate::contact::{once_round, wire_cuts};
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::geom::{Operands, Side};
use crate::intersect::{join, joined, merge_shells};
use crate::junction::{Corners, End, Node, Place, settle};

/// Whether `body` has a shell of wires or lone vertices.
pub(crate) fn has_wires(body: &Brep) -> bool {
    body.shells()
        .any(|s| !s.record().wires.is_empty() || !s.record().lone_vertices.is_empty())
}

/// What a wire edge of an operand is.
#[derive(Debug)]
struct Wire {
    edge: EdgeId,
    curve: Curve,
    interval: Extent1d,
    end_recs: [VertexRecord; 2],
    geom: EdgeGeom,
}

/// The wires and lone vertices of one operand.
#[derive(Debug, Default)]
struct Parts {
    wires: Vec<Wire>,
    lone: Vec<(VertexId, VertexRecord)>,
}

/// The operands of a Boolean or a merge that have wires or lone vertices: each operand as
/// given, without them, and what they held.
#[derive(Debug)]
pub(crate) struct Wires {
    originals: Vec<Brep>,
    stripped: Vec<Brep>,
    parts: Vec<Parts>,
}

fn number(i: usize) -> Operand {
    Operand::from_raw(u32::try_from(i).unwrap_or(u32::MAX))
}

impl Wires {
    /// The wires of `operands`: `None` when none has a wire or a lone vertex.
    ///
    /// # Errors
    ///
    /// A draft failure is [`BooleanError::Defect`].
    pub(crate) fn of(operands: &[&Brep], doc: Document) -> Result<Option<Self>, BooleanError> {
        if !operands.iter().any(|b| has_wires(b)) {
            return Ok(None);
        }
        let mut w = Self {
            originals: Vec::new(),
            stripped: Vec::new(),
            parts: Vec::new(),
        };
        for &body in operands {
            let (s, p) = strip(body, doc)?;
            w.originals.push(body.clone());
            w.stripped.push(s);
            w.parts.push(p);
        }
        Ok(Some(w))
    }

    /// The operands without their wires.
    pub(crate) fn stripped(&self) -> impl Iterator<Item = &Brep> {
        self.stripped.iter()
    }

    /// `done`, the selection `rule` over the stripped operands, with the wires the rule keeps
    /// written into it.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]; a draft or query failure is
    /// [`BooleanError::Defect`].
    pub(crate) fn apply(
        &self,
        rule: &Rule<'_>,
        done: Done<NoItems>,
        cx: &mut scx_brep::op::Cx<'_>,
    ) -> Result<Done<NoItems>, BooleanError> {
        // one grant for the cut and the selection: what the stages took is spent already
        let mut budget = cx.budget();
        budget.charge(done.report.work)?;
        let mut kept: Vec<Kept<'_>> = Vec::new();
        let mut lone: Vec<(usize, VertexId, VertexRecord, RegionId)> = Vec::new();
        let widest = self
            .parts
            .iter()
            .flat_map(|p| &p.wires)
            .flat_map(|w| &w.end_recs)
            .filter_map(|r| r.accuracy.as_ref())
            .fold(0.0, |most: f64, r| most.max(r.acc.length().mm()));
        let corners = Corners::of(&done.body, widest);
        for (i, parts) in self.parts.iter().enumerate() {
            let own = Membership::of(i).unwrap_or(Membership::NONE);
            let Some(orig) = self.originals.get(i) else {
                continue;
            };
            for w in &parts.wires {
                let reach = Operands { a: orig, b: orig }.coincidence(None, None);
                let mut ts: Vec<f64> = Vec::new();
                let mut met: Vec<f64> = Vec::new();
                for (j, other) in self.stripped.iter().enumerate() {
                    if j != i {
                        let on = &mut met;
                        ts.extend(cuts(
                            orig,
                            (number(i), w),
                            other,
                            reach,
                            on,
                            cx,
                            &mut budget,
                        )?);
                    }
                }
                ts.sort_by(f64::total_cmp);
                ts.dedup();
                let corner = |t: f64| corners.any(w.curve.point(t));
                let ts = at_corners(w, ts, reach, corner);
                let ts = breaks(&w.curve, w.interval, ts, reach);
                let first = kept.len();
                let mut run: Option<Kept<'_>> = None;
                for (&t0, &t1) in ts.iter().zip(ts.iter().skip(1)) {
                    let mid = (Of::Stretch, w.curve.point(0.5 * (t0 + t1)));
                    let keep =
                        self.keeps(rule, i, own, mid, cx.settings.proofs, &mut budget, cx.stop)?;
                    let region = if keep {
                        result_region(&done.body, mid, cx.settings.proofs, &mut budget, cx.stop)?
                    } else {
                        None
                    };
                    match (region, run.as_mut()) {
                        (Some(r), Some(cur)) if cur.region == r && !corner(t0) => {
                            cur.at = [cur.at.first().copied().unwrap_or(t0), t1];
                        }
                        (Some(r), _) => {
                            kept.extend(run.take());
                            run = Some(Kept {
                                operand: number(i),
                                wire: w,
                                at: [t0, t1],
                                region: r,
                            });
                        }
                        (None, _) => kept.extend(run.take()),
                    }
                }
                kept.extend(run.take());
                let mine = kept.get(first..).unwrap_or_default();
                if met
                    .iter()
                    .any(|&t| corner(t) && passed_again(w, mine, t, reach))
                {
                    return Err(BooleanError::Unsupported(BooleanUnsupported::WireTurns {
                        operand: number(i),
                        edge: w.edge,
                    }));
                }
            }
            for (v, rec) in &parts.lone {
                if self.keeps(
                    rule,
                    i,
                    own,
                    (Of::Vertex, rec.point),
                    cx.settings.proofs,
                    &mut budget,
                    cx.stop,
                )? && let Some(r) = result_region(
                    &done.body,
                    (Of::Vertex, rec.point),
                    cx.settings.proofs,
                    &mut budget,
                    cx.stop,
                )? {
                    lone.push((i, *v, rec.clone(), r));
                }
            }
        }
        let selecting = budget.used() - done.report.work;
        if kept.is_empty() && lone.is_empty() {
            let report = done.report.plus_work(selecting);
            return Ok(Done::new(done.body, done.changes, report));
        }
        let (body, changes) = write(&kept, lone, &done.body, &corners, cx)?;
        // what the stages said stands, on what each thing it names became
        let mut report = done.report.plus_work(selecting);
        report.warnings = carried(&report.warnings, None, &changes, &body);
        let changes = done.changes.then(changes, &body, |o| o);
        Ok(Done::new(body, changes, report))
    }

    /// Whether the selection keeps what operand `i` holds at `p`: where the other operands
    /// make the cell `m`, adding `i` to `m` changes whether the cell is solid.
    fn keeps(
        &self,
        rule: &Rule<'_>,
        i: usize,
        own: Membership,
        p: (Of, Point3),
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let mut m = Membership::NONE;
        let mut on_edge = false;
        for (j, other) in self.stripped.iter().enumerate() {
            if j == i {
                continue;
            }
            let bit = Membership::of(j).unwrap_or(Membership::NONE);
            match lies(other, p, proofs, budget, stop)? {
                Lies::Material => m = m.union(bit),
                Lies::Void => {}
                Lies::OnFace { front_solid } => {
                    if i != 0 {
                        return Ok(false);
                    }
                    if front_solid {
                        m = m.union(bit);
                    }
                }
                Lies::OnEdge => on_edge = true,
            }
        }
        if on_edge {
            // On an edge or vertex of another operand: operand 0's stay; another's stay where
            // the selection keeps its material alone or in common with operand 0.
            return Ok(i == 0 || {
                let a = Membership::of(0).unwrap_or(Membership::NONE);
                (rule.solid)(own) || (rule.solid)(own.union(a))
            });
        }
        Ok((rule.solid)(m.union(own)) != (rule.solid)(m))
    }
}

/// Whether a face uses an edge at `v`: the vertex stays with the faces when its wires go.
fn on_a_face(body: &Brep, v: VertexId) -> bool {
    body.vertex(v)
        .is_some_and(|x| x.edges().any(|e| !e.is_wire()))
}

/// `body` without its wires and lone vertices, and what they held: a shell of nothing else
/// goes with them, a shell with faces stays.
fn strip(body: &Brep, doc: Document) -> Result<(Brep, Parts), BooleanError> {
    let mut parts = Parts::default();
    let mut gone: Vec<ShellId> = Vec::new();
    let mut emptied: Vec<ShellId> = Vec::new();
    let mut ends: Vec<VertexId> = Vec::new();
    for s in body.shells() {
        let rec = s.record();
        if rec.wires.is_empty() && rec.lone_vertices.is_empty() {
            continue;
        }
        for &e in &rec.wires {
            let Some(ed) = body.edge(e) else {
                return Err(BooleanError::Defect(BooleanDefect::Draft));
            };
            if let EdgeShape::Curve { curve, interval } = ed.shape() {
                let rec = |v: VertexId| {
                    body.vertex(v)
                        .map(|x| x.record().clone())
                        .ok_or(BooleanError::Defect(BooleanDefect::Draft))
                };
                let g = ed.geometry();
                let attached = g.ends.map(|v| on_a_face(body, v));
                parts.wires.push(Wire {
                    end_recs: [rec(g.ends[0])?, rec(g.ends[1])?],
                    edge: e,
                    curve: curve.clone(),
                    interval: *interval,
                    geom: g.clone(),
                });
                ends.extend(
                    g.ends
                        .into_iter()
                        .zip(attached)
                        .filter(|&(_, a)| !a)
                        .map(|(v, _)| v),
                );
            }
        }
        for &v in &rec.lone_vertices {
            if let Some(vx) = body.vertex(v) {
                parts.lone.push((v, vx.record().clone()));
            }
        }
        if s.faces().next().is_some() {
            emptied.push(s.id());
        } else {
            gone.push(s.id());
        }
    }
    let mut draft = body.edit();
    for s in emptied {
        let sh = draft
            .shell_mut(s)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        sh.wires.clear();
        sh.lone_vertices.clear();
    }
    for w in &parts.wires {
        draft.remove_edge(w.edge);
    }
    for (v, _) in &parts.lone {
        draft.remove_vertex(*v);
    }
    for s in gone {
        draft.remove_shell(s);
    }
    // The vertices the wires ended at, left with no edge.
    for v in ends {
        draft.remove_vertex(v);
    }
    let (stripped, _) = draft
        .finish(&doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
    Ok((stripped, parts))
}

/// What a point asked about is: a lone vertex itself, or a witness for an open stretch of a wire.
///
/// A vertex of the other body can hold a lone vertex, never a stretch: only an edge, a face or a
/// region says where the whole stretch lies (row `PF10178`: a wire in the void past a corner of
/// wide accuracy, its middle in the corner's reach, was dropped as already in the result).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Of {
    Vertex,
    Stretch,
}

/// Where `p`, of what `of` says, lies against `body`.
fn class_at(
    body: &Brep,
    (of, p): (Of, Point3),
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PointClass, BodyqError> {
    match of {
        Of::Vertex => classify_point_under(body, p, proofs, budget, stop),
        Of::Stretch => classify_witness_under(body, p, proofs, budget, stop),
    }
}

/// Where a stretch of a wire, or a lone vertex, lies against another operand.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Lies {
    /// In material.
    Material,
    /// In void.
    Void,
    /// On a face of the other, with its front in material or void.
    OnFace { front_solid: bool },
    /// On an edge or vertex of the other.
    OnEdge,
}

fn lies(
    other: &Brep,
    p: (Of, Point3),
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Lies, BooleanError> {
    match class_at(other, p, proofs, budget, stop) {
        Ok(PointClass::In(r)) => Ok(if other.region(r).is_some_and(Region::is_solid) {
            Lies::Material
        } else {
            Lies::Void
        }),
        Ok(PointClass::On(Entity::Face(f))) => Ok(Lies::OnFace {
            front_solid: other
                .face(f)
                .is_some_and(|fc| fc.shell(FaceSide::Front).region().is_solid()),
        }),
        Ok(_) => Ok(Lies::OnEdge),
        Err(BodyqError::Exhausted { limit }) => Err(BooleanError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => Err(BooleanError::Cancelled),
        Err(e) => Err(BooleanError::Defect(BooleanDefect::Query(e))),
    }
}

/// One stretch of a wire kept in the result.
struct Kept<'p> {
    operand: Operand,
    wire: &'p Wire,
    /// The parameters of its ends.
    at: [f64; 2],
    region: RegionId,
}

/// The parameters where the wire `w` of `orig` meets `other` ([`wire_cuts`]).
///
/// A wire may be longer than its closed curve's period: it passes the places of `[lo, hi - period]`
/// again a turn on ([`once_round`] says which are longer). Cut at such a place, or along a part of `other`'s boundary there, its passes
/// would be edges lying on each other, which no valid body holds, so it is refused (PF7263). That
/// is decided from the wire's range and the places where the curve meets `other`, before any cut.
/// Else it is cut on the one turn from its start, which the readers of an edge answer for: every
/// place it is cut at is there. Where such a wire meets `other` goes into `met`, on the curve's
/// own turn: at a corner the result keeps it is cut too ([`passed_again`]).
///
/// # Errors
///
/// - [`BooleanUnsupported::WireTurns`] as above.
/// - As [`wire_cuts`] otherwise.
fn cuts(
    orig: &Brep,
    (operand, w): (Operand, &Wire),
    other: &Brep,
    reach: f64,
    met: &mut Vec<f64>,
    cx: &scx_brep::op::Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<f64>, BooleanError> {
    if let ParamDomain::Periodic { period, base, .. } = w.curve.domain()
        && once_round(&w.curve, w.interval, reach).is_none()
        && cut_again(w, (period, base), other, met, cx, budget)?
    {
        return Err(BooleanError::Unsupported(BooleanUnsupported::WireTurns {
            operand,
            edge: w.edge,
        }));
    }
    let ops = Operands { a: orig, b: other };
    wire_cuts(ops, Side::A, w.edge, budget, cx.stop)
}

/// Whether the wire `w`, longer than its curve's `period`, passes more than once a place where
/// the curve goes from one side of `other` to another, or a stretch of `other`'s boundary the
/// curve lies along for a part of its turn. A curve that lies against `other` in one way all
/// round (apart from it, inside it, touching it, along it) is cut nowhere, however many its turns,
/// but at a corner the result keeps: the places it meets `other` at go into `met`, with the turn's
/// start, for [`passed_again`].
///
/// The curve is read on the one turn from `base`, where its parameters are as exact as they come.
// perf: only for a wire of more than one turn: one more reading of a turn, and a point classed in
// each stretch of it.
fn cut_again(
    w: &Wire,
    (period, base): (f64, f64),
    other: &Brep,
    met: &mut Vec<f64>,
    cx: &scx_brep::op::Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, BooleanError> {
    let mut end = base + period;
    // no shorter than the period as its length is measured, so it is read with no ends
    while end - base < period {
        end = end.next_up();
    }
    let turn = Extent1d::new(base, end).ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
    let body = turn_of(w, turn, *cx.doc)?;
    let ops = Operands { a: &body, b: other };
    let reach = ops.coincidence(None, None);
    let read = wire_cuts(ops, Side::A, w.edge, budget, cx.stop)?;
    met.push(base);
    met.extend(&read);
    let places = breaks(&w.curve, turn, read, reach);
    let mut stretches = Vec::with_capacity(places.len());
    for (&t0, &t1) in places.iter().zip(places.iter().skip(1)) {
        let mid = (Of::Stretch, w.curve.point(0.5 * (t0 + t1)));
        let here = (
            lies(other, mid, cx.settings.proofs, budget, cx.stop)?,
            result_region(other, mid, cx.settings.proofs, budget, cx.stop)?,
        );
        stretches.push((t0, t1, here));
    }
    // the turn is a cycle: the stretch before the first is the last
    let Some(&(_, _, mut before)) = stretches.last() else {
        return Ok(false);
    };
    if stretches.iter().all(|s| s.2 == before) {
        return Ok(false);
    }
    let (lo, hi) = (w.interval.min(), w.interval.max());
    let off = turned_off(w);
    if off >= 0.25 * period {
        // the turns are not told apart
        return Ok(true);
    }
    let again = |a: f64, b: f64| {
        let n = ((lo - off - b) / period).ceil();
        a + n * period <= hi - period + off
    };
    for &(t0, t1, here) in &stretches {
        let along = matches!(here.0, Lies::OnFace { .. } | Lies::OnEdge);
        if (here != before && again(t0, t0)) || (along && again(t0, t1)) {
            return Ok(true);
        }
        before = here;
    }
    Ok(false)
}

/// How far off a place of `w` moved by whole turns is: the period's own rounding (under a fifth of
/// the machine epsilon of it, times the turns) and the roundings of the product and of the sum
/// (half an epsilon each), within `2 eps |t|`.
fn turned_off(w: &Wire) -> f64 {
    2.0 * f64::EPSILON * w.interval.min().abs().max(w.interval.max().abs())
}

/// Whether the stretches `kept` of `w`, in order, pass the place `t` of its closed curve more than
/// once, an end of theirs within `reach` of it counted. At a vertex the result keeps each pass
/// would be cut, and the passes be edges lying on each other, as in [`cut_again`].
fn passed_again(w: &Wire, kept: &[Kept<'_>], t: f64, reach: f64) -> bool {
    let Some(period) = w.curve.domain().period() else {
        return false;
    };
    let off = turned_off(w);
    if off >= 0.25 * period {
        // the turns are not told apart
        return !kept.is_empty();
    }
    let near = |s: f64| w.curve.point(s).distance(w.curve.point(t)) <= reach;
    let mut passes = 0.0;
    // stretches end to end pass the place between them once
    for span in kept.chunk_by(|a, b| a.at[1].total_cmp(&b.at[0]).is_eq()) {
        let (Some(a), Some(b)) = (span.first(), span.last()) else {
            continue;
        };
        let (lo, hi) = (a.at[0], b.at[1]);
        let (from, to) = ((lo - off - t) / period, (hi + off - t) / period);
        let (first, last) = (from.ceil(), to.floor());
        passes += (last - first + 1.0).max(0.0);
        // just outside the span by its parameters, at its end by its points
        if first - from > 0.5 && near(lo) {
            passes += 1.0;
        }
        if to - last > 0.5 && near(hi) {
            passes += 1.0;
        }
    }
    passes > 1.0
}

/// A body of the wire edge `w` over `turn` alone, under the edge's own id, so that a refusal
/// names it.
fn turn_of(w: &Wire, turn: Extent1d, doc: Document) -> Result<Brep, BooleanError> {
    let mut d = Draft::new();
    d.skip(EntityKind::Edge, w.edge.raw())
        .map_err(draft_defect)?;
    let v = d
        .add_vertex(VertexRecord::new(w.curve.point(turn.min())))
        .map_err(draft_defect)?;
    let shape = EdgeShape::Curve {
        curve: w.curve.clone(),
        interval: turn,
    };
    let mut geom = EdgeGeom::new(shape, [v, v]);
    geom.accuracy.clone_from(&w.geom.accuracy);
    let e = d.add_edge(geom).map_err(draft_defect)?;
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.wires.push(e);
    d.add_shell(shell).map_err(draft_defect)?;
    d.finish(&doc)
        .map(|(body, _)| body)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))
}

/// The cuts `ts` of `w` without those within `reach` of a cut at a vertex of the result
/// (`corner`), so that of the two it is the vertex's that [`breaks`] keeps (PF7354).
fn at_corners(w: &Wire, ts: Vec<f64>, reach: f64, corner: impl Fn(f64) -> bool) -> Vec<f64> {
    let held: Vec<(f64, Point3)> = ts
        .iter()
        .filter(|&&t| corner(t))
        .map(|&t| (t, w.curve.point(t)))
        .collect();
    ts.into_iter()
        .filter(|&t| {
            let p = w.curve.point(t);
            held.iter().any(|&(h, _)| h.total_cmp(&t).is_eq())
                || held.iter().all(|&(_, q)| p.distance(q) > reach)
        })
        .collect()
}

/// The cuts `ts` of an edge along `curve` over `interval` that count: inside the interval and farther from each other
/// and from the ends than `reach`, by the curve's points. Two places half a turn of a closed
/// curve apart or more are two, however near their points: the wire has gone round between.
fn breaks(curve: &Curve, interval: Extent1d, ts: Vec<f64>, reach: f64) -> Vec<f64> {
    let (lo, hi) = (interval.min(), interval.max());
    let half = curve.domain().period().map(|p| 0.5 * p);
    let one = |s: f64, t: f64| {
        half.is_none_or(|h| t - s < h) && curve.point(t).distance(curve.point(s)) <= reach
    };
    let mut out = vec![lo];
    for t in ts {
        let last = out.last().copied().unwrap_or(lo);
        if t > lo && t < hi && !one(last, t) {
            out.push(t);
        }
    }
    if let Some(last) = out.last().copied()
        && one(last, hi)
        && out.len() > 1
    {
        out.pop();
    }
    out.push(hi);
    out
}

/// The region of `body` a kept stretch, or a lone vertex, lies in, by its point `p`; `None` where it lies on the
/// result's own boundary, which the result already has.
fn result_region(
    body: &Brep,
    p: (Of, Point3),
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RegionId>, BooleanError> {
    match class_at(body, p, proofs, budget, stop) {
        Ok(PointClass::In(r)) => Ok(Some(r)),
        Ok(PointClass::On(Entity::Face(f))) => Ok(body
            .face(f)
            .map(|fc| fc.shell(FaceSide::Front).region().id())),
        Ok(_) => Ok(None),
        Err(BodyqError::Exhausted { limit }) => Err(BooleanError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => Err(BooleanError::Cancelled),
        Err(e) => Err(BooleanError::Defect(BooleanDefect::Query(e))),
    }
}

/// What a node of the junctions is of its operand: ends that are one vertex there, or one cut, are
/// one here (with the region they are in).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Source {
    Vertex(VertexId),
    /// The cut of an edge at the parameter of these bits.
    Cut(EdgeId, u64),
}

/// The nodes the ends of `kept` are, then those of `lone`, and each stretch's two.
fn nodes(
    kept: &[Kept<'_>],
    lone: Vec<(usize, VertexId, VertexRecord, RegionId)>,
    zone: f64,
) -> (Vec<Node>, Vec<[usize; 2]>) {
    let mut nodes: Vec<Node> = Vec::new();
    let mut known: BTreeMap<(RegionId, u32, Source), usize> = BTreeMap::new();
    let mut of: Vec<[usize; 2]> = Vec::with_capacity(kept.len());
    for (stretch, k) in kept.iter().enumerate() {
        let w = k.wire;
        let reach = zone.max(
            w.geom
                .accuracy
                .as_ref()
                .map_or(0.0, |r| r.acc.length().mm()),
        );
        of.push(k.at.map(|t| {
            let point = w.curve.point(t);
            let ([v0, v1], [r0, r1]) = (w.geom.ends, &w.end_recs);
            let (source, rec) = if t == w.interval.min() {
                (Source::Vertex(v0), r0.clone())
            } else if t == w.interval.max() {
                (Source::Vertex(v1), r1.clone())
            } else {
                (Source::Cut(w.edge, t.to_bits()), VertexRecord::new(point))
            };
            let at = *known
                .entry((k.region, k.operand.raw(), source))
                .or_insert_with(|| {
                    nodes.push(Node {
                        region: k.region,
                        rec,
                        from: Origin::Operand(k.operand, Entity::Edge(w.edge)),
                        ends: Vec::new(),
                    });
                    nodes.len() - 1
                });
            if let Some(n) = nodes.get_mut(at) {
                n.ends.push(End {
                    stretch,
                    point,
                    reach,
                });
            }
            at
        }));
    }
    nodes.extend(lone.into_iter().map(|(i, v, rec, region)| Node {
        region,
        rec,
        from: Origin::Operand(number(i), Entity::Vertex(v)),
        ends: Vec::new(),
    }));
    (nodes, of)
}

/// Writes the kept stretches and lone vertices into the result.
fn write(
    kept: &[Kept<'_>],
    lone: Vec<(usize, VertexId, VertexRecord, RegionId)>,
    result: &Brep,
    corners: &Corners<'_>,
    cx: &scx_brep::op::Cx<'_>,
) -> Result<(Brep, Changes), BooleanError> {
    let mut draft: Draft = result.edit();
    let (nodes, of) = nodes(kept, lone, result.resolution().zone().mm());
    let settled = settle(&nodes, corners);
    for (v, rec) in settled.wider {
        draft
            .vertex_mut(v)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?
            .accuracy = rec;
    }
    // The vertex made for each node that stands for its junction.
    let mut made: BTreeMap<usize, VertexId> = BTreeMap::new();
    let mut make = |draft: &mut Draft, rep: usize| -> Result<(VertexId, bool), BooleanError> {
        if let Some(&v) = made.get(&rep) {
            return Ok((v, false));
        }
        let n = nodes
            .get(rep)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        let v = draft.add_vertex(n.rec.clone()).map_err(draft_defect)?;
        draft.derive(v, n.from).map_err(draft_defect)?;
        made.insert(rep, v);
        Ok((v, true))
    };
    let place = |n: usize| {
        settled
            .places
            .get(n)
            .copied()
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))
    };
    let mut shells: BTreeMap<(RegionId, usize), ShellRecord> = BTreeMap::new();
    // The kept stretches in sets, joined by the first stretch that reached a vertex.
    let mut sets: Sets<usize> = Sets::default();
    let mut owner: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut written: Vec<(usize, RegionId, EdgeId)> = Vec::new();
    // The result's face shell each stretch attached at a kept vertex joins (PF1294).
    let mut joins: Vec<(usize, ShellId)> = Vec::new();
    for (i, (k, of)) in kept.iter().zip(&of).enumerate() {
        let mut end = |n: usize| match place(n)? {
            Place::Corner(v, shell) => {
                joins.push((i, shell));
                Ok(v)
            }
            Place::With(rep) => make(&mut draft, rep).map(|(v, _)| v),
        };
        let ends = [end(of[0])?, end(of[1])?];
        let [t0, t1] = k.at;
        let interval = Extent1d::new(t0, t1).ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        let mut geom = EdgeGeom::new(
            EdgeShape::Curve {
                curve: k.wire.curve.clone(),
                interval,
            },
            ends,
        );
        geom.accuracy.clone_from(&k.wire.geom.accuracy);
        let id = draft.add_edge(geom).map_err(draft_defect)?;
        draft
            .derive(id, Origin::Operand(k.operand, Entity::Edge(k.wire.edge)))
            .map_err(draft_defect)?;
        // Stretches that meet at a vertex of the result's faces meet through its face shell.
        for v in ends {
            if result.vertex(v).is_some() {
                continue;
            }
            match owner.get(&v).copied() {
                Some(j) => {
                    sets.join(i, j);
                }
                None => {
                    owner.insert(v, i);
                }
            }
        }
        written.push((i, k.region, id));
    }
    // Each group of stretches joined at a kept vertex goes into that vertex's face shell; a
    // group at vertices of two shells makes them one, as `intersect` does.
    let mut into: BTreeMap<usize, ShellId> = BTreeMap::new();
    let mut merged: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    for (i, shell) in joins {
        let root = sets.root(i);
        match into.get(&root).copied() {
            Some(s) => join(&mut merged, s, shell),
            None => {
                into.insert(root, shell);
            }
        }
    }
    merge_shells(&mut draft, &merged)?;
    for (i, region, edge) in written {
        let root = sets.root(i);
        if let Some(s) = into.get(&root).map(|&s| joined(&merged, s)) {
            draft
                .shell_mut(s)
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?
                .wires
                .push(edge);
            continue;
        }
        shells
            .entry((region, root))
            .or_insert_with(|| ShellRecord::new(region))
            .wires
            .push(edge);
    }
    for (n, node) in nodes.iter().enumerate().filter(|(_, n)| n.ends.is_empty()) {
        let Place::With(rep) = place(n)? else {
            continue;
        };
        // else a wire's end, or another lone vertex, is there
        if let (id, true) = make(&mut draft, rep)? {
            let mut sh = ShellRecord::new(node.region);
            sh.lone_vertices.push(id);
            shells.insert((node.region, usize::MAX - n), sh);
        }
    }
    for (_, sh) in shells {
        draft.add_shell(sh).map_err(draft_defect)?;
    }
    draft
        .finish(cx.doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))
}

/// The shell of `body` in `region` that holds a face at vertex `v`.
pub(crate) fn face_shell(body: &Brep, v: VertexId, region: RegionId) -> Option<ShellId> {
    let vx = body.vertex(v)?;
    vx.edges().flat_map(scx_brep::Edge::fins).find_map(|fin| {
        let f = body.face(fin.face)?;
        [FaceSide::Front, FaceSide::Back]
            .into_iter()
            .map(|side| f.shell(side))
            .find(|s| s.record().region == region)
            .map(scx_brep::Shell::id)
    })
}

fn draft_defect<E>(_: E) -> BooleanError {
    BooleanError::Defect(BooleanDefect::Draft)
}
