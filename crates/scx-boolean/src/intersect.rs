// Written for solidcorex. Apache-2.0.
//! [`intersect`]: where two bodies meet, as a wire body (BO18; 75 §7).
//!
//! Stages 1 to 4 of [`boolean`](crate::boolean) and nothing after: no imprint, no
//! classification, no selection. The answer is a body of no faces:
//!
//! - every kept section of stage 4 is a wire edge on its curve, between the vertices of its
//!   merged points (a closed curve no merged point lies on gets one vertex of its own);
//! - every operand edge lying on a face of the other is a wire edge on the edge's curve over
//!   the piece, written once even where the other operand's edge runs along it (a piece
//!   both operands' edges lie on is one edge);
//! - every isolated point where the surfaces touch, and every merged point no edge ends
//!   at, is a lone vertex.
//!
//! A coincident pair is a region, not a curve or a point: only its boundary, the operand
//! edges lying on the other face, is part of the answer.
//!
//! Each connected piece of the answer is one shell of the outside region (a shell is
//! connected, so two circles apart are two shells); a lone vertex is a shell of its own.
//! Bodies that do not meet give a body with no shells. Entities are written in stage-4
//! order (sections, then lying pieces, then touches, then merged points), so the same
//! operands give the same body.

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, Origin, RegionId, ShellRecord, VertexId,
    VertexRecord,
};
use scx_num::vector3d::Point3;

use crate::boolean::{Interference, NoItems, interfere};
use crate::contact::On;
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{FaceFace, face_face};
use crate::geom::{Operands, Side};
use crate::imprint::{measured, unbounded};
use crate::points::Point;
use crate::section::SectionUnsupported;
use crate::wires::face_shell;
use scx_curve::Inversion;
use scx_ssi::analytic::Contact;

/// The curves and points where `a` and `b` meet, as a wire body of `cx.doc`: stages 1 to 4
/// of [`boolean`](crate::boolean), the sections and operand edges lying on the other body
/// as edges, isolated touches as lone vertices. The body has no faces; entities derive
/// from the operands' entities they lie on (`Origin::Operand`, operand 0 for `a`).
///
/// # Errors
///
/// As [`boolean`](crate::boolean) up to its face-face stage: [`BooleanRefusal::OtherDocument`],
/// [`BooleanRefusal::VerticesWithinCoincidence`], the `Unsupported` causes of stages 2 to 4,
/// [`BooleanError::Exhausted`], [`BooleanError::Cancelled`] and [`BooleanError::Defect`].
pub fn intersect(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Result<Done<NoItems>, BooleanError> {
    let res = cx.doc.resolution();
    for (side, body) in Side::BOTH.into_iter().zip([a, b]) {
        if body.resolution() != res {
            return Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
                operand: side.operand(),
            }));
        }
    }
    let mut budget = cx.budget();
    let ops = Operands { a, b };
    let mut found = interfere(ops, &mut budget, cx.stop)?;
    let ff = face_face(ops, &mut found, &mut budget, cx.stop)?;
    let (body, changes) = wire(ops, &found, &ff, *cx.doc)?;
    Ok(Done::new(body, changes, Report::empty(budget.used())))
}

/// The wire body of stage 4's answer `ff` over `found`, of `doc` ([`intersect`]'s body).
pub(crate) fn wire(
    ops: Operands<'_>,
    found: &Interference,
    ff: &FaceFace,
    doc: scx_brep::Document,
) -> Result<(Brep, scx_brep::Changes), BooleanError> {
    let mut w = Wire {
        ops,
        zone: doc.resolution().zone().mm(),
        draft: Draft::new(),
        sheet: None,
        points: &found.points,
        at: BTreeMap::new(),
        verts: Vec::new(),
        edges: Vec::new(),
        lone: Vec::new(),
    };
    w.write(ff)?;
    w.finish(doc)
}

/// A solid's section `sheet` with what stage 4 found beside it written in (PF1304; the
/// pin's `create_planar_section_curves` keeps touch points and tangent curves beside the
/// crossings): each tangent section, lying edge, touch point and merged point the sheet
/// holds on none of its vertices or edges, as [`wire`] writes them. A piece ending at a
/// vertex of the sheet ends there and joins the sheet's shell; the others are shells of
/// their own.
///
/// # Errors
///
/// [`SectionUnsupported::TouchBesideSheet`] where a piece beside the sheet meets it inside
/// one of its edges (the edge would need cutting there) or joins two of its shells; a draft
/// failure is [`BooleanError::Defect`].
pub(crate) fn wire_beside(
    ops: Operands<'_>,
    found: &Interference,
    ff: &FaceFace,
    sheet: Done<NoItems>,
    doc: scx_brep::Document,
) -> Result<Done<NoItems>, BooleanError> {
    let mut w = Wire {
        ops,
        zone: doc.resolution().zone().mm(),
        draft: sheet.body.edit(),
        sheet: Some(&sheet.body),
        points: &found.points,
        at: BTreeMap::new(),
        verts: Vec::new(),
        edges: Vec::new(),
        lone: Vec::new(),
    };
    w.write(ff)?;
    let (body, changes) = w.finish(doc)?;
    let changes = sheet.changes.then(changes, &body, |o| o);
    Ok(Done::new(body, changes, sheet.report))
}

const fn touch_beside() -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Section(
        SectionUnsupported::TouchBesideSheet,
    ))
}

/// Whether `p` lies within `zone` of a vertex or an edge of `sheet`.
pub(crate) fn holds(sheet: &Brep, p: Point3, zone: f64) -> bool {
    near_vertex(sheet, p, zone).is_some()
        || sheet.edges().any(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => curve
                .invert(p, Some(interval))
                .is_ok_and(|i| matches!(i, Inversion::Inside(f) if f.distance <= zone)),
            EdgeShape::Collapsed => false,
        })
}

/// The vertex of `sheet` within `zone` of `p`, the nearest.
fn near_vertex(sheet: &Brep, p: Point3, zone: f64) -> Option<VertexId> {
    sheet
        .vertices()
        .map(|v| (v.point().distance(p), v.id()))
        .filter(|&(d, _)| d <= zone)
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, v)| v)
}

fn draft_defect<E>(_: E) -> BooleanError {
    BooleanError::Defect(BooleanDefect::Draft)
}

struct Wire<'a> {
    ops: Operands<'a>,
    /// The resolution's zone, in mm.
    zone: f64,
    draft: Draft,
    /// With a solid's section: the sheet the wire is written beside ([`wire_beside`]); what
    /// it holds is not written again, and its vertices are reused.
    sheet: Option<&'a Brep>,
    points: &'a [Point],
    /// The draft vertex of each merged point used so far.
    at: BTreeMap<usize, VertexId>,
    /// Every vertex written, by position, in order.
    verts: Vec<(VertexId, Point3)>,
    /// Every edge written, with the vertices it joins and a point inside it (for dedupe).
    edges: Vec<(EdgeId, [VertexId; 2], Point3)>,
    /// Vertices that are no edge's end.
    lone: Vec<VertexId>,
}

impl Wire<'_> {
    /// Whether `p` is to be written: always for a wire, beside the sheet otherwise.
    fn beside(&self, p: Point3) -> bool {
        self.sheet.is_none_or(|s| !holds(s, p, self.zone))
    }

    fn write(&mut self, ff: &FaceFace) -> Result<(), BooleanError> {
        let one = Side::B.operand();
        for s in &ff.sections {
            if self.sheet.is_some()
                && (s.contact != Contact::Tangent || !self.beside(s.curve.point(s.t.mid())))
            {
                continue;
            }
            let [fa, fb] = s.faces;
            let ends = if let Some([i, j]) = s.ends {
                [self.point(i)?, self.point(j)?]
            } else {
                let v = self.fresh(s.curve.point(s.t.min()), 0.0)?;
                self.derive(v, Origin::Operand(Side::A.operand(), Entity::Face(fa)))?;
                self.derive(v, Origin::Operand(one, Entity::Face(fb)))?;
                [v, v]
            };
            let mid = s.curve.point(s.t.mid());
            let e = self.edge(
                EdgeShape::Curve {
                    curve: s.curve.clone(),
                    interval: s.t,
                },
                ends,
                mid,
            )?;
            if let Some(e) = e {
                self.derive(e, Origin::Operand(Side::A.operand(), Entity::Face(fa)))?;
                self.derive(e, Origin::Operand(one, Entity::Face(fb)))?;
            }
        }
        for l in &ff.lying {
            let edge = self
                .ops
                .of(l.side)
                .edge(l.edge)
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
            let EdgeShape::Curve { curve, .. } = edge.shape() else {
                continue;
            };
            if !self.beside(curve.point(l.t.mid())) {
                continue;
            }
            let ends = [self.point(l.ends[0])?, self.point(l.ends[1])?];
            let mid = curve.point(l.t.mid());
            let shape = EdgeShape::Curve {
                curve: curve.clone(),
                interval: l.t,
            };
            if let Some(e) = self.edge(shape, ends, mid)? {
                self.derive(e, Origin::Operand(l.side.operand(), Entity::Edge(l.edge)))?;
                self.derive(
                    e,
                    Origin::Operand(l.side.other().operand(), Entity::Face(l.face)),
                )?;
            }
        }
        for t in &ff.touches {
            if !self.beside(t.at) {
                continue;
            }
            let v = match t.point {
                Some(i) => self.point(i)?,
                None => {
                    if let Some(&(v, _)) = self
                        .verts
                        .iter()
                        .find(|(_, p)| p.distance(t.at) <= self.zone)
                    {
                        v
                    } else {
                        let v = self.fresh(t.at, 0.0)?;
                        self.derive(
                            v,
                            Origin::Operand(Side::A.operand(), Entity::Face(t.faces[0])),
                        )?;
                        self.derive(
                            v,
                            Origin::Operand(Side::B.operand(), Entity::Face(t.faces[1])),
                        )?;
                        v
                    }
                }
            };
            self.lone.push(v);
        }
        // Merged points nothing above used: a place the operands meet and no curve ends at.
        for i in 0..self.points.len() {
            let held = self.points.get(i).is_some_and(|p| !self.beside(p.at));
            if !self.at.contains_key(&i) && !held {
                let v = self.point(i)?;
                self.lone.push(v);
            }
        }
        Ok(())
    }

    fn derive(&mut self, new: impl Into<Tracked>, origin: Origin) -> Result<(), BooleanError> {
        match new.into() {
            Tracked::Vertex(v) => self.draft.derive(v, origin),
            Tracked::Edge(e) => self.draft.derive(e, origin),
        }
        .map_err(draft_defect)
    }

    /// A new vertex at `at`, recording `gap` as its accuracy when above the zone.
    fn fresh(&mut self, at: Point3, gap: f64) -> Result<VertexId, BooleanError> {
        let mut rec = VertexRecord::new(at);
        // A NaN gap is recorded (refused), never left exact (PF1570).
        if gap.is_nan() || gap > self.zone {
            rec.accuracy = Some(measured(gap).ok_or_else(unbounded)?);
        }
        let v = self.draft.add_vertex(rec).map_err(draft_defect)?;
        self.verts.push((v, at));
        Ok(v)
    }

    /// The draft vertex of merged point `i`, made on first use.
    fn point(&mut self, i: usize) -> Result<VertexId, BooleanError> {
        if let Some(&v) = self.at.get(&i) {
            return Ok(v);
        }
        let p = self
            .points
            .get(i)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        if let Some(sheet) = self.sheet {
            if let Some(v) = near_vertex(sheet, p.at, self.zone) {
                // The sheet's own vertex: kept as it is, its lineage the sheet's.
                self.verts.push((v, p.at));
                self.at.insert(i, v);
                return Ok(v);
            }
            if holds(sheet, p.at, self.zone) {
                return Err(touch_beside());
            }
        }
        let v = self.fresh(p.at, p.gap)?;
        for (side, on) in Side::BOTH.into_iter().zip(&p.on) {
            for o in on {
                let entity = match *o {
                    On::Vertex(v) => Entity::Vertex(v),
                    On::Edge { edge, .. } => Entity::Edge(edge),
                    On::Face { face, .. } => Entity::Face(face),
                };
                self.derive(v, Origin::Operand(side.operand(), entity))?;
            }
        }
        self.at.insert(i, v);
        Ok(v)
    }

    /// An edge of `shape` between `ends`, unless an edge between the same vertices through
    /// the same midpoint (within the zone) is already written: the one piece two operand
    /// edges both lie along.
    fn edge(
        &mut self,
        shape: EdgeShape,
        ends: [VertexId; 2],
        mid: Point3,
    ) -> Result<Option<EdgeId>, BooleanError> {
        let same = |p: [VertexId; 2]| p == ends || p == [ends[1], ends[0]];
        if self
            .edges
            .iter()
            .any(|&(_, p, m)| same(p) && m.distance(mid) <= self.zone)
        {
            return Ok(None);
        }
        let e = self
            .draft
            .add_edge(EdgeGeom::new(shape, ends))
            .map_err(draft_defect)?;
        self.edges.push((e, ends, mid));
        Ok(Some(e))
    }

    /// One shell of the outside region per connected piece: edges joined at vertices, and
    /// each lone vertex that no edge ends at alone.
    fn finish(
        mut self,
        doc: scx_brep::Document,
    ) -> Result<(Brep, scx_brep::Changes), BooleanError> {
        let n = self.verts.len();
        let index: BTreeMap<VertexId, usize> = self
            .verts
            .iter()
            .enumerate()
            .map(|(k, &(v, _))| (v, k))
            .collect();
        let mut parent: Vec<usize> = (0..n).collect();
        for &(_, [v0, v1], _) in &self.edges {
            let (Some(&i), Some(&j)) = (index.get(&v0), index.get(&v1)) else {
                return Err(BooleanError::Defect(BooleanDefect::Draft));
            };
            let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
            let (lo, hi) = (ri.min(rj), ri.max(rj));
            if let Some(slot) = parent.get_mut(hi) {
                *slot = lo;
            }
        }
        let mut shells: BTreeMap<usize, ShellRecord> = BTreeMap::new();
        // Beside a sheet: a piece holding a sheet vertex joins the sheet's shell there.
        let mut into: BTreeMap<usize, scx_brep::ShellId> = BTreeMap::new();
        if let Some(sheet) = self.sheet {
            for (k, &(v, _)) in self.verts.iter().enumerate() {
                if sheet.vertex(v).is_none() {
                    continue;
                }
                let s = face_shell(sheet, v, RegionId::OUTSIDE)
                    .ok_or(BooleanError::Defect(BooleanDefect::Build))?;
                let root = find(&mut parent, k);
                if into.insert(root, s).is_some_and(|t| t != s) {
                    return Err(touch_beside());
                }
            }
        }
        for &(e, [v0, _], _) in &self.edges {
            let root = index.get(&v0).map_or(0, |&i| find(&mut parent, i));
            if let Some(&s) = into.get(&root) {
                self.draft
                    .shell_mut(s)
                    .ok_or(BooleanError::Defect(BooleanDefect::Draft))?
                    .wires
                    .push(e);
                continue;
            }
            shells
                .entry(root)
                .or_insert_with(|| ShellRecord::new(RegionId::OUTSIDE))
                .wires
                .push(e);
        }
        let on_edge: std::collections::BTreeSet<VertexId> =
            self.edges.iter().flat_map(|&(_, p, _)| p).collect();
        for &(v, _) in &self.verts {
            if !on_edge.contains(&v) && self.lone.contains(&v) {
                let root = index.get(&v).map_or(0, |&i| find(&mut parent, i));
                shells
                    .entry(root)
                    .or_insert_with(|| ShellRecord::new(RegionId::OUTSIDE))
                    .lone_vertices
                    .push(v);
            }
        }
        for (_, s) in shells {
            self.draft.add_shell(s).map_err(draft_defect)?;
        }
        self.draft
            .finish(&doc)
            .map_err(|_| BooleanError::Defect(BooleanDefect::Build))
    }
}

/// The root of `i` in a union-find over indices; the root of a set is its lowest index.
fn find(parent: &mut [usize], mut i: usize) -> usize {
    while let Some(&p) = parent.get(i) {
        if p == i {
            break;
        }
        i = p;
    }
    i
}

/// A new entity of the wire body.
enum Tracked {
    Vertex(VertexId),
    Edge(EdgeId),
}

impl From<VertexId> for Tracked {
    fn from(v: VertexId) -> Self {
        Self::Vertex(v)
    }
}

impl From<EdgeId> for Tracked {
    fn from(e: EdgeId) -> Self {
        Self::Edge(e)
    }
}
