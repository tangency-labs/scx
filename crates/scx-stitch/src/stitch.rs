// Written for solidcorex. Apache-2.0.
//! [`stitch`]: the sheets gathered into `sheets[0].edit()`, their vertices identified.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Raise, Report, Warning, WarningKind};
use scx_brep::{
    Brep, Draft, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, RegionId, ShellId, UseGeom,
    VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;

use crate::edges::Edges;
use crate::error::{StitchDefect, StitchError, StitchUnsupported, draft_defect, too_large};
use crate::own::Own;
use crate::points::{Group, Item, identify_pairs, pairs, same_sheet};
use crate::report::{Identified, NoItems, StitchReport, Stitched, Want};
use crate::sliver::{slivers, without};

/// Work charged per entity copied or end measured.
const UNIT: u64 = 1;

/// The sheets stitched into one body (74 §4.3).
///
/// Sheet `i` is operand `i` of the result's lineage. Sheet 0 is edited in place, so its
/// entities keep their ids; every other sheet's entities are copied in, each derived from
/// its operand's entity. Any finished bodies are taken, solids among them.
///
/// **Vertices** are identified by 04's merged-points row (see [`crate`]): vertices of
/// different sheets within coincidence are one vertex of the result, recorded as a
/// [`Coincident`](WarningKind::Coincident) warning on it and in
/// [`StitchReport::identified`]; the merged point is one of their own points, chosen by
/// geometry alone. Its accuracy is raised, as `Measured`, to the farthest edge or pcurve
/// end the merge moves (and the spread), where that is beyond its reach; each raise is a
/// [`Raise`] with an [`AccuracyRaised`](WarningKind::AccuracyRaised) warning.
///
/// **Edges** are then cut and joined (74 §32). A vertex within coincidence of another
/// sheet's edge, strictly inside it, cuts that edge there; the vertex's accuracy is raised
/// to the farthest the cut moves the edge and its pcurves, as above. Two edges of different
/// sheets with the same ends whose certified symmetric Hausdorff distance is within
/// coincidence are then one edge, recorded as a [`Coincident`](WarningKind::Coincident)
/// warning and in [`StitchReport::joined`] with the certified bound. An
/// edge with two or more such partners, or one the budget share leaves undecided, is not
/// joined and is named in [`StitchReport::left`]: nothing is guessed. Sheets that are
/// joined become one shell.
///
/// **Orientation**, for [`Want::Solid`]: every curve edge must then have two fins. Each
/// connected set of faces is labelled by parity across its edges (opposite uses keep the
/// material on one side), its material put on the side MA4's certified volume sign says is
/// inside, and a closed set inside another (by point classification) made a cavity of it:
/// a void region whose outer side is a shell of the container's solid. No surface is
/// flipped: a face's sides record says which side the material is on. With
/// [`Want::Sheets`] the result keeps the sheets' sides.
///
/// # Errors
///
/// - [`StitchRefusal::OtherDocument`](crate::StitchRefusal::OtherDocument) for a sheet
///   finished under another resolution than `cx.doc`'s.
/// - [`StitchRefusal::VerticesWithinCoincidence`](crate::StitchRefusal::VerticesWithinCoincidence)
///   for two vertices of one sheet within coincidence of each other that its own pass
///   cannot make one (a short edge joining them that is not squeezed away).
/// - [`StitchRefusal::RegionsMeet`](crate::StitchRefusal::RegionsMeet) for a join of faces
///   in different regions; [`StitchRefusal::NotSolid`](crate::StitchRefusal::NotSolid)
///   for [`Want::Solid`] when an edge is left open, a wire or lone vertex remains, or a
///   closed set of faces is one-sided.
/// - [`StitchUnsupported::Chain`] for a chain anchoring does not settle;
///   [`StitchUnsupported::Edges`] for a cut or join this method cannot make yet (its
///   [`EdgePending`](crate::EdgePending) says which); for [`Want::Solid`],
///   [`StitchUnsupported::SolidOperand`] for a sheet that is already a solid,
///   [`StitchUnsupported::Undecided`] for an open edge the edge stage left undecided,
///   [`StitchUnsupported::Sign`] and [`StitchUnsupported::Nesting`] where the volume sign or
///   the point classification cannot answer yet; [`StitchUnsupported::TooLarge`] past the
///   ids.
/// - [`StitchError::Exhausted`] when `cx`'s budget runs out, [`StitchError::Cancelled`]
///   when `cx.stop` is set, and [`StitchError::Defect`] for the method's own failure.
pub fn stitch(sheets: &[&Brep], want: Want, cx: &mut Cx<'_>) -> Result<Stitched, StitchError> {
    stitched(sheets, want, None, cx).map(|(s, _)| s)
}

/// Each draft curve edge's sheet edge, as [`Build::edge_name`] holds it.
pub(crate) type EdgeNames = BTreeMap<EdgeId, (Operand, EdgeId)>;

/// [`stitch`], and within `gap` (mm, finite and above zero) when given: every open edge of
/// a sheet (one fin) and every vertex on one reach at least `gap`, so ends and pairs that
/// far apart are proved one; a join's pcurves on the faces of the piece it drops are then
/// the kept curve's projections, each bound certified, as at coincidence
/// ([`Draft::write_pcurves_projecting`](scx_brep::Draft::write_pcurves_projecting)). With
/// the names of the stitched edges.
pub(crate) fn stitched(
    sheets: &[&Brep],
    want: Want,
    gap: Option<f64>,
    cx: &mut Cx<'_>,
) -> Result<(Stitched, EdgeNames), StitchError> {
    let res = cx.doc.resolution();
    let n = same_document(sheets, cx)?;
    // Whether every sheet is a sheet: only then can the result be oriented.
    let mut sheets_only = true;
    if want != Want::Sheets {
        for (i, s) in (0..n).zip(sheets) {
            let solid = s.regions().any(|r| !r.is_outside())
                || s.faces().any(|f| {
                    let [front, back] = f.record().sides;
                    front != back
                });
            if solid && want == Want::Solid {
                return Err(StitchError::Unsupported(StitchUnsupported::SolidOperand {
                    operand: Operand::from_raw(i),
                }));
            }
            sheets_only &= !solid;
        }
    }
    let mut budget = cx.budget();
    let zone = res.zone().mm();
    // Lamina slivers out of each sheet first (the pin's `remove_laminar_slivers`): sheet 0's
    // removal is composed into the result's changes, the others' faces are never copied.
    let mut removed = Vec::new();
    let mut cleaned: Vec<Option<Brep>> = Vec::with_capacity(sheets.len());
    let mut first_changes = None;
    for (i, s) in (0..n).zip(sheets) {
        let operand = Operand::from_raw(i);
        let found = slivers(s, operand, zone, &mut budget, cx.stop)?;
        if found.is_empty() {
            cleaned.push(None);
            continue;
        }
        let (body, changes) = without(s, &found, *cx.doc)?;
        if i == 0 {
            first_changes = Some(changes);
        }
        removed.extend(found.into_iter().map(|f| (operand, f)));
        cleaned.push(Some(body));
    }
    let refs: Vec<&Brep> = cleaned
        .iter()
        .zip(sheets)
        .map(|(c, s)| c.as_ref().unwrap_or(s))
        .collect();
    let sheets: &[&Brep] = &refs;
    if sheets.is_empty() {
        let (body, changes) = Draft::new()
            .finish(cx.doc)
            .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))?;
        return Ok((
            Stitched {
                done: Done::new(body, changes, Report::empty(budget.used())),
                report: StitchReport {
                    identified: Vec::new(),
                    split: Vec::new(),
                    joined: Vec::new(),
                    left: Vec::new(),
                    removed,
                },
            },
            BTreeMap::new(),
        ));
    }
    let gather = |sheets: &[&Brep]| {
        let mut items = Vec::new();
        let mut start = Vec::with_capacity(sheets.len() + 1);
        for (i, s) in (0..n).zip(sheets) {
            start.push(items.len());
            items.extend(sheet_items(s, Operand::from_raw(i), gap, zone));
        }
        start.push(items.len());
        (items, start)
    };
    let (mut items, mut start) = gather(sheets);
    let mut found = pairs(&items, &mut budget, cx.stop)?;
    // Each sheet with a pair of its own is sewn by its own pass first (the 12-06 PF1467
    // ruling): sheet 0's pass is composed into the result's changes like its slivers. The
    // pairs are found once; only a sheet's own pass makes them be found again.
    let own_sheets: BTreeSet<Operand> = found
        .iter()
        .filter(|&&(i, j)| same_sheet(&items, i, j))
        .filter_map(|&(i, _)| items.get(i).map(|it| it.operand))
        .collect();
    let mut sewn_own: Vec<Option<Own>> = Vec::with_capacity(sheets.len());
    for (i, s) in (0..n).zip(sheets) {
        let operand = Operand::from_raw(i);
        if !own_sheets.contains(&operand) {
            sewn_own.push(None);
            continue;
        }
        let own = crate::own::own(s, operand, gap, zone, *cx.doc, &mut budget, cx.stop)?;
        if i == 0
            && let Some(o) = &own
        {
            let c = o.changes.clone();
            first_changes = Some(match first_changes.take() {
                Some(f) => f.then(c, &o.body, |x| x),
                None => c,
            });
        }
        sewn_own.push(own);
    }
    let refs: Vec<&Brep> = sewn_own
        .iter()
        .zip(sheets)
        .map(|(o, s)| o.as_ref().map_or(*s, |o| &o.body))
        .collect();
    let sheets: &[&Brep] = &refs;
    let first = sheets
        .first()
        .copied()
        .ok_or(StitchError::Defect(StitchDefect::Draft))?;
    if !own_sheets.is_empty() {
        (items, start) = gather(sheets);
        found = pairs(&items, &mut budget, cx.stop)?;
    }
    let groups = identify_pairs(&items, &found, cx.stop)?;
    let ix = Index {
        items: &items,
        start: &start,
        group_of: group_of(items.len(), &groups),
    };
    let mut b = Build {
        sheets,
        ix: &ix,
        groups: &groups,
        draft: first.edit(),
        at: vec![None; items.len()],
        group_at: vec![None; groups.len()],
        edge_at: vec![BTreeMap::new(); sheets.len()],
        edge_name: BTreeMap::new(),
        face_name: BTreeMap::new(),
        gap,
        own: false,
    };
    b.vertices()?;
    let (mut warnings, mut raised, identified) = b.accuracy(zone, &mut budget, cx.stop)?;
    b.copy(&mut budget, cx.stop)?;
    let edges = b.edges(
        zone,
        *cx.doc,
        &mut budget,
        cx.stop,
        &mut warnings,
        &mut raised,
    )?;
    let mut identified = identified;
    let mut joined = edges.joined;
    let mut left = edges.left;
    for (i, o) in sewn_own.iter().enumerate() {
        if let Some(o) = o {
            let i = u32::try_from(i)
                .map_err(|_| StitchError::Unsupported(StitchUnsupported::TooLarge))?;
            o.carry(
                i,
                &b,
                &mut identified,
                &mut joined,
                &mut left,
                &mut warnings,
                &mut raised,
            )?;
        }
    }
    identified.sort_by_key(|x| x.vertex);
    joined.sort_by_key(|x| x.edge);
    let edges = Edges {
        split: edges.split,
        joined,
        left,
    };
    let orient = match want {
        Want::Solid => true,
        Want::Closed => sheets_only && edges.left.is_empty() && b.closed(),
        _ => false,
    };
    let (body, changes) = if orient {
        b.solid(&edges.left, *cx.doc, &mut budget, cx.stop)?
    } else {
        std::mem::replace(&mut b.draft, Draft::new())
            .finish(cx.doc)
            .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))?
    };
    let changes = match first_changes {
        Some(c) => c.then(changes, &body, |o| o),
        None => changes,
    };
    Ok((
        Stitched {
            done: Done::new(
                body,
                changes,
                Report::new(warnings, Vec::new(), raised, budget.used()),
            ),
            report: StitchReport {
                identified,
                split: edges.split,
                joined: edges.joined,
                left: edges.left,
                removed,
            },
        },
        std::mem::take(&mut b.edge_name),
    ))
}

/// The vertices of sheet `s` (operand `operand`) as identification reads them, in id order:
/// each reach its accuracy, at least `zone`; within `gap`, an open edge's vertex at least
/// `gap`.
pub(crate) fn sheet_items(s: &Brep, operand: Operand, gap: Option<f64>, zone: f64) -> Vec<Item> {
    let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
    // The vertices of the sheet's open edges, which a gap widens.
    let open: BTreeSet<VertexId> = match gap {
        Some(_) => s
            .edges()
            .filter(|e| e.fins().len() == 1)
            .flat_map(scx_brep::Edge::ends)
            .collect(),
        None => BTreeSet::new(),
    };
    s.vertices()
        .map(|v| Item {
            operand,
            vertex: v.id(),
            point: v.point(),
            reach: match gap {
                Some(g) if open.contains(&v.id()) => reach(v.accuracy()).max(g),
                _ => reach(v.accuracy()),
            },
        })
        .collect()
}

/// The number of sheets, when each was finished under `cx`'s document's resolution.
pub(crate) fn same_document(sheets: &[&Brep], cx: &Cx<'_>) -> Result<u32, StitchError> {
    let res = cx.doc.resolution();
    let n = u32::try_from(sheets.len())
        .map_err(|_| StitchError::Unsupported(StitchUnsupported::TooLarge))?;
    for (i, s) in (0..n).zip(sheets) {
        if s.resolution() != res {
            return Err(StitchError::Refused(crate::StitchRefusal::OtherDocument {
                operand: Operand::from_raw(i),
            }));
        }
    }
    Ok(n)
}

/// The bodies gathered into one, nothing identified (ST5's [`gather`](crate::gather)):
/// body 0 edited in place, every other body copied in beside it with its own vertices.
pub(crate) fn gathered(bodies: &[&Brep], cx: &mut Cx<'_>) -> Result<Done<NoItems>, StitchError> {
    let n = same_document(bodies, cx)?;
    let mut budget = cx.budget();
    let Some(first) = bodies.first() else {
        let (body, changes) = Draft::new()
            .finish(cx.doc)
            .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))?;
        return Ok(Done::new(body, changes, Report::empty(budget.used())));
    };
    let zone = cx.doc.resolution().zone().mm();
    let mut items = Vec::new();
    let mut start = Vec::with_capacity(bodies.len() + 1);
    for (i, s) in (0..n).zip(bodies) {
        start.push(items.len());
        items.extend(s.vertices().map(|v| Item {
            operand: Operand::from_raw(i),
            vertex: v.id(),
            point: v.point(),
            reach: zone,
        }));
    }
    start.push(items.len());
    let ix = Index {
        items: &items,
        start: &start,
        group_of: vec![None; items.len()],
    };
    let mut b = Build {
        sheets: bodies,
        ix: &ix,
        groups: &[],
        draft: first.edit(),
        at: vec![None; items.len()],
        group_at: Vec::new(),
        edge_at: vec![BTreeMap::new(); bodies.len()],
        edge_name: BTreeMap::new(),
        face_name: BTreeMap::new(),
        gap: None,
        own: false,
    };
    b.vertices()?;
    b.copy(&mut budget, cx.stop)?;
    let (body, changes) = b
        .draft
        .finish(cx.doc)
        .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))?;
    Ok(Done::new(body, changes, Report::empty(budget.used())))
}

/// The items, where each sheet's start, and each item's group.
pub(crate) struct Index<'a> {
    pub(crate) items: &'a [Item],
    /// Sheet `i`'s items are `start[i]..start[i + 1]`, in id order.
    pub(crate) start: &'a [usize],
    pub(crate) group_of: Vec<Option<usize>>,
}

impl Index<'_> {
    /// The item of sheet `i`'s vertex `v`.
    fn item(&self, i: usize, v: VertexId) -> Option<usize> {
        let (lo, hi) = (*self.start.get(i)?, *self.start.get(i + 1)?);
        let slice = self.items.get(lo..hi)?;
        slice
            .binary_search_by_key(&v, |it| it.vertex)
            .ok()
            .map(|k| lo + k)
    }
}

pub(crate) fn group_of(n: usize, groups: &[Group]) -> Vec<Option<usize>> {
    let mut out = vec![None; n];
    for (g, group) in groups.iter().enumerate() {
        for &m in &group.members {
            if let Some(slot) = out.get_mut(m) {
                *slot = Some(g);
            }
        }
    }
    out
}

/// The stitched draft as it is built.
pub(crate) struct Build<'a> {
    pub(crate) sheets: &'a [&'a Brep],
    pub(crate) ix: &'a Index<'a>,
    pub(crate) groups: &'a [Group],
    pub(crate) draft: Draft,
    /// Each item's draft vertex, once made.
    pub(crate) at: Vec<Option<VertexId>>,
    /// Each group's draft vertex, once made.
    pub(crate) group_at: Vec<Option<VertexId>>,
    /// Each sheet's edges' draft edges, once copied (sheet 0's keep their ids).
    pub(crate) edge_at: Vec<BTreeMap<EdgeId, EdgeId>>,
    /// Each draft curve edge's sheet edge, once cut (a piece names the edge it came from).
    pub(crate) edge_name: BTreeMap<EdgeId, (Operand, EdgeId)>,
    /// Each copied face's sheet face; sheet 0's faces keep their ids and are not listed.
    pub(crate) face_name: BTreeMap<FaceId, (Operand, FaceId)>,
    /// The gap a sew within a gap widens open edges and their vertices to (mm).
    pub(crate) gap: Option<f64>,
    /// A sheet's own pass ([`crate::own`]): one sheet, whose groups are its own vertices,
    /// merged in place, and whose own open edges are joined; nothing is cut.
    pub(crate) own: bool,
}

/// What [`Build::accuracy`] gives: the warnings, the raises and the report's entries.
type Accounts = (Vec<Warning>, Vec<Raise>, Vec<Identified>);

/// A `Measured` record of `mm`.
pub(crate) fn measured(mm: f64) -> Option<Arc<Recorded>> {
    Accuracy::new(Length::from_mm(mm)).map(|acc| {
        Arc::new(Recorded {
            acc,
            basis: Basis::Measured,
        })
    })
}

impl Build<'_> {
    /// Whether the draft is closed: every curve edge of two fins, no wire or lone vertex.
    fn closed(&self) -> bool {
        self.draft
            .edges()
            .all(|e| !matches!(e.shape(), Some(EdgeShape::Curve { .. })) || e.fins().count() == 2)
            && self
                .draft
                .shells()
                .all(|s| s.record().wires.is_empty() && s.record().lone_vertices.is_empty())
    }

    fn item(&self, k: usize) -> Result<&Item, StitchError> {
        self.ix
            .items
            .get(k)
            .ok_or(StitchError::Defect(StitchDefect::Draft))
    }

    /// Sheet `i`'s vertex `v` in the draft.
    pub(crate) fn vertex_of(&self, i: usize, v: VertexId) -> Result<VertexId, StitchError> {
        self.ix
            .item(i, v)
            .and_then(|k| self.at.get(k).copied().flatten())
            .ok_or(StitchError::Defect(StitchDefect::Draft))
    }

    /// Sheet `i`'s edge `e` in the draft.
    pub(crate) fn edge_of(&self, i: usize, e: EdgeId) -> Result<EdgeId, StitchError> {
        if i == 0 {
            return Ok(e);
        }
        self.edge_at
            .get(i)
            .and_then(|m| m.get(&e))
            .copied()
            .ok_or(StitchError::Defect(StitchDefect::Draft))
    }

    pub(crate) fn sheet(&self, i: usize) -> Result<&Brep, StitchError> {
        self.sheets
            .get(i)
            .copied()
            .ok_or(StitchError::Defect(StitchDefect::Draft))
    }

    /// The kept record of `group`, from its sheet.
    fn kept_record(&self, group: &Group) -> Result<scx_brep::VertexRecord, StitchError> {
        let kept = self.item(group.kept)?;
        Ok(self
            .sheet(kept.operand.index())?
            .vertex(kept.vertex)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?
            .record()
            .clone())
    }

    /// Every vertex in the draft: sheet 0's kept (a group's record written over its own
    /// where another member is kept), a group's first copy where sheet 0 has none, and a
    /// copy of each other vertex.
    pub(crate) fn vertices(&mut self) -> Result<(), StitchError> {
        let groups = self.groups;
        for (g, group) in groups.iter().enumerate() {
            let Some(&m0) = group.members.first() else {
                continue;
            };
            let first = self.item(m0)?;
            if first.operand.index() != 0 {
                continue;
            }
            let v0 = first.vertex;
            if group.kept != m0 {
                let rec = self.kept_record(group)?;
                *self
                    .draft
                    .vertex_mut(v0)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))? = rec;
            }
            if let Some(slot) = self.group_at.get_mut(g) {
                *slot = Some(v0);
            }
            if self.own {
                self.fold(group, v0)?;
            }
        }
        for k in 0..self.ix.items.len() {
            let it = *self.item(k)?;
            if it.operand.index() == 0 {
                // A member of sheet 0's own group stands at its group's vertex.
                let v = match self.ix.group_of.get(k).copied().flatten() {
                    Some(g) if self.own => self
                        .group_at
                        .get(g)
                        .copied()
                        .flatten()
                        .ok_or(StitchError::Defect(StitchDefect::Draft))?,
                    _ => it.vertex,
                };
                if let Some(slot) = self.at.get_mut(k) {
                    *slot = Some(v);
                }
                continue;
            }
            let origin = Origin::Operand(it.operand, Entity::Vertex(it.vertex));
            let v = if let Some(g) = self.ix.group_of.get(k).copied().flatten() {
                self.member(g, it, origin)?
            } else {
                let rec = self
                    .sheet(it.operand.index())?
                    .vertex(it.vertex)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?
                    .record()
                    .clone();
                let v = self.draft.add_vertex(rec).map_err(too_large)?;
                self.draft.derive(v, origin).map_err(draft_defect)?;
                v
            };
            if let Some(slot) = self.at.get_mut(k) {
                *slot = Some(v);
            }
        }
        Ok(())
    }

    /// A sheet's own group merged in place onto `v0`, its first member: every other
    /// member's edges end at `v0` instead, and the member is merged into it.
    fn fold(&mut self, group: &Group, v0: VertexId) -> Result<(), StitchError> {
        let sheets = self.sheets;
        let sheet = sheets
            .first()
            .copied()
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        for &m in group.members.iter().skip(1) {
            let w = self.item(m)?.vertex;
            let edges: Vec<EdgeId> = sheet
                .vertex(w)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?
                .edges()
                .map(scx_brep::Edge::id)
                .collect();
            for e in edges {
                let g = self
                    .draft
                    .edge_mut(e)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?;
                for end in &mut g.ends {
                    if *end == w {
                        *end = v0;
                    }
                }
            }
            self.draft
                .merge_vertex(w, v0)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        }
        Ok(())
    }

    /// The draft vertex of `it`, a member of group `g` from sheet 1 on: sheet 0's member
    /// (with `it` coincident onto it), or the group's first copy (with `it` derived into it).
    fn member(&mut self, g: usize, it: Item, origin: Origin) -> Result<VertexId, StitchError> {
        let group = self
            .groups
            .get(g)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        match self.group_at.get(g).copied().flatten() {
            Some(v) if self.has_sheet0(group)? => {
                self.draft
                    .coincident(it.operand, it.vertex, v)
                    .map_err(draft_defect)?;
                Ok(v)
            }
            Some(v) => {
                self.draft.derive(v, origin).map_err(draft_defect)?;
                Ok(v)
            }
            None => {
                let rec = self.kept_record(group)?;
                let v = self.draft.add_vertex(rec).map_err(too_large)?;
                self.draft.derive(v, origin).map_err(draft_defect)?;
                if let Some(slot) = self.group_at.get_mut(g) {
                    *slot = Some(v);
                }
                Ok(v)
            }
        }
    }

    fn has_sheet0(&self, group: &Group) -> Result<bool, StitchError> {
        let Some(&m0) = group.members.first() else {
            return Ok(false);
        };
        Ok(self.item(m0)?.operand.index() == 0)
    }

    /// Each group's warnings, raise and report entry: its accuracy grown, as `Measured`,
    /// to the farthest edge or pcurve end the merge moves and to its spread, where that is
    /// beyond its reach.
    pub(crate) fn accuracy(
        &mut self,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Accounts, StitchError> {
        let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
        let (mut warnings, mut raised, mut identified) = (Vec::new(), Vec::new(), Vec::new());
        let groups = self.groups;
        for (g, group) in groups.iter().enumerate() {
            stop.check()?;
            let v = self
                .group_at
                .get(g)
                .copied()
                .flatten()
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            let kept = *self.item(group.kept)?;
            let p = kept.point;
            let mut spread: f64 = 0.0;
            let mut need: f64 = 0.0;
            let mut members = Vec::with_capacity(group.members.len());
            for &m in &group.members {
                let it = *self.item(m)?;
                members.push((it.operand, it.vertex));
                spread = spread.max(it.point.distance(p));
                need = need.max(self.moved(it, p, budget)?);
            }
            need = need.max(spread);
            let before = self
                .draft
                .vertex(v)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?
                .accuracy()
                .copied();
            let entity = Entity::Vertex(v);
            if need > reach(before.as_ref()) {
                let after = measured(need);
                let (Some(a), b) = (after.as_ref().map(|r| r.acc), before.as_ref()) else {
                    return Err(StitchError::Defect(StitchDefect::Draft));
                };
                raised.push(Raise {
                    entity,
                    before: b.map_or(Accuracy::ZERO, |r| r.acc),
                    after: a,
                });
                warnings.push(Warning {
                    entity,
                    kind: WarningKind::AccuracyRaised,
                });
                self.draft
                    .vertex_mut(v)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?
                    .accuracy = after;
            }
            warnings.push(Warning {
                entity,
                kind: WarningKind::Coincident,
            });
            identified.push(Identified {
                vertex: v,
                members,
                kept: (kept.operand, kept.vertex),
                spread: Length::from_mm(spread),
            });
        }
        identified.sort_by_key(|i| i.vertex);
        Ok((warnings, raised, identified))
    }

    /// How far from `p` the merge moves the ends of `it`'s edges and pcurves: each edge
    /// curve's end at it, and each use's surface point there.
    fn moved(&self, it: Item, p: Point3, budget: &mut Budget) -> Result<f64, StitchError> {
        let sheet = self.sheet(it.operand.index())?;
        let vertex = sheet
            .vertex(it.vertex)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let mut far: f64 = 0.0;
        for e in vertex.edges() {
            let g = e.geometry();
            // A pcurve runs over the edge's interval min to max, whatever its use's sense:
            // its min end is at `ends[0]`, its max end at `ends[1]`.
            let at = [g.ends[0] == it.vertex, g.ends[1] == it.vertex];
            if let EdgeShape::Curve { curve, interval } = &g.shape {
                for (hit, t) in at.into_iter().zip([interval.min(), interval.max()]) {
                    if hit {
                        far = far.max(curve.point(t).distance(p));
                    }
                }
            }
            for u in e.uses() {
                budget.charge(UNIT)?;
                let surface = u.face().surface();
                match u.geom() {
                    UseGeom::Point(uv) => {
                        if at.contains(&true) {
                            far = far.max(surface.point(*uv).distance(p));
                        }
                    }
                    UseGeom::Pcurve { curve, interval } => {
                        for (hit, t) in at.into_iter().zip([interval.min(), interval.max()]) {
                            if hit {
                                far = far.max(surface.point(curve.point(t)).distance(p));
                            }
                        }
                    }
                }
            }
        }
        Ok(far)
    }

    /// Every other sheet's regions, edges, shells and faces, copied in that order with its
    /// ids mapped; each edge, face and vertex derived from its operand's.
    fn copy(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), StitchError> {
        let sheets = self.sheets;
        for (i, s) in sheets.iter().enumerate().skip(1) {
            stop.check()?;
            // Sheet 0's features left out come with its draft; the others' are copied in
            // with their faces (PF2821).
            self.draft.carry_removed(s);
            let operand = Operand::from_raw(i as u32);
            let mut regions: BTreeMap<RegionId, RegionId> = BTreeMap::new();
            regions.insert(RegionId::OUTSIDE, RegionId::OUTSIDE);
            for r in s.regions().filter(|r| !r.is_outside()) {
                let x = self.draft.add_region(r.is_solid()).map_err(too_large)?;
                regions.insert(r.id(), x);
            }
            let vertex = |v: VertexId| -> Result<VertexId, StitchError> {
                self.ix
                    .item(i, v)
                    .and_then(|k| self.at.get(k).copied().flatten())
                    .ok_or(StitchError::Defect(StitchDefect::Draft))
            };
            let mut ends = Vec::with_capacity(s.edges().len());
            for e in s.edges() {
                ends.push(e.ends().map(vertex));
            }
            let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
            for (e, [a, b]) in s.edges().zip(ends) {
                budget.charge(UNIT)?;
                let mut g = e.geometry().clone();
                g.ends = [a?, b?];
                let x = self.draft.add_edge(g).map_err(too_large)?;
                self.draft
                    .derive(x, Origin::Operand(operand, Entity::Edge(e.id())))
                    .map_err(draft_defect)?;
                edges.insert(e.id(), x);
            }
            if let Some(slot) = self.edge_at.get_mut(i) {
                slot.clone_from(&edges);
            }
            let edge = |e: EdgeId| {
                edges
                    .get(&e)
                    .copied()
                    .ok_or(StitchError::Defect(StitchDefect::Draft))
            };
            let mut shells: BTreeMap<ShellId, ShellId> = BTreeMap::new();
            for sh in s.shells() {
                let mut rec = sh.record().clone();
                rec.region = regions
                    .get(&rec.region)
                    .copied()
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?;
                rec.wires = rec
                    .wires
                    .iter()
                    .map(|&e| edge(e))
                    .collect::<Result<_, _>>()?;
                rec.lone_vertices = rec
                    .lone_vertices
                    .iter()
                    .map(|&v| vertex(v))
                    .collect::<Result<_, _>>()?;
                let x = self.draft.add_shell(rec).map_err(too_large)?;
                shells.insert(sh.id(), x);
            }
            let mut faces: BTreeMap<FaceId, FaceId> = BTreeMap::new();
            for f in s.faces() {
                budget.charge(UNIT)?;
                let mut rec = f.record().clone();
                for side in &mut rec.sides {
                    *side = shells
                        .get(side)
                        .copied()
                        .ok_or(StitchError::Defect(StitchDefect::Draft))?;
                }
                for lp in &mut rec.loops {
                    for u in &mut lp.uses {
                        u.edge = edge(u.edge)?;
                    }
                }
                let x = self.draft.add_face(rec).map_err(too_large)?;
                self.draft
                    .derive(x, Origin::Operand(operand, Entity::Face(f.id())))
                    .map_err(draft_defect)?;
                faces.insert(f.id(), x);
                self.face_name.insert(x, (operand, f.id()));
            }
            // `add_face` appends fins in face order; an edge of three or more fins takes
            // its sheet's radial order back.
            for e in s.edges().filter(|e| e.fins().len() > 2) {
                let fins = e
                    .fins()
                    .map(|mut fin| {
                        fin.face = faces
                            .get(&fin.face)
                            .copied()
                            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
                        Ok(fin)
                    })
                    .collect::<Result<Vec<_>, StitchError>>()?;
                self.draft
                    .adjacency_mut(edge(e.id())?)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?
                    .fins = fins;
            }
        }
        Ok(())
    }
}
