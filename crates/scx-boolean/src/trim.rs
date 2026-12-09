// Written for solidcorex. Apache-2.0.
//! [`trim`]: a sheet trimmed by another sheet, keeping the regions nearest given points
//! (BO16; 75 §7; the pin's `trim_sheet`, `O/trim.rs:276`); [`split_sheet`]: the same cut,
//! every region kept as its own body.
//!
//! 1. **The cut.** Every face of the target is cut where the tool crosses it, in one pass of
//!    [`split_faces`](crate::split_faces) (stages 1 to 5, the tool's faces not kept). The
//!    cut lines are the new edges the tool made: those with one of the tool's faces among
//!    their origins.
//! 2. **Regions.** Faces of the cut target that share an edge which is not a cut line are
//!    in one region: a join of the target's own faces stays a join unless the tool crosses
//!    it. A tool that crosses nothing, or whose cut lines all have one region on both sides
//!    (a cut that does not go round: a slit, or a line along a closed tube), does not cut
//!    ([`TrimRefusal::DoesNotCut`]).
//! 3. **Picks.** Each point picks the region of the face nearest it, the distance to the
//!    face as it is trimmed ([`scx_bodyq::pick_at`]). A point whose second-nearest region is
//!    within the coincidence of the two faces of its nearest (a point on a cut, or one as
//!    near one side of it as the other) picks nothing for sure and is refused
//!    ([`TrimRefusal::AmbiguousPick`]); there is no tie-break by id.
//! 4. **Kept.** The faces of the regions no point picks go, with the edges and vertices only
//!    they used; the faces left are put in one shell of the outside per connected piece
//!    (faces that share a vertex).
//!
//! The target is operand 0 of the result's lineage, the tool operand 1. Both are read only.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, BodyqUnsupported, pick_at};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, Entity, EntityKind, FaceId, Operand, Origin, RegionId, ShellRecord};
use scx_brep::{Changes, VertexId};
use scx_num::budget::Budget;
use scx_num::extent3d::Extent3d;
use scx_num::units::{Length, coincident};
use scx_num::vector3d::Point3;

use crate::boolean::{NoItems, same_document};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::accuracy_near;
use crate::split::{SplitRefusal, Tool};
use crate::split_faces::split_faces;

/// Why a trim is refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TrimRefusal {
    /// The operand (0 the target, 1 the tool) is not a sheet: it has no face, or a solid
    /// region.
    NotSheet(Operand),
    /// No point to keep a region by.
    NoPicks,
    /// Point `i` has a coordinate that is not finite.
    NotFinite(usize),
    /// The tool does not cut the target: it crosses no face, or every cut line has one
    /// region on both sides.
    DoesNotCut,
    /// Point `i` is as near one region as another, within the coincidence of the faces
    /// nearest it (it lies on a cut, or level with one): it picks no region for sure.
    AmbiguousPick(usize),
}

const fn refused(cause: TrimRefusal) -> BooleanError {
    BooleanError::Refused(BooleanRefusal::Trim(cause))
}

pub(crate) const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// Whether `b` is a sheet: some face, and no solid region.
fn sheet(b: &Brep) -> bool {
    b.faces().len() > 0 && !b.regions().any(scx_brep::Region::is_solid)
}

/// `target` trimmed by `tool`, built in `target.edit()`: the target cut where the tool
/// crosses it, keeping the regions the points in `keep` pick (module docs). Each point picks
/// the region of the face nearest it; several points may pick one region. When every region
/// is picked the cut target is returned whole.
///
/// The changes are against the target; the cut lines have the tool's faces (operand 1) among
/// their origins. The report's work is the cut's and the picks'.
///
/// # Errors
///
/// - [`TrimRefusal`] (as [`BooleanRefusal::Trim`]): an operand that is not a sheet, no point
///   or one not finite, a tool that does not cut the target, a point that picks no region
///   for sure.
/// - [`BooleanRefusal::OtherDocument`] for an operand of another resolution than `cx.doc`'s.
/// - As [`split_faces`](crate::split_faces) otherwise: tool sections that cross where
///   crossings are not computed yet, NURBS faces, pairs with no closed form, the budget, the
///   stop flag, defects.
pub fn trim(
    target: &Brep,
    tool: &Brep,
    keep: &[Point3],
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    same_document(target, Operand::from_raw(0), cx)?;
    same_document(tool, Operand::from_raw(1), cx)?;
    for (i, b) in [target, tool].into_iter().enumerate() {
        if !sheet(b) {
            return Err(refused(TrimRefusal::NotSheet(Operand::from_raw(
                u32::try_from(i).unwrap_or(1),
            ))));
        }
    }
    let facing = tool.faces().next().ok_or_else(defect)?.id();
    trim_by(
        target,
        Tool::Sheet {
            sheet: tool,
            facing,
        },
        keep,
        cx,
    )
}

/// `target` trimmed by `tool`, a surface or a sheet ([`Tool`]), as [`trim`] trims by a sheet:
/// a [`Tool::Surface`] is taken unbounded (a plane) or over its whole domain, as
/// [`split_faces`] cuts by it, so a caller need not size a sheet for it. A sheet tool's
/// `facing` is not read.
///
/// # Errors
///
/// As [`trim`]; [`TrimRefusal::NotSheet`] of operand 1 only for a [`Tool::Sheet`].
pub fn trim_by(
    target: &Brep,
    tool: Tool<'_>,
    keep: &[Point3],
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    same_document(target, Operand::from_raw(0), cx)?;
    if !sheet(target) {
        return Err(refused(TrimRefusal::NotSheet(Operand::from_raw(0))));
    }
    if let Tool::Sheet { sheet: s, .. } = tool {
        same_document(s, Operand::from_raw(1), cx)?;
        if !sheet(s) {
            return Err(refused(TrimRefusal::NotSheet(Operand::from_raw(1))));
        }
    }
    if keep.is_empty() {
        return Err(refused(TrimRefusal::NoPicks));
    }
    if let Some(i) = keep.iter().position(|p| !p.is_finite()) {
        return Err(refused(TrimRefusal::NotFinite(i)));
    }
    let (cut, region, mut budget) = cut_regions(target, tool, cx)?;
    let body = &cut.body;
    // 3. Picks.
    let kept = picked_regions(body, &region, keep, &mut budget, cx)?;
    // 4. Kept.
    let removed: BTreeSet<FaceId> = region
        .iter()
        .filter(|(_, r)| !kept.contains(r))
        .map(|(&f, _)| f)
        .collect();
    cx.stop.check()?;
    if removed.is_empty() {
        return Ok(Done::new(
            cut.body,
            cut.changes,
            Report::empty(budget.used()),
        ));
    }
    let (out, changes) = without(body, &removed, cx)?;
    let changes = cut.changes.then(changes, &out, |o| o);
    Ok(Done::new(out, changes, Report::empty(budget.used())))
}

/// `target` split by `tool` into every region of the cut, each its own body built in
/// `target.edit()`: the target cut where the tool crosses it (steps 1 and 2 of the module
/// docs), with the faces of every other region taken away (the pin's `split_sheet`,
/// `O/trim.rs:448`). The pieces come in the order of their lowest face in the cut, and every
/// face of the cut is in exactly one, so together they are the whole target. The target may
/// also be closed (a solid's shells): its regions are then open sheets, the solid gone.
///
/// Each piece's changes are against the target, the cut lines with the tool's faces
/// (operand 1) among their origins. Its report's work is the cut's.
///
/// # Errors
///
/// - [`TrimRefusal`] (as [`BooleanRefusal::Trim`]): a target with no face or a tool that is
///   not a sheet ([`TrimRefusal::NotSheet`]), a tool that does not cut the target.
/// - [`BooleanRefusal::OtherDocument`] for an operand of another resolution than `cx.doc`'s.
/// - As [`split_faces`](crate::split_faces) otherwise.
pub fn split_sheet(
    target: &Brep,
    tool: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Vec<Done<NoItems>>, BooleanError> {
    same_document(target, Operand::from_raw(0), cx)?;
    same_document(tool, Operand::from_raw(1), cx)?;
    if target.faces().len() == 0 {
        return Err(refused(TrimRefusal::NotSheet(Operand::from_raw(0))));
    }
    if !sheet(tool) {
        return Err(refused(TrimRefusal::NotSheet(Operand::from_raw(1))));
    }
    let facing = tool.faces().next().ok_or_else(defect)?.id();
    let (cut, region, budget) = cut_regions(
        target,
        Tool::Sheet {
            sheet: tool,
            facing,
        },
        cx,
    )?;
    let roots: BTreeSet<usize> = region.values().copied().collect();
    let mut pieces = Vec::with_capacity(roots.len());
    for r in roots {
        cx.stop.check()?;
        let others: BTreeSet<FaceId> = region
            .iter()
            .filter(|&(_, &x)| x != r)
            .map(|(&f, _)| f)
            .collect();
        let (out, changes) = without(&cut.body, &others, cx)?;
        let changes = cut.changes.clone().then(changes, &out, |o| o);
        pieces.push(Done::new(out, changes, Report::empty(budget.used())));
    }
    Ok(pieces)
}

/// The cut target, each face's region and the budget the cut charged ([`cut_regions`]).
type CutRegions = (Done<NoItems>, BTreeMap<FaceId, usize>, Budget);

/// Steps 1 and 2 of [`trim`] and [`split_sheet`]: `target` cut where `tool` crosses it, and
/// each face's region of the cut (numbered by its lowest face's place in id order), with the
/// budget the cut charged.
fn cut_regions(target: &Brep, tool: Tool<'_>, cx: &mut Cx<'_>) -> Result<CutRegions, BooleanError> {
    let faces: Vec<FaceId> = target.faces().map(scx_brep::Face::id).collect();
    // 1. The cut.
    let cut = split_faces(target, &faces, &[tool], cx).map_err(|e| match e {
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::ToolStopsShort { .. })) => {
            refused(TrimRefusal::DoesNotCut)
        }
        e => e,
    })?;
    let mut budget = cx.budget();
    budget.charge(cut.report.work)?;
    let body = &cut.body;
    let lines = cut_lines(body, &cut.changes);
    if lines.is_empty() {
        return Err(refused(TrimRefusal::DoesNotCut));
    }
    // 2. Regions.
    let region = regions(body, &lines);
    let separates = lines.iter().any(|&e| {
        let mut fins = body.edge(e).into_iter().flat_map(scx_brep::Edge::fins);
        let first = fins.next().and_then(|f| region.get(&f.face));
        fins.any(|f| region.get(&f.face) != first)
    });
    if !separates {
        return Err(refused(TrimRefusal::DoesNotCut));
    }
    Ok((cut, region, budget))
}

/// The regions (by number) the points in `keep` pick: each point the region of the face nearest
/// it, as the face is trimmed; a point as near a second region as its own, within coincidence,
/// is [`TrimRefusal::AmbiguousPick`]. An aperture that reaches every face from each point.
pub(crate) fn picked_regions(
    body: &Brep,
    region: &BTreeMap<FaceId, usize>,
    keep: &[Point3],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<usize>, BooleanError> {
    let bounds = body.bounding_box().ok_or_else(defect)?;
    let reach = keep
        .iter()
        .map(|&p| bounds.max_distance_to_point(p))
        .fold(0.0_f64, f64::max);
    let picked = pick_at(
        body,
        keep,
        EntityKind::Face,
        Length::from_mm(reach),
        budget,
        cx.stop,
    )
    .map_err(query)?;
    let res = cx.doc.resolution();
    let mut kept: BTreeSet<usize> = BTreeSet::new();
    for (i, row) in picked.iter().enumerate() {
        let mut best: Vec<(usize, f64, FaceId, Point3)> = Vec::with_capacity(2);
        for p in row {
            let Entity::Face(f) = p.entity else { continue };
            let r = *region.get(&f).ok_or_else(defect)?;
            if best.iter().any(|b| b.0 == r) {
                continue;
            }
            best.push((r, p.distance, f, p.at));
            if best.len() == 2 {
                break;
            }
        }
        let &(r, near, f, at_f) = best.first().ok_or_else(defect)?;
        if let Some(&(_, second, g, at_g)) = best.get(1) {
            // Each face's own accuracy, with the records of its rim entities at the point
            // picked on it: a record counts where it is (research 98, PF2329 S3).
            let acc = |f: FaceId, at: Point3| {
                body.face(f)
                    .and_then(|face| accuracy_near(face, &Extent3d::from_point(at)?))
            };
            let coin = coincident(
                res,
                acc(f, at_f).unwrap_or_default(),
                acc(g, at_g).unwrap_or_default(),
            );
            if second - near <= coin.mm() {
                return Err(refused(TrimRefusal::AmbiguousPick(i)));
            }
        }
        kept.insert(r);
    }
    Ok(kept)
}

/// A body query's error as the trim's.
fn query(e: BodyqError) -> BooleanError {
    match e {
        BodyqError::Exhausted { limit } => BooleanError::Exhausted { limit },
        BodyqError::Cancelled => BooleanError::Cancelled,
        BodyqError::Unsupported(BodyqUnsupported::Nurbs { at }) => {
            BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                operand: Operand::from_raw(0),
                at,
                site: crate::error::NurbsSite::Trim,
            })
        }
        e => BooleanError::Defect(BooleanDefect::Query(e)),
    }
}

/// The edges of the cut body the tool made: one of its faces among their origins.
fn cut_lines(body: &Brep, changes: &Changes) -> BTreeSet<EdgeId> {
    body.edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| {
            changes.edges.origins(e).is_some_and(|os| {
                os.iter()
                    .any(|o| matches!(*o, Origin::Operand(op, Entity::Face(_)) if op.raw() == 1))
            })
        })
        .collect()
}

/// Each face's region: faces that share an edge which is not a cut line are one, numbered
/// by the lowest face's place in id order.
pub(crate) fn regions(body: &Brep, lines: &BTreeSet<EdgeId>) -> BTreeMap<FaceId, usize> {
    let ids: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let at: BTreeMap<FaceId, usize> = ids.iter().enumerate().map(|(i, &f)| (f, i)).collect();
    let mut root: Vec<usize> = (0..ids.len()).collect();
    for e in body.edges() {
        if lines.contains(&e.id()) {
            continue;
        }
        let mut fins = e.fins().filter_map(|f| at.get(&f.face).copied());
        let Some(first) = fins.next() else { continue };
        for other in fins {
            let (a, b) = (find(&mut root, first), find(&mut root, other));
            if let Some(slot) = root.get_mut(a.max(b)) {
                *slot = a.min(b);
            }
        }
    }
    ids.iter()
        .enumerate()
        .map(|(i, &f)| (f, find(&mut root, i)))
        .collect()
}

fn find(root: &mut [usize], mut i: usize) -> usize {
    while let Some(&p) = root.get(i) {
        if p == i {
            break;
        }
        let up = root.get(p).copied().unwrap_or(p);
        if let Some(slot) = root.get_mut(i) {
            *slot = up;
        }
        i = up;
    }
    i
}

/// `body` (a sheet) less `removed`, with the edges and vertices only they used, the faces left
/// in one shell of the outside per piece (faces that share a vertex).
pub(crate) fn without(
    body: &Brep,
    removed: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<(Brep, Changes), BooleanError> {
    let mut draft = body.edit();
    let mut orphans: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in removed {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let e = u.record().edge;
            let only = body
                .edge(e)
                .is_some_and(|e| e.fins().all(|fin| removed.contains(&fin.face)));
            if only {
                orphans.insert(e);
            }
        }
    }
    let mut lone: BTreeSet<VertexId> = BTreeSet::new();
    for &e in &orphans {
        let Some(edge) = body.edge(e) else { continue };
        for v in edge.ends() {
            if body
                .vertex(v)
                .is_some_and(|v| v.edges().all(|o| orphans.contains(&o.id())))
            {
                lone.insert(v);
            }
        }
    }
    // The pieces left, by shared vertices.
    let left: Vec<FaceId> = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !removed.contains(f))
        .collect();
    let mut root: Vec<usize> = (0..left.len()).collect();
    let mut first: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, &f) in left.iter().enumerate() {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            for v in edge.ends() {
                if let Some(&j) = first.get(&v) {
                    let (a, b) = (find(&mut root, i), find(&mut root, j));
                    if let Some(slot) = root.get_mut(a.max(b)) {
                        *slot = a.min(b);
                    }
                } else {
                    first.insert(v, i);
                }
            }
        }
    }
    for &f in removed {
        draft.remove_face(f);
    }
    for &e in &orphans {
        draft.remove_edge(e);
    }
    for &v in &lone {
        draft.remove_vertex(v);
    }
    let mut shells: BTreeMap<usize, scx_brep::ShellId> = BTreeMap::new();
    for (i, &f) in left.iter().enumerate() {
        let r = find(&mut root, i);
        let s = if let Some(&s) = shells.get(&r) {
            s
        } else {
            let s = draft
                .add_shell(ShellRecord::new(RegionId::OUTSIDE))
                .map_err(|_| defect())?;
            shells.insert(r, s);
            s
        };
        draft.face_mut(f).ok_or_else(defect)?.sides = [s, s];
    }
    for s in body.shells() {
        if s.wires().next().is_none() && s.lone_vertices().next().is_none() {
            draft.remove_shell(s.id());
        }
    }
    // A solid cut open is a sheet: the solid and void regions go (none, for a sheet).
    for r in body.regions().map(scx_brep::Region::id) {
        if r != RegionId::OUTSIDE {
            draft.remove_region(r);
        }
    }
    draft.finish(cx.doc).map_err(|_| defect())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod pick_tests {
    use std::collections::BTreeMap;
    use std::sync::Arc;

    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document};
    use scx_num::budget::Budget;
    use scx_num::cert::{Basis, Recorded};
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::block;

    use super::picked_regions;

    /// Research 98 (PF2329 S3, the trim's pick): a point is as near a second region as its
    /// own within the faces' own accuracies, and a rim record only where the point's feet
    /// are. The unit block's top (region 0, the rest region 1), its far edge on y = 1
    /// recorded 1e-3: a point on the top 5e-4 from its edge on y = 0 picks the top (the whole
    /// rim's record made it ambiguous); one 5e-4 from the recorded edge is ambiguous.
    #[test]
    fn a_pick_reads_rim_records_only_where_its_feet_are() {
        let doc = Document::default();
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
        let top = made.faces.top;
        let far = made
            .body
            .face(top)
            .unwrap()
            .uses()
            .find(|u| {
                let e = u.edge();
                (e.start().point().y - 1.0).abs() + (e.end().point().y - 1.0).abs() < 1e-9
            })
            .unwrap()
            .edge()
            .id();
        let mut d = made.body.edit();
        d.edge_mut(far).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            basis: Basis::Measured,
        }));
        let body: Brep = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let region: BTreeMap<_, _> = body
            .faces()
            .map(|f| (f.id(), usize::from(f.id() != top)))
            .collect();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let mut budget = Budget::unlimited();
        let got = picked_regions(
            &body,
            &region,
            &[Point3::new(0.5, 5e-4, 1.0)],
            &mut budget,
            &cx,
        )
        .unwrap();
        assert_eq!(got.into_iter().collect::<Vec<_>>(), vec![0]);
        let got = picked_regions(
            &body,
            &region,
            &[Point3::new(0.5, 1.0 - 5e-4, 1.0)],
            &mut budget,
            &cx,
        );
        assert!(got.is_err(), "{got:?}");
    }
}
