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
//!    it. Where it crosses the target along such a join (a ring halved in the plane of its
//!    seam, a tube through its seam's ruling) no edge is made, and the join is a cut line.
//!    A tool that crosses nothing, or whose cut lines all have one region on both sides
//!    (a cut that does not go round: a slit, or a line along a closed tube), does not cut
//!    ([`TrimRefusal::DoesNotCut`]). A line where the tool only touches the target (a plane
//!    tangent to a cylinder), or dips past it and back by no more than their coincidence, is
//!    no cut line and leaves no edge ([`crate::grazing`], PF6582); where nothing else parts
//!    the target the ask is refused ([`TrimRefusal::OnlyTouches`]). The pin cuts there
//!    (docs/12 `trim-cuts-at-a-touch`).
//! 3. **Picks.** Each point picks the region of the face nearest it, the distance to the
//!    face as it is trimmed ([`scx_bodyq::pick_at`]). A point whose second-nearest region is
//!    within the coincidence of the two faces of its nearest (a point on a cut, or one as
//!    near one side of it as the other) picks nothing for sure and is refused
//!    ([`TrimRefusal::AmbiguousPick`]); there is no tie-break by id.
//! 4. **Kept.** The faces of the regions no point picks go, with the edges and vertices only
//!    they used; the faces left are put in one shell per connected piece (faces that share a
//!    vertex) and region. A piece the cut leaves closed keeps the empty space inside it.
//!
//! The target is operand 0 of the result's lineage, the tool operand 1. Both are read only.

use core::ops::ControlFlow;
use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::BoxTree;
use scx_bodyq::{BodyqError, BodyqUnsupported, Picked, pick_at};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, EdgeId, Entity, EntityKind, FaceId, FaceSide, Operand, Origin, RegionId, ShellRecord,
};
use scx_brep::{Changes, VertexId};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector3d::{Point3, Vec3};

use crate::boolean::{NoItems, same_document};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::{Operands, accuracy_near};
use crate::grazing;
use crate::split::{SplitRefusal, Tool};
use crate::split_faces::{Own, cuts_of, imprinted, own_lines};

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
    /// The tool only touches the target: every line that would part it is one the tool rests
    /// on from one side, or bounds a dip no deeper than the coincidence of the two (PF6582).
    OnlyTouches,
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
    let mark = cx.scratch.owed_mark();
    let mut done =
        cx.own_budget(|budget, cx| trim_by_on(target, tool, keep, Touch::Passes, budget, cx))?;
    done.settle(cx.scratch, mark);
    Ok(done)
}

/// `target` stopped at `tool`: [`trim_by`] for a target made to run up to the tool, such as a
/// strip extended to it. What a target comes to it stops at, so a line where the tool only
/// touches it is an end of it too, where a trim, which asks what the tool parts, has none.
///
/// # Errors
///
/// As [`trim_by`], but for [`TrimRefusal::OnlyTouches`] and
/// [`BooleanUnsupported::TouchDepth`]: every line stops the target, however deep the tool goes.
pub fn trim_to(
    target: &Brep,
    tool: Tool<'_>,
    keep: &[Point3],
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let mark = cx.scratch.owed_mark();
    let mut done =
        cx.own_budget(|budget, cx| trim_by_on(target, tool, keep, Touch::Stops, budget, cx))?;
    done.settle(cx.scratch, mark);
    Ok(done)
}

/// What a line the tool only touches the target along is to it.
#[derive(Clone, Copy, PartialEq)]
enum Touch {
    /// Nothing: the target passes it whole ([`trim`], [`trim_by`], [`split_sheet`]).
    Passes,
    /// An end of the target ([`trim_to`]).
    Stops,
}

/// [`trim_by`] and [`trim_to`] on `budget`.
fn trim_by_on(
    target: &Brep,
    tool: Tool<'_>,
    keep: &[Point3],
    touch: Touch,
    budget: &mut Budget,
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
    let (cut, region) = cut_regions(target, tool, touch, budget, cx)?;
    let body = &cut.body;
    // 3. Picks.
    let kept = picked_regions(body, &region, keep, budget, cx)?;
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
///   not a sheet ([`TrimRefusal::NotSheet`]), a tool that does not cut the target or only
///   touches it.
/// - [`BooleanUnsupported::TouchDepth`]: how far the tool dips past the target is not proved.
/// - [`BooleanRefusal::OtherDocument`] for an operand of another resolution than `cx.doc`'s.
/// - As [`split_faces`](crate::split_faces) otherwise.
pub fn split_sheet(
    target: &Brep,
    tool: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Vec<Done<NoItems>>, BooleanError> {
    let mark = cx.scratch.owed_mark();
    let mut pieces = cx.own_budget(|budget, cx| split_sheet_on(target, tool, budget, cx))?;
    // Every piece rests on the one cut, so each owes what it does.
    for piece in &mut pieces {
        piece.settle(cx.scratch, mark);
    }
    Ok(pieces)
}

/// [`split_sheet`] on `budget`.
fn split_sheet_on(
    target: &Brep,
    tool: &Brep,
    budget: &mut Budget,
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
    let (cut, region) = cut_regions(
        target,
        Tool::Sheet {
            sheet: tool,
            facing,
        },
        Touch::Passes,
        budget,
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

/// The cut target and each face's region ([`cut_regions`]).
type CutRegions = (Done<NoItems>, BTreeMap<FaceId, usize>);

/// Steps 1 and 2 of [`trim`] and [`split_sheet`]: `target` cut where `tool` crosses it, and
/// each face's region of the cut (numbered by its lowest face's place in id order), the cut
/// charged to `budget`.
fn cut_regions(
    target: &Brep,
    tool: Tool<'_>,
    touch: Touch,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<CutRegions, BooleanError> {
    let faces: Vec<FaceId> = target.faces().map(scx_brep::Face::id).collect();
    let stops_short = |e| match e {
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::ToolStopsShort { .. })) => {
            refused(TrimRefusal::DoesNotCut)
        }
        e => e,
    };
    // 1. The cut.
    let mut found = cuts_of(target, &faces, &[tool], budget, cx).map_err(stops_short)?;
    let (mut cut, edges) = imprinted(target, &faces, &found, budget, cx).map_err(stops_short)?;
    // The target's own joins on the tool are lines too: no edge is made there.
    let coin = Operands {
        a: target,
        b: target,
    }
    .coincidence(None, None);
    let mut own = own_lines(&cut, &found.own, coin);
    let parted = regions_of(&cut, &own)?;
    if touch == Touch::Stops {
        owe_own(&own, cx);
        return Ok((cut, parted));
    }
    // perf: where a cut is dropped as a touch and others stay, the cuts left are imprinted
    // afresh, a second stage 5 over sections found once; the pieces the first left are what
    // the touches are read on (PF6582).
    let lines: Vec<grazing::Asked<'_>> = edges
        .iter()
        .copied()
        .zip(&found.cuts)
        .map(|(e, c)| (e, None, c))
        .chain(own.iter().map(|(e, o)| (*e, Some(o.cut().t), o.cut())))
        .collect();
    let mut keep = grazing::crossing(&cut.body, &lines, &found.held, budget, cx)?;
    if keep.iter().all(Vec::is_empty) {
        return Err(refused(TrimRefusal::OnlyTouches));
    }
    let through = keep.split_off(found.cuts.len());
    let joins = own.len();
    // The faces beside a join meet over all of it: one the tool only touches at some part of
    // is no line, though it passes through at another.
    let touched: BTreeSet<EdgeId> = own
        .iter()
        .zip(&through)
        .filter(|(_, by)| by.is_empty())
        .map(|(o, _)| o.0)
        .collect();
    own.retain(|o| !touched.contains(&o.0));
    // Whole: every face of every cut passes through. A line one face crosses at and another
    // only touches along stays, without the other in its lineage.
    let whole = keep
        .iter()
        .zip(&found.cuts)
        .all(|(k, c)| k.len() == 1 + c.also.len());
    let region = if whole && own.len() == joins {
        parted
    } else {
        if !whole {
            found.retain(&keep, budget, cx.stop)?;
            cut = imprinted(target, &faces, &found, budget, cx)
                .map_err(stops_short)?
                .0;
            let kept: Vec<Own> = own.into_iter().map(|(_, o)| o).collect();
            own = own_lines(&cut, &kept, coin);
        }
        regions_of(&cut, &own)?
    };
    owe_own(&own, cx);
    Ok((cut, region))
}

/// Owes the proof that each of `own`, the target's joins a result is parted along, lies on the
/// tool, where stages 2 and 4 only sampled or decided that ([`Own::owes`]), each once.
fn owe_own(own: &[(EdgeId, Own)], cx: &mut Cx<'_>) {
    let owes: BTreeSet<Owed> = own
        .iter()
        .flat_map(|(_, o)| o.owes.iter().copied())
        .collect();
    for owed in owes {
        cx.scratch.rest_on(owed);
    }
}

/// Step 2: each face's region of the cut target, `own` its own joins the tool meets it along.
///
/// # Errors
///
/// [`TrimRefusal::DoesNotCut`] where no cut line has two regions beside it.
fn regions_of(
    cut: &Done<NoItems>,
    own: &[(EdgeId, Own)],
) -> Result<BTreeMap<FaceId, usize>, BooleanError> {
    let body = &cut.body;
    let mut lines = cut_lines(body, &cut.changes);
    lines.extend(own.iter().map(|o| o.0));
    let region = regions(body, &lines);
    let separates = lines.iter().any(|&e| {
        let mut fins = body.edge(e).into_iter().flat_map(scx_brep::Edge::fins);
        let first = fins.next().and_then(|f| region.get(&f.face));
        fins.any(|f| region.get(&f.face) != first)
    });
    if separates {
        Ok(region)
    } else {
        Err(refused(TrimRefusal::DoesNotCut))
    }
}

/// The regions (by number) the points in `keep` pick: each point the region of the face nearest
/// it, as the face is trimmed; a point as near a second region as its own, within coincidence,
/// is [`TrimRefusal::AmbiguousPick`]. Only faces near enough to decide a point are measured
/// ([`near_faces`]).
pub(crate) fn picked_regions(
    body: &Brep,
    region: &BTreeMap<FaceId, usize>,
    keep: &[Point3],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<usize>, BooleanError> {
    let bounds = body.bounding_box().ok_or_else(defect)?;
    cx.stop.check()?;
    budget.charge(body.vertices().len().div_ceil(BOXES_PER_UNIT) as u64)?;
    let worst = worst_accuracy(body);
    let corners: Vec<Point3> = body.vertices().map(scx_brep::Vertex::point).collect();
    let boxes: Option<Vec<Extent3d>> = corners.iter().map(|&c| Extent3d::from_point(c)).collect();
    let tree = BoxTree::new(&boxes.ok_or_else(defect)?);
    cx.stop.check()?;
    let picked = keep
        .iter()
        .map(|&p| {
            let vertex = nearest(&tree, &corners, p, || {
                cx.stop.check()?;
                Ok(budget.charge(1)?)
            })?;
            near_faces(body, bounds, vertex, worst, p, budget, cx)
        })
        .collect::<Result<Vec<_>, _>>()?;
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

/// The greatest accuracy recorded on `body`'s faces, edges and vertices: no two of its faces
/// are coincident farther apart than this or the resolution.
fn worst_accuracy(body: &Brep) -> Accuracy {
    let faces = body.faces().filter_map(scx_brep::Face::accuracy);
    let edges = body.edges().filter_map(|e| e.accuracy().map(|r| r.acc));
    let vertices = body.vertices().filter_map(|v| v.accuracy().map(|r| r.acc));
    faces
        .chain(edges)
        .chain(vertices)
        .fold(Accuracy::ZERO, |a, b| if b > a { b } else { a })
}

/// Vertices put in the tree, or boxes of it looked at, for one unit of work
/// ([`picked_regions`], [`nearest`]).
const BOXES_PER_UNIT: usize = 64;

/// How far the nearest of `points` is from `p`, infinite where there is none; `tree` is over
/// their boxes. `group` is called before each [`BOXES_PER_UNIT`] boxes looked at, to charge
/// them and to ask the stop; its error ends the walk. Points all as far from `p` can make
/// the walk long.
///
/// To the bit what a loop over the points gives: a box's gap is summed as the distance is, and
/// is no more than that of any point in it, so only what can't be nearer is passed over.
fn nearest(
    tree: &BoxTree<Extent3d>,
    points: &[Point3],
    p: Point3,
    mut group: impl FnMut() -> Result<(), BooleanError>,
) -> Result<f64, BooleanError> {
    let gap = |b: &Extent3d| b.min_distance_to_point(p);
    // the least distance so far, and the boxes looked at
    let mut found = (f64::INFINITY, 0_usize);
    let walked = tree.visit_pruned(
        &mut found,
        |l, r| gap(r) < gap(l),
        |(best, looked), b| {
            if looked.is_multiple_of(BOXES_PER_UNIT)
                && let Err(e) = group()
            {
                return ControlFlow::Break(e);
            }
            *looked += 1;
            ControlFlow::Continue(gap(b) < *best)
        },
        |(best, _), i| {
            if let Some(q) = points.get(i) {
                *best = best.min(q.distance(p));
            }
            ControlFlow::Continue(())
        },
    );
    match walked {
        ControlFlow::Break(e) => Err(e),
        ControlFlow::Continue(()) => Ok(found.0),
    }
}

/// The faces of `body` that decide which region `p` picks, nearest first: every face as near as
/// the nearest and the coincidence of any two faces (`worst`, or the resolution) together.
///
/// The nearest vertex, `vertex` away, says how far to look: a face is measured to its rim's
/// vertices too, so the nearest face is no farther. That is only where to look. What settles
/// the point is the faces found. A face left out has its box, or its distance, past the reach,
/// and its box holds every point it is measured to, its rim's records included. So where the
/// gap from the nearest found to the reach, taken as the ambiguity test takes it, is more than
/// any coincidence, no face left out is nearer or as near.
///
/// Otherwise every face is measured: at once on a body with no vertex, and for a point so far
/// off that a distance's rounding is no longer small beside the coincidence (64 epsilons of the
/// largest number, so about 704 km at the default resolution), where the reach rounds away and an exact tie would look settled; and
/// after the near ones where the nearest vertex is on no face (a wire's), or where the foot a
/// face is measured to is not its nearest point (a net's, or a torus's from inside its hole).
fn near_faces(
    body: &Brep,
    bounds: Extent3d,
    vertex: f64,
    worst: Accuracy,
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Picked>, BooleanError> {
    let mut within = |reach: f64| -> Result<Vec<Picked>, BooleanError> {
        let reach = Length::from_mm(reach);
        let rows = pick_at(body, &[p], EntityKind::Face, reach, budget, cx.stop).map_err(query)?;
        rows.into_iter().next().ok_or_else(defect)
    };
    let every = bounds.max_distance_to_point(p);
    let coin = coincident(cx.doc.resolution(), worst, Accuracy::ZERO).mm();
    // What a foot and its distance can be off by, with room: some units in the last place of
    // the largest number they are made of.
    let largest = every.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
    let rounding = 64.0 * f64::EPSILON * largest;
    // Twice the coincidence, the second for the rounding.
    let apart = 2.0 * coin;
    let reach = vertex + 2.0 * apart;
    if rounding <= coin && reach < every {
        let row = within(reach)?;
        // the least a face left out can measure, by the norm it would be measured with
        let least = reach.min(Vec3::new(reach, 0.0, 0.0).length());
        if row.first().is_some_and(|f| least - f.distance >= apart) {
            return Ok(row);
        }
    }
    within(every)
}

/// A body query's error as the trim's.
fn query(e: BodyqError) -> BooleanError {
    match e {
        BodyqError::Exhausted { limit } => BooleanError::Exhausted { limit },
        BodyqError::Cancelled => BooleanError::Cancelled,
        // an open conic with no foot found is a gap too, not a defect
        BodyqError::Unsupported(
            BodyqUnsupported::Nurbs { at } | BodyqUnsupported::EdgeFoot { at },
        ) => BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: Operand::from_raw(0),
            at,
            site: crate::error::NurbsSite::Trim,
        }),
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

/// Numbers joined into sets, each named by its lowest.
pub(crate) struct Joined(Vec<usize>);

impl Joined {
    pub(crate) fn new(len: usize) -> Self {
        Self((0..len).collect())
    }

    /// The set of `i`.
    pub(crate) fn of(&mut self, i: usize) -> usize {
        find(&mut self.0, i)
    }

    pub(crate) fn join(&mut self, i: usize, j: usize) {
        let (a, b) = (self.of(i), self.of(j));
        if let Some(slot) = self.0.get_mut(a.max(b)) {
            *slot = a.min(b);
        }
    }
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

/// The regions on `face`'s front and back.
fn sides_of(face: scx_brep::Face<'_>) -> [RegionId; 2] {
    [FaceSide::Front, FaceSide::Back].map(|s| face.shell(s).region().id())
}

/// A body's regions joined into sets, each named by the outside where it holds it, else by its
/// first in id order.
struct JoinedRegions {
    ids: Vec<RegionId>,
    sets: Joined,
}

impl JoinedRegions {
    fn new(body: &Brep) -> Self {
        let others = body.regions().map(scx_brep::Region::id);
        let ids: Vec<RegionId> = core::iter::once(RegionId::OUTSIDE)
            .chain(others.filter(|&r| r != RegionId::OUTSIDE))
            .collect();
        let sets = Joined::new(ids.len());
        Self { ids, sets }
    }

    fn at(&self, r: RegionId) -> usize {
        self.ids.iter().position(|&x| x == r).unwrap_or(0)
    }

    fn join(&mut self, [a, b]: [RegionId; 2]) {
        self.sets.join(self.at(a), self.at(b));
    }

    fn of(&mut self, r: RegionId) -> RegionId {
        let i = self.sets.of(self.at(r));
        self.ids.get(i).copied().unwrap_or(RegionId::OUTSIDE)
    }
}

/// `body` (a sheet) less `removed`, with the edges and vertices only they used. A removed face
/// joins the regions on its two sides, so a piece left open has one region on both sides and a
/// closed one that lost nothing keeps the empty space inside it. The faces left are in one shell
/// per piece (faces that share a vertex) and region.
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
    let mut joined = JoinedRegions::new(body);
    // A solid cut open is a sheet: its solid and void regions go.
    if body.regions().any(scx_brep::Region::is_solid) {
        for r in body.regions() {
            joined.join([RegionId::OUTSIDE, r.id()]);
        }
    }
    for &f in removed {
        if let Some(face) = body.face(f) {
            joined.join(sides_of(face));
        }
    }
    let mut shells: BTreeMap<(usize, RegionId), scx_brep::ShellId> = BTreeMap::new();
    for (i, &f) in left.iter().enumerate() {
        let r = find(&mut root, i);
        let mut sides = [scx_brep::ShellId::from_raw(0); 2];
        let at = body.face(f).map(sides_of).ok_or_else(defect)?;
        for (side, region) in sides.iter_mut().zip(at) {
            let region = joined.of(region);
            *side = if let Some(&s) = shells.get(&(r, region)) {
                s
            } else {
                let s = draft
                    .add_shell(ShellRecord::new(region))
                    .map_err(|_| defect())?;
                shells.insert((r, region), s);
                s
            };
        }
        draft.face_mut(f).ok_or_else(defect)?.sides = sides;
    }
    for s in body.shells() {
        if s.wires().next().is_none() && s.lone_vertices().next().is_none() {
            draft.remove_shell(s.id());
        } else {
            draft.shell_mut(s.id()).ok_or_else(defect)?.region = joined.of(s.region().id());
        }
    }
    for r in body.regions().map(scx_brep::Region::id) {
        if joined.of(r) != r {
            draft.remove_region(r);
        }
    }
    draft.finish(cx.doc).map_err(|_| defect())
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
mod pick_tests {
    use core::f64::consts::TAU;
    use std::collections::{BTreeMap, BTreeSet};
    use std::sync::Arc;

    use scx_algo::box_tree::BoxTree;
    use scx_bodyq::pick_at;
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, Entity, EntityKind, FaceId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::extent3d::Extent3d;
    use scx_num::fmath::{cos, sin};
    use scx_num::frame::Frame;
    use scx_num::hash::Rng;
    use scx_num::units::{Accuracy, Length, coincident};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::block;

    use super::{BooleanError, TrimRefusal, nearest, picked_regions, refused};
    use crate::geom::accuracy_near;

    /// The unit block with its top's far edge, on y = 1, recorded 1e-3, and the top.
    fn recorded_block(doc: Document) -> (Brep, FaceId) {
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
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, top)
    }

    /// Measuring the near faces alone picks as measuring every face does: over a lattice of
    /// points in, on and round the block (its corners, edges and middle, and points beside the
    /// recorded edge), each face a region of its own, the same region or the same refusal.
    #[test]
    fn near_faces_pick_as_all_faces_do() {
        let doc = Document::default();
        let (body, _) = recorded_block(doc);
        let region: BTreeMap<_, _> = body.faces().map(scx_brep::Face::id).zip(0..).collect();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let at = [
            -40.0,
            -0.3,
            0.0,
            5e-4,
            0.2,
            0.5,
            0.9,
            1.0 - 5e-4,
            1.0,
            1.0 + 2e-3,
            7.0,
        ];
        let (mut sure, mut unsure) = (0, 0);
        let mut work = (0, 0);
        for x in at {
            for y in at {
                for z in at {
                    let p = Point3::new(x, y, z);
                    let mut near = Budget::unlimited();
                    let got = picked_regions(&body, &region, &[p], &mut near, &cx);
                    let mut every = Budget::unlimited();
                    let far = Length::from_mm(200.0);
                    let row = pick_at(&body, &[p], EntityKind::Face, far, &mut every, cx.stop)
                        .unwrap()
                        .remove(0);
                    assert_eq!(row.len(), 6);
                    let face_at = |k: usize| match row[k].entity {
                        Entity::Face(f) => f,
                        e => panic!("{e:?} is no face"),
                    };
                    let accuracy = |k: usize| {
                        let face = body.face(face_at(k)).unwrap();
                        let foot = Extent3d::from_point(row[k].at).unwrap();
                        accuracy_near(face, &foot).unwrap_or_default()
                    };
                    let coin = coincident(doc.resolution(), accuracy(0), accuracy(1)).mm();
                    if row[1].distance - row[0].distance <= coin {
                        assert_eq!(got, Err(refused(TrimRefusal::AmbiguousPick(0))), "{p:?}");
                        unsure += 1;
                    } else {
                        let nearest = face_at(0);
                        assert_eq!(got.unwrap(), BTreeSet::from([region[&nearest]]), "{p:?}");
                        sure += 1;
                    }
                    // a unit each for the vertices' tree and the walk of it
                    assert!(near.used() <= every.used() + 2, "{p:?}");
                    work = (work.0 + near.used(), work.1 + every.used());
                }
            }
        }
        assert!(sure > 100 && unsure > 100, "{sure} sure, {unsure} not");
        assert!(work.0 < work.1, "{work:?}");
    }

    /// The nearest point through the tree is the nearest of them all, to the bit.
    #[test]
    fn the_nearest_vertex_is_the_nearest_of_all() {
        let mut draw = Rng::new(11);
        let mut point = |size: f64| {
            let mut one = || size * draw.next_signed_unit();
            Point3::new(one(), one(), one())
        };
        for n in [0, 1, 7, 300] {
            let points: Vec<Point3> = (0..n).map(|_| point(10.0)).collect();
            let boxes: Vec<_> = points
                .iter()
                .map(|&q| Extent3d::from_point(q).unwrap())
                .collect();
            let tree = BoxTree::new(&boxes);
            for _ in 0..50 {
                let p = point(20.0);
                let all = points.iter().map(|q| q.distance(p));
                let want = all.fold(f64::INFINITY, f64::min);
                let got = nearest(&tree, &points, p, || Ok(())).unwrap();
                assert_eq!(got.to_bits(), want.to_bits(), "{n} points, {p:?}");
            }
        }
    }

    /// The walk is charged and asks the stop as it goes: from the middle of a ring of points
    /// all as far off, none can be passed over. It ends at the group the budget or the stop
    /// ends at, not after the ring.
    #[test]
    fn a_walk_over_equally_far_points_ends_when_told() {
        let ring: Vec<Point3> = (0..2000)
            .map(|i| {
                let t = TAU * f64::from(i) / 2000.0;
                Point3::new(5.0 * cos(t), 5.0 * sin(t), 0.0)
            })
            .collect();
        let boxes: Vec<_> = ring
            .iter()
            .map(|&q| Extent3d::from_point(q).unwrap())
            .collect();
        let tree = BoxTree::new(&boxes);
        let middle = Point3::new(0.0, 0.0, 0.0);
        let walk = |budget: &mut Budget, stop: &Stop, stops_at: u64| {
            let mut groups = 0;
            let got = nearest(&tree, &ring, middle, || {
                groups += 1;
                if groups == stops_at {
                    stop.set();
                }
                stop.check()?;
                Ok(budget.charge(1)?)
            });
            (got, groups)
        };
        let mut all = Budget::unlimited();
        let (got, groups) = walk(&mut all, &Stop::new(), u64::MAX);
        assert!((got.unwrap() - 5.0).abs() < 1e-12);
        assert_eq!(groups, all.used());
        assert!(groups > 2000 / 64, "{groups}");
        let got = walk(&mut Budget::new(3), &Stop::new(), u64::MAX);
        assert_eq!(got, (Err(BooleanError::Exhausted { limit: 3 }), 4));
        let got = walk(&mut Budget::unlimited(), &Stop::new(), 5);
        assert_eq!(got, (Err(BooleanError::Cancelled), 5));
    }

    /// A second region past the nearest vertex, but within the coincidence recorded there, still
    /// makes the pick ambiguous: a plate 5e-4 thick, its floor a region of its own, and a point
    /// off the top's corner. The corner is the nearest vertex, at 0.75^0.5; the floor's own is
    /// 2.9e-4 farther. With the top's corner recorded 1e-3 the two are as near; without, not.
    #[test]
    fn a_region_within_the_nearest_vertexs_record_is_as_near() {
        let doc = Document::default();
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let size = [1.0, 1.0, 5e-4].map(Length::from_mm);
        let made = block(&frame, size, &doc).unwrap();
        let floor = made.faces.bottom;
        let region: BTreeMap<_, _> = made
            .body
            .faces()
            .map(|f| (f.id(), usize::from(f.id() == floor)))
            .collect();
        let corner = Point3::new(0.0, 0.0, 5e-4);
        let p = Point3::new(-0.5, -0.5, 0.5 + 5e-4);
        let at = made
            .body
            .vertices()
            .find(|v| v.point().distance(corner) < 1e-9)
            .unwrap()
            .id();
        let mut d = made.body.edit();
        d.vertex_mut(at).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            basis: Basis::Measured,
        }));
        let wide = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let pick = |body: &Brep| picked_regions(body, &region, &[p], &mut Budget::unlimited(), &cx);
        assert_eq!(pick(&made.body).unwrap(), BTreeSet::from([0]));
        let got = pick(&wide);
        assert!(got.is_err(), "{got:?}");
    }

    /// Research 98 (PF2329 S3, the trim's pick): a point is as near a second region as its
    /// own within the faces' own accuracies, and a rim record only where the point's feet
    /// are. The unit block's top (region 0, the rest region 1), its far edge on y = 1
    /// recorded 1e-3: a point on the top 5e-4 from its edge on y = 0 picks the top (the whole
    /// rim's record made it ambiguous); one 5e-4 from the recorded edge is ambiguous.
    #[test]
    fn a_pick_reads_rim_records_only_where_its_feet_are() {
        let doc = Document::default();
        let (body, top) = recorded_block(doc);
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
