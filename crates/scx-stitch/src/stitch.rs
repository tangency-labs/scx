// Written for solidcorex. Apache-2.0.
//! [`stitch`]: the sheets gathered into `sheets[0].edit()`, their vertices identified.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Raise, Report, Warning, WarningKind, decided_warnings, record_owed};
use scx_brep::{
    Brep, Draft, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, RegionId, ShellId, UseGeom,
    VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Mark, Proofs, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;

use crate::edges::bodies::Flush;
use crate::edges::{
    Apart, CutEdge, Edges, Met, joined_ends, keep_open, match_ends_at_limit, met_seams, set_joined,
};
use crate::error::{StitchDefect, StitchError, StitchUnsupported, draft_defect, too_large};
use crate::orient::Fill;
use crate::own::Own;
use crate::points::{Group, Item, coincidence, identify_pairs, pairs, same_sheet};
use crate::report::{Identified, NoItems, OneSided, StitchReport, Stitched, Want, Wanted};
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
/// warning and in [`StitchReport::joined`] with the certified bound.
/// Three or more sheets' edges all within coincidence of each other are one edge of all
/// their faces, in radial order about it (a T of three sheets: row `PF6623`), where that
/// order is proved. An edge with two or more partners otherwise (sheets lying on each
/// other, a solid's edge), or one the budget share leaves undecided, is not joined and is
/// named in [`StitchReport::left`]: nothing is guessed. Sheets that are
/// joined become one shell.
///
/// **Orientation**, for [`Want::Solid`]: every curve edge must then have two fins. Each
/// connected set of faces is labelled by parity across its edges (opposite uses keep the
/// material on one side), its material put on the side MA4's certified volume sign says is
/// inside, and a closed set inside another (by point classification) made a cavity of it:
/// a void region whose outer side is a shell of the container's solid. No surface is
/// flipped: a face's sides record says which side the material is on. A sheet given closed
/// already, with no material (a union of open sheets that closes), is a sheet like the rest:
/// what it encloses becomes material, as the pin's stitch fills it. A result left as
/// sheets ([`Want::Sheets`], or [`Want::Closed`] when the joins do not close it) keeps the
/// sheets' sides, and each connected set of its faces is made to face one way, as the pin's
/// stitch does (row `PF3566`): labelled by parity across its edges from its least face, the
/// smaller set of faces facing differently is turned over (on a tie, those facing apart from
/// the least face). A set no labelling makes face one way (one-sided, or with an edge of more
/// than two fins) is left as it is.
///
/// **A sheet on a solid** (row `PF6547`, the pin's `close_onto_shared_edges`), for
/// [`Want::Solid`] and [`Want::Closed`]: a sheet's open edge joins an edge two faces of a solid
/// already share, in its radial order. Where the sheets so joined close off a space with the
/// solids' faces, the space becomes material, and each face left with material on both sides is
/// taken out ([`StitchReport::inside`]): a cover takes the place of the face under it, a lid
/// fills a pocket, a blend between two solids makes them one. A partition a solid came with
/// stays. Where a sheet crosses another or the solid itself, a face that would be taken out
/// among its faces, no space is filled: refused for [`Want::Solid`]
/// ([`SolidFault::Crossing`](crate::SolidFault::Crossing)). One that ends flat on a face taken
/// out crosses nothing, and a body or a closed set that only stands against the filled solid stays
/// beside it. A sheet that closes nothing is refused for [`Want::Solid`] (its open edge
/// [`SolidFault::Open`](crate::SolidFault::Open), or the solid
/// [`StitchUnsupported::SolidOperand`]) and left joined beside the solid otherwise.
///
/// **Closed sets of sheets**, for the same two: each is a solid, one inside another its cavity, and
/// two that only stand against each other are two solids. Two that run through each other are
/// refused ([`SolidFault::Crossing`](crate::SolidFault::Crossing)). So is one inside another that
/// touches its wall, over an area, in a line or in a point
/// ([`NestingPending::Touching`](crate::NestingPending::Touching)): the hollow would be open there,
/// and the faces given have no hole for it. A Boolean subtraction makes that pocket.
/// [`Want::AsSaved`] alone keeps such a hollow, and warns of it.
/// Closed bodies that stand flush, so that faces of both leave one line alike, are told apart by
/// their other edges, and each is stitched by itself with edges and vertices of its own (issue
/// #3701). Where the edges do not tell every sheet's body, the line stays open
/// ([`Left::Ambiguous`](crate::Left)). Where they do and the bodies are refused, as two that run
/// through each other are, [`Want::Solid`] gives that refusal, and [`Want::Closed`] the sheets with
/// the line open and the refusal in [`StitchReport::flush`]; where that stitch of all the sheets is
/// refused itself, it gives the refusal of the bodies. [`stitch_within`] does the same,
/// [`stitch_along`] does not.
///
/// **A closed set of sheets beside a solid** (row `PF11389`), joined to none, for the same two:
/// it is made a solid, nested ones cavities, as with no solid among the sheets. In a solid's void
/// it is material in that void. In a solid's material, or with a solid or another sheet in its
/// own, it is refused ([`NestingPending::Buried`](crate::NestingPending::Buried)); one that only
/// crosses a solid is kept whole beside it, as two solids are, for the check to find.
/// [`Want::EachClosed`] does the same for a closed set beside open sheets, with no solid among them.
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
///   [`StitchUnsupported::SolidOperand`] for a sheet that is already a solid where no other
///   has an edge to join to it,
///   [`StitchUnsupported::Undecided`] for an open edge the edge stage left undecided by
///   precision,
///   [`StitchUnsupported::Sign`] and [`StitchUnsupported::Nesting`] where the volume sign or
///   the point classification cannot answer yet; for a result left as sheets,
///   [`StitchUnsupported::Turn`] for a face turned to face its set's way whose pcurve cannot
///   follow; [`StitchUnsupported::TooLarge`] past the ids.
/// - [`StitchError::Exhausted`] when `cx`'s budget runs out, or for [`Want::Solid`] an edge is
///   open and a share of it ran out on a test, [`StitchError::Cancelled`]
///   when `cx.stop` is set, and [`StitchError::Defect`] for the method's own failure.
pub fn stitch(
    sheets: &[&Brep],
    want: impl Into<Wanted>,
    cx: &mut Cx<'_>,
) -> Result<Stitched, StitchError> {
    stitched(sheets, want.into(), None, cx).map(|(s, _)| s)
}

/// [`stitch`] within `gap`: every open edge of a sheet and every vertex on one reach at least
/// `gap`, so ends and open edges of different sheets that far apart are one, as
/// [`sew_within`](crate::sew_within) sews one body's pieces. A vertex that far from the inside of
/// another sheet's open edge cuts it, one edge of each sheet, where the two sheets' edges can then
/// join. It does not where another sheet's edge joins either whole, or may
/// ([`Left::Undecided`](crate::Left)), nor where an end of the edge is within `gap` of its foot. Of
/// two whose feet are within `gap` of each other the nearer cuts, and neither where they are as near
/// to within coincidence ([`Left::Ambiguous`](crate::Left)). The pin's stitch at a caller's
/// tolerance (`solidcore-ops::stitch::stitch`, `StitchFaces` at that tolerance), for sheets
/// given apart. A `gap` that is not finite and above zero is [`stitch`]'s coincidence.
///
/// # Errors
///
/// As [`stitch`].
pub fn stitch_within(
    sheets: &[&Brep],
    gap: Length,
    want: impl Into<Wanted>,
    cx: &mut Cx<'_>,
) -> Result<Stitched, StitchError> {
    let g = gap.mm();
    stitched(
        sheets,
        want.into(),
        (g.is_finite() && g > 0.0).then_some(g),
        cx,
    )
    .map(|(s, _)| s)
}

/// An edge that two sheets given to [`stitch_along`] both have: the same edge of the body the
/// sheets were made from, once on each; or one that a single sheet has twice, named twice.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Seam {
    /// The two sheets, by their places in the sheets given.
    pub sheets: [usize; 2],
    /// The edge on each, both running the same way: start with start, end with end.
    pub edges: [EdgeId; 2],
}

impl Seam {
    /// Its two edges, each with its sheet.
    pub(crate) fn keys(&self) -> [(usize, EdgeId); 2] {
        let ([s, t], [e, f]) = (self.sheets, self.edges);
        [(s, e), (t, f)]
    }
}

/// [`stitch_within`] along `seams` alone: two sheets are joined only where they were one body
/// before, whatever else of them lies within `gap`. A seam whose two edges are proved within
/// `gap` of each other (or within their own accuracy), end to end, is one edge; no other edges
/// or vertices are joined, and no edge is cut. So sheets that came to lie on each other, or
/// whose free edges came to one place, stay apart there. A seam that names a sheet or an edge
/// there is not, or one with no curve, joins nothing; one given twice, either way round, is one.
///
/// Three or more edges named with each other become one edge where every pair of them is
/// proved so and their faces' order round it is. Any other edge with more than one possible
/// partner stays open, no end of it merged for it, and is [`Left::Ambiguous`](crate::Left).
///
/// A sheet's own short edges are squeezed away as [`stitch`] does; two of its own open edges are
/// joined only along a seam that names the sheet twice (a closed face's two sides, row PF7493).
///
/// # Errors
///
/// As [`stitch`]. For [`Want::Solid`] an open edge that no test left untold is
/// [`SolidFault::Open`](crate::SolidFault::Open), also where a share of the budget ran out on
/// another seam: each seam is told by itself, so no budget closes the sheets, and a caller that
/// takes sheets too may ask for them.
pub fn stitch_along(
    sheets: &[&Brep],
    seams: &[Seam],
    gap: Length,
    want: impl Into<Wanted>,
    cx: &mut Cx<'_>,
) -> Result<Stitched, StitchError> {
    let g = gap.mm();
    let gap = (g.is_finite() && g > 0.0).then_some(g);
    let want = want.into();
    cx.own_budget(|budget, cx| stitched_on(sheets, want, (gap, Some(seams)), budget, cx))
        .map(|(s, _)| s)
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
    want: Wanted,
    gap: Option<f64>,
    cx: &mut Cx<'_>,
) -> Result<(Stitched, EdgeNames), StitchError> {
    cx.own_budget(|budget, cx| stitched_on(sheets, want, (gap, None), budget, cx))
}

/// [`stitched`] on `budget`, along the seams given alone where they are ([`stitch_along`]).
///
/// Where the sheets are those of two or more closed bodies that stand flush against each other
/// (issue #3701), the edge stage reads which sheets make each, before anything is joined, and each
/// body's are then stitched by themselves. What that refuses is the answer of [`Want::Solid`].
/// [`Want::Closed`] has the stitch of all the sheets together by then, its edges open there: it is
/// the answer where the bodies are refused, and names what refused them ([`StitchReport::flush`]).
fn stitched_on(
    sheets: &[&Brep],
    want: Wanted,
    along: (Option<f64>, Option<&[Seam]>),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Stitched, EdgeNames), StitchError> {
    let mark = cx.scratch.owed_mark();
    let (flush, open) = match stitched_by(sheets, want, along, Bodies::Ask, budget, cx)? {
        Made::Stitched(s) => return Ok(*s),
        Made::Bodies(flush, open) => (flush, open),
    };
    // what the reading noted and no body took is of no result
    drop(cx.scratch.take_owed(mark));
    let known = Bodies::Known(&flush);
    // a file's bodies keep their hollows on a wall here too
    let each = match want.want {
        Want::AsSaved => Want::AsSaved,
        _ => Want::Solid,
    };
    let refused = match stitched_by(sheets, each.into(), along, known, budget, cx) {
        Ok(Made::Stitched(s)) => return Ok(*s),
        Ok(Made::Bodies(..)) => return Err(StitchError::Defect(StitchDefect::Draft)),
        // a budget or a stop says nothing of the bodies, and a failure of ours is told
        Err(
            e @ (StitchError::Exhausted { .. } | StitchError::Cancelled | StitchError::Defect(_)),
        ) => return Err(e),
        Err(e) => e,
    };
    match open {
        Some(mut s) => {
            drop(cx.scratch.take_owed(mark));
            s.0.report.flush = Some(Box::new(refused));
            s.0.done.report.work = budget.used();
            Ok(*s)
        }
        None => Err(refused),
    }
}

/// What [`stitched_by`] is told of the bodies the sheets make.
#[derive(Clone, Copy)]
enum Bodies<'a> {
    /// Nothing: it reads them where a line needs it ([`Made::Bodies`]).
    Ask,
    /// The bodies read: only sheets of one are joined.
    Known(&'a Flush),
}

/// What [`stitched_by`] made.
enum Made {
    Stitched(Box<(Stitched, EdgeNames)>),
    /// The bodies read, and for [`Want::Closed`] the stitch of all the sheets together, where it
    /// is not refused. [`Want::Solid`] would refuse that one for its open edges: it is not made.
    Bodies(Flush, Option<Box<(Stitched, EdgeNames)>>),
}

/// One pass of [`stitched_on`].
fn stitched_by(
    sheets: &[&Brep],
    want: Wanted,
    along: (Option<f64>, Option<&[Seam]>),
    bodies: Bodies<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Made, StitchError> {
    let mut flush = None;
    let made = pass(sheets, want, along, (bodies, &mut flush), budget, cx);
    let Some(flush) = flush else {
        return made.and_then(|s| {
            s.map(Made::Stitched)
                .ok_or(StitchError::Defect(StitchDefect::Draft))
        });
    };
    match made {
        Ok(s) => Ok(Made::Bodies(flush, s)),
        Err(
            e @ (StitchError::Exhausted { .. } | StitchError::Cancelled | StitchError::Defect(_)),
        ) => Err(e),
        // The bodies by themselves may do what all the sheets together do not.
        Err(_) => Ok(Made::Bodies(flush, None)),
    }
}

/// [`stitched_by`]'s stitch, with the bodies it read put in `read`; `None` where they are read and
/// [`Want::Solid`] is asked for.
fn pass(
    sheets: &[&Brep],
    Wanted { want, one_sided }: Wanted,
    (gap, seams): (Option<f64>, Option<&[Seam]>),
    (bodies, read): (Bodies<'_>, &mut Option<Flush>),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Box<(Stitched, EdgeNames)>>, StitchError> {
    let as_saved = want == Want::AsSaved;
    let want = if as_saved { Want::Solid } else { want };
    let res = cx.doc.resolution();
    let n = same_document(sheets, cx)?;
    // A solid has no one-sided set of faces: one is refused, whatever was asked.
    let one_sided = match want {
        Want::Solid => OneSided::AsBefore,
        _ => one_sided,
    };
    // Whether every sheet is a sheet: only then can the result be oriented. A sheet that came
    // in closed (a union of sheets) has a void region inside and no material: it is one too,
    // read below as the sheet it is.
    let mut sheets_only = true;
    let mut shut: Vec<bool> = vec![false; sheets.len()];
    // Whether a sheet is among them, or a solid with an open edge.
    let mut a_sheet = false;
    // The first operand that is a solid: a sheet closes a space with it (row PF6547), or by
    // itself beside it (row PF11389).
    let mut given: Option<Operand> = None;
    let mut given_rims = Vec::new();
    if want != Want::Sheets {
        for s in sheets {
            given_rims.push(crate::orient::rims(s, budget, cx.stop)?);
        }
        for ((i, s), shut) in (0..n).zip(sheets).zip(&mut shut) {
            let apart = s.regions().any(|r| !r.is_outside())
                || s.faces().any(|f| {
                    let [front, back] = f.record().sides;
                    front != back
                });
            // one with a wire or a lone vertex is not read so: its piece would lose them
            *shut = apart
                && !s.regions().any(scx_brep::Region::is_solid)
                && s.shells()
                    .all(|x| x.record().wires.is_empty() && x.record().lone_vertices.is_empty());
            let solid = apart && !*shut;
            if solid {
                given.get_or_insert_with(|| Operand::from_raw(i));
            }
            sheets_only &= !solid;
            a_sheet |= if solid {
                !crate::single::open_edges(s).is_empty()
            } else {
                s.faces().next().is_some()
            };
        }
    }
    // No sheet, closed or with an edge to join: nothing is made solid beside the solid.
    if want == Want::Solid
        && !a_sheet
        && let Some(operand) = given
    {
        return Err(StitchError::Unsupported(StitchUnsupported::SolidOperand {
            operand,
        }));
    }
    // The notes this stitch makes (the sampled side of a closed sheet, PF3500) go on its result.
    let mark = cx.scratch.owed_mark();
    let zone = res.zone().mm();
    // Lamina slivers out of each sheet first (the pin's `remove_laminar_slivers`): sheet 0's
    // removal is composed into the result's changes, the others' faces are never copied.
    let mut removed = Vec::new();
    let mut cleaned: Vec<Option<Brep>> = Vec::with_capacity(sheets.len());
    let mut first_changes = None;
    for (i, s) in (0..n).zip(sheets) {
        let operand = Operand::from_raw(i);
        let found = slivers(s, operand, zone, budget, cx.stop)?;
        if found.is_empty() {
            cleaned.push(None);
            continue;
        }
        let (body, changes) = without(s, &found, *cx.doc).map_err(|e| e.of_sheet(operand))?;
        if i == 0 {
            first_changes = Some(changes);
        }
        removed.extend(found.into_iter().map(|f| (operand, f)));
        cleaned.push(Some(body));
    }
    // A sheet given closed, its void sides in two shells, is the sheet the orientation fills:
    // each connected set of its faces in one shell of the outside, as the sew reads one
    // ([`crate::single::piece`], the pin's `fill_closed_shell`, #31037).
    for ((i, (c, s)), _) in (0..n)
        .zip(cleaned.iter_mut().zip(sheets))
        .zip(&shut)
        .filter(|(_, shut)| **shut)
    {
        let body = c.as_ref().unwrap_or(s);
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        if !faces.is_empty() {
            // a body of its own, so its first piece: it keeps its ids and its features
            let (sheet, _) = crate::single::piece(body, &faces, true, true, &mut |_| Ok(()), cx)
                .map_err(|e| e.of_sheet(Operand::from_raw(i)))?;
            *c = Some(sheet);
        }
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
        return Ok(Some(Box::new((
            Stitched {
                done: Done::new(body, changes, Report::empty(budget.used())),
                report: StitchReport {
                    identified: Vec::new(),
                    split: Vec::new(),
                    joined: Vec::new(),
                    left: Vec::new(),
                    removed,
                    inside: Vec::new(),
                    one_sided: Vec::new(),
                    flush: None,
                },
            },
            BTreeMap::new(),
        ))));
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
    // Sheets of two bodies share no vertex.
    let one_body = |items: &[Item], &(i, j): &(usize, usize)| match bodies {
        Bodies::Known(flush) => {
            let body = |k: usize| items.get(k).and_then(|it| flush.of.get(it.operand.index()));
            body(i) == body(j)
        }
        Bodies::Ask => true,
    };
    let mut found = pairs(&items, budget, cx.stop)?;
    found.retain(|p| one_body(&items, p));
    // Each sheet with a pair of its own is sewn by its own pass first (the 12-06 PF1467
    // ruling): sheet 0's pass is composed into the result's changes like its slivers. The
    // pairs are found once; only a sheet's own pass makes them be found again.
    let (within, seams) = match seams {
        Some(all) => {
            let (own, between): (Vec<Seam>, Vec<Seam>) =
                all.iter().partition(|s| s.sheets[0] == s.sheets[1]);
            (own, Some(between))
        }
        None => (Vec::new(), None),
    };
    let seams = seams.as_deref();
    let mut own_sheets: BTreeSet<Operand> = found
        .iter()
        .filter(|&&(i, j)| same_sheet(&items, i, j))
        .filter(|&&(i, j)| seams.is_none() || short_ends(sheets, &items, i, j))
        .filter_map(|&(i, _)| items.get(i).map(|it| it.operand))
        .collect();
    own_sheets.extend(
        (0..n)
            .map(Operand::from_raw)
            .filter(|o| within.iter().any(|s| s.sheets[0] == o.index())),
    );
    let mut sewn_own: Vec<Option<Own>> = Vec::with_capacity(sheets.len());
    for (i, s) in (0..n).zip(sheets) {
        let operand = Operand::from_raw(i);
        if !own_sheets.contains(&operand) {
            sewn_own.push(None);
            continue;
        }
        let along: Vec<Seam> = within
            .iter()
            .filter(|m| m.sheets[0] == operand.index())
            .map(|m| Seam {
                sheets: [0, 0],
                edges: m.edges,
            })
            .collect();
        let own = crate::own::own(
            s,
            operand,
            (gap, seams.map(|_| along.as_slice())),
            one_sided,
            zone,
            *cx.doc,
            cx.settings.proofs,
            budget,
            cx.stop,
        )?;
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
        if seams.is_none() {
            found = pairs(&items, budget, cx.stop)?;
            found.retain(|p| one_body(&items, p));
        }
    }
    let mut ix = Index {
        items: &items,
        start: &start,
        group_of: Vec::new(),
    };
    let mut met = None;
    if let Some(seams) = seams {
        let on = (&ix, gap, zone, cx.settings.proofs);
        let (mut tested, crowded) = met_seams(sheets, seams, on, budget, cx.stop)?;
        if crowded {
            // Which of them join is read before a vertex is merged, on a draft of the sheets
            // side by side.
            ix.group_of = vec![None; items.len()];
            let mut b = Build::new(sheets, &ix, &[], first, cx.settings.proofs);
            (b.gap, b.seams) = (gap, Some(tested.as_slice()));
            b.vertices(budget, cx.stop)?;
            b.copy(budget, cx.stop)?;
            let joins = b.seams_joined(zone, *cx.doc, budget, cx.stop)?;
            set_joined(&mut tested, &joins);
        }
        found = joined_ends(&tested);
        met = Some(tested);
    } else if let Some(gap) = gap {
        match_ends_at_limit(sheets, &ix, &mut found, gap, budget, cx.stop)?;
    }
    // Made once, and again only where a joint is to stay open so that no ring closes one-sided.
    let parted = |i: usize| matches!(sewn_own.get(i), Some(Some(own)) if own.parted);
    let mut apart = Apart::given(&ix, sheets, &found, parted, budget, cx.stop)?;
    let (mut groups, mut ix);
    let (mut b, edges, mut warnings, mut raised, mut identified) = loop {
        groups = identify_pairs(&items, &apart.of(&found), cx.stop)?;
        ix = Index {
            items: &items,
            start: &start,
            group_of: group_of(items.len(), &groups),
        };
        let mut b = Build::new(sheets, &ix, &groups, first, cx.settings.proofs);
        (b.gap, b.seams) = (gap, met.as_deref());
        b.given_rims.clone_from(&given_rims);
        b.ask_bodies = (matches!(bodies, Bodies::Ask)
            && want != Want::Sheets
            && sheets_only
            && seams.is_none())
        .then_some(want);
        if let Bodies::Known(flush) = bodies {
            b.bodies_of = Some(flush);
        }
        b.on_wall = as_saved.then(Vec::new);
        b.one_sided = one_sided;
        b.apart = apart.clone();
        b.vertices(budget, cx.stop)?;
        let (mut warnings, mut raised, identified) = b.accuracy(zone, budget, cx.stop)?;
        b.copy(budget, cx.stop)?;
        let edges = b.edges(zone, *cx.doc, budget, cx.stop, &mut warnings, &mut raised);
        // Of a stitch made again, the last one's bodies count: a ring that closes one-sided is of
        // no solid, so with one there are none to tell apart.
        *read = b.bodies.take();
        let edges = edges.map_err(|e| b.of_sheets(e, budget, cx.stop))?;
        if read.is_some() && want == Want::Solid {
            return Ok(None);
        }
        if edges.again.is_empty() {
            break (b, edges, warnings, raised, identified);
        }
        drop(b);
        if let Some(met) = &mut met {
            keep_open(met, &edges.again);
            found = joined_ends(met);
        }
        apart.add(edges.again);
    };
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
                (zone, budget, cx.stop),
            )?;
        }
    }
    identified.sort_by_key(|x| x.vertex);
    joined.sort_by_key(|x| x.edge);
    let mut split = edges.split;
    // The spaces the sheets close off with a solid, made material (the pin's
    // `close_onto_shared_edges`): on a copy, so the draft stands where there is none.
    let mut inside = Vec::new();
    if want != Want::Sheets
        && let Some(operand) = given
    {
        // a loose piece is no part of a solid, wherever the spaces lie
        if want == Want::Solid {
            b.nothing_loose()?;
        }
        let filled = match b.fill(cx, budget)? {
            Fill::Made(draft, gone) => {
                b.draft = *draft;
                inside.extend(gone.into_iter().map(|f| b.name_face(f)));
                inside.sort_unstable();
                // What the faces took with them is in no report.
                identified.retain(|x| b.draft.vertex(x.vertex).is_some());
                split.retain(|x| {
                    b.draft.edge(x.edge).is_some() && b.draft.vertex(x.vertex).is_some()
                });
                left.retain(|x| b.draft.edge(x.edge()).is_some());
                let live = |e: Entity| match e {
                    Entity::Edge(e) => b.draft.edge(e).is_some(),
                    Entity::Vertex(v) => b.draft.vertex(v).is_some(),
                    Entity::Face(f) => b.draft.face(f).is_some(),
                    _ => true,
                };
                warnings.retain(|w| live(w.entity));
                raised.retain(|r| live(r.entity));
                let (kept, dropped): (Vec<_>, Vec<_>) = joined
                    .into_iter()
                    .partition(|j| b.draft.edge(j.edge).is_some());
                joined = kept;
                // a dropped edge's decisions are owed on the body
                b.marks.extend(dropped.into_iter().flat_map(|j| j.marks));
                true
            }
            Fill::Nothing(Some(why)) if want == Want::Solid => return Err(why),
            Fill::Nothing(_) => false,
        };
        // The sheets that close on their own beside the solid (row PF11389).
        let filled = b.fill_beside(&left, cx, budget)? || filled;
        if want == Want::Solid {
            b.solids_only(&left, budget, cx.stop)?;
            if !filled {
                return Err(StitchError::Unsupported(StitchUnsupported::SolidOperand {
                    operand,
                }));
            }
        }
    } else if want == Want::EachClosed
        && !(left.is_empty()
            && b.closed()
            && !(one_sided == OneSided::Sew && b.is_one_sided(budget, cx.stop)?))
    {
        // The sheets that close on their own beside those that stay open.
        b.fill_beside(&left, cx, budget)?;
    }
    // A joined pair's sampled test and gap (`Owed::JoinMatch`, `Owed::JoinedGap`) are owed
    // on its edge, a sampled test that joined nothing on the body.
    for j in &joined {
        for &m in &j.marks {
            cx.settle_mark(m, Some(Entity::Edge(j.edge)));
        }
    }
    let own_marks = sewn_own
        .iter()
        .flatten()
        .flat_map(|o| o.marks.iter().copied());
    for m in own_marks.chain(b.marks.iter().copied()).collect::<Vec<_>>() {
        cx.settle_mark(m, None);
    }
    let edges = Edges {
        split,
        joined,
        left,
        again: Apart::default(),
    };
    let orient = match want {
        Want::Solid => given.is_none(),
        Want::Closed | Want::EachClosed => {
            sheets_only
                && edges.left.is_empty()
                && b.closed()
                // (as a solid it would be refused, and it was asked for)
                && !(one_sided == OneSided::Sew && b.is_one_sided(budget, cx.stop)?)
        }
        _ => false,
    };
    let (mut body, changes) = if orient {
        let made = b.solid(&edges.left, cx, budget);
        made.map_err(|e| b.of_sheets(e, budget, cx.stop))?
    } else {
        b.face_one_way(*cx.doc, budget, cx.stop)?;
        std::mem::replace(&mut b.draft, Draft::new())
            .finish(cx.doc)
            .map_err(|u| {
                let e = StitchError::Defect(StitchDefect::Finish(Box::new(u.cause)));
                b.of_sheets(e, budget, cx.stop)
            })?
    };
    warnings.extend(b.on_wall.iter().flatten().map(|&[own, wall]| Warning {
        entity: Entity::Face(own),
        kind: WarningKind::HollowOnWall { wall },
    }));
    let changes = match first_changes {
        Some(c) => c.then(changes, &body, |o| o),
        None => changes,
    };
    if let Some(owed) = record_owed(&mut body, cx.scratch, mark) {
        warnings.extend(owed);
        warnings.extend(decided_warnings(&body));
        warnings.sort();
        warnings.dedup();
    }
    Ok(Some(Box::new((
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
                inside,
                one_sided: std::mem::take(&mut b.one_sided_sets),
                flush: None,
            },
        },
        std::mem::take(&mut b.edge_name),
    ))))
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

/// Whether items `i` and `j` of one sheet are the two ends of one of its edges.
pub(crate) fn short_ends(sheets: &[&Brep], items: &[Item], i: usize, j: usize) -> bool {
    let (Some(a), Some(b)) = (items.get(i), items.get(j)) else {
        return false;
    };
    sheets
        .get(a.operand.index())
        .and_then(|s| s.vertex(a.vertex))
        .is_some_and(|v| v.edges().any(|e| e.ends().contains(&b.vertex)))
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
    let mut b = Build::new(bodies, &ix, &[], first, cx.settings.proofs);
    b.vertices(&mut budget, cx.stop)?;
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
    /// Whether items `i` and `j` lie within coincidence of each other.
    pub(crate) fn coincide(&self, i: usize, j: usize) -> bool {
        matches!((self.items.get(i), self.items.get(j)), (Some(a), Some(b))
            if a.point.distance(b.point) <= coincidence(a, b))
    }

    /// The item of sheet `i`'s vertex `v`.
    pub(crate) fn item(&self, i: usize, v: VertexId) -> Option<usize> {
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
    /// The sheet edges that were cut, each with its pieces.
    pub(crate) cut_edges: BTreeMap<(Operand, EdgeId), CutEdge>,
    /// Each copied face's sheet face; sheet 0's faces keep their ids and are not listed.
    pub(crate) face_name: BTreeMap<FaceId, (Operand, FaceId)>,
    /// Each copied sheet's regions' draft regions; sheet 0's keep their ids and are not listed.
    pub(crate) region_at: BTreeMap<(usize, RegionId), RegionId>,
    /// By sheet, the faces with an open edge as it was given, for one with material
    /// ([`crate::orient::rims`]).
    pub(crate) given_rims: Vec<Option<BTreeSet<FaceId>>>,
    /// The gap a sew within a gap widens open edges and their vertices to (mm).
    pub(crate) gap: Option<f64>,
    /// The seams alone to be joined, tested ([`stitch_along`]); `None` where any edges of two
    /// sheets that lie within coincidence are.
    pub(crate) seams: Option<&'a [Met]>,
    /// A sheet's own pass ([`crate::own`]): one sheet, whose groups are its own vertices,
    /// merged in place, and whose own open edges are joined; nothing is cut.
    pub(crate) own: bool,
    /// What is wanted, where the edge stage reads the sheets of each body where bodies stand flush
    /// against each other (`edges/bodies.rs`), and what it read.
    pub(crate) ask_bodies: Option<Want>,
    pub(crate) bodies: Option<Flush>,
    /// The bodies, where they were read before: only sheets of one are joined.
    pub(crate) bodies_of: Option<&'a Flush>,
    /// The operation's proofs: which arm of a joined pair's reported gap runs
    /// ([`Owed::JoinedGap`](scx_num::cert::Owed::JoinedGap)) and of whether a curved pair
    /// is joined ([`Owed::JoinMatch`](scx_num::cert::Owed::JoinMatch)).
    pub(crate) proofs: Proofs,
    /// The marks of sampled join tests that joined no pair: the body owes them.
    pub(crate) marks: Vec<Mark>,
    /// What is done where the joints would close a one-sided ring.
    pub(crate) one_sided: OneSided,
    /// What stays apart so that none closes one ([`OneSided::LeaveOpen`]).
    pub(crate) apart: Apart,
    /// The one-sided sets of faces of the result ([`OneSided::Sew`]).
    pub(crate) one_sided_sets: Vec<Vec<FaceId>>,
    /// Where a hollow that touches the wall it lies in is kept ([`Want::AsSaved`]), a face of each
    /// such hollow and the wall's face it touches; `None` where one is refused.
    pub(crate) on_wall: Option<Vec<[FaceId; 2]>>,
}

/// What [`Build::accuracy`] gives: the warnings, the raises and the report's entries.
type Accounts = (Vec<Warning>, Vec<Raise>, Vec<Identified>);

impl<'a> Build<'a> {
    /// The start of a stitch of `sheets`, `first` the first of them: nothing made, no gap and
    /// no seams given.
    fn new(
        sheets: &'a [&'a Brep],
        ix: &'a Index<'a>,
        groups: &'a [Group],
        first: &Brep,
        proofs: Proofs,
    ) -> Self {
        Self {
            sheets,
            ix,
            groups,
            draft: first.edit(),
            at: vec![None; ix.items.len()],
            group_at: vec![None; groups.len()],
            edge_at: vec![BTreeMap::new(); sheets.len()],
            edge_name: BTreeMap::new(),
            cut_edges: BTreeMap::new(),
            face_name: BTreeMap::new(),
            region_at: BTreeMap::new(),
            given_rims: Vec::new(),
            gap: None,
            seams: None,
            own: false,
            ask_bodies: None,
            bodies: None,
            bodies_of: None,
            proofs,
            marks: Vec::new(),
            one_sided: OneSided::AsBefore,
            apart: Apart::default(),
            one_sided_sets: Vec::new(),
            on_wall: None,
        }
    }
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
    pub(crate) fn vertices(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), StitchError> {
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
                self.fold(group, v0, budget, stop)?;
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
    fn fold(
        &mut self,
        group: &Group,
        v0: VertexId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StitchError> {
        let mut gone = Vec::new();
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
            gone.push(w);
        }
        merge(&mut self.draft, &gone, v0, budget, stop)?;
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
                need = need.max(self.moved(it, p, budget, stop)?);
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
                let after = Recorded::measured(Length::from_mm(need)).map(Arc::new);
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
                scx_brep::op::rewrite(
                    &mut self
                        .draft
                        .vertex_mut(v)
                        .ok_or(StitchError::Defect(StitchDefect::Draft))?
                        .accuracy,
                    after,
                );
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

    /// How far from `p` the merge moves the ends of `it`'s edges and pcurves ([`ends_off`]).
    fn moved(
        &self,
        it: Item,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, StitchError> {
        let vertex = self
            .sheet(it.operand.index())?
            .vertex(it.vertex)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        ends_off(vertex, p, budget, stop)
    }

    /// Every other sheet's regions, edges, shells and faces, copied in that order with its
    /// ids mapped; each edge, face and vertex derived from its operand's.
    fn copy(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), StitchError> {
        let sheets = self.sheets;
        for (i, s) in sheets.iter().enumerate().skip(1) {
            stop.check()?;
            // Sheet 0's features left out come with its draft; the others' are copied in
            // with their faces (PF2821).
            self.draft.carry(s);
            let operand = Operand::from_raw(i as u32);
            let mut regions: BTreeMap<RegionId, RegionId> = BTreeMap::new();
            regions.insert(RegionId::OUTSIDE, RegionId::OUTSIDE);
            for r in s.regions().filter(|r| !r.is_outside()) {
                let x = self.draft.add_region(r.is_solid()).map_err(too_large)?;
                regions.insert(r.id(), x);
                self.region_at.insert((i, r.id()), x);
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

/// How far from `p` the edges and pcurves of `vertex` end at it: each edge curve's end there,
/// and each use's surface point there. A vertex at `p` that takes its edges on must reach it.
///
/// # Errors
///
/// [`StitchError::Exhausted`] past `budget`, a unit for each edge and each use of one, and
/// [`StitchError::Cancelled`] once `stop` is set: both are asked before each is read, however many the
/// vertex has.
pub fn ends_off(
    vertex: scx_brep::Vertex<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, StitchError> {
    ends_off_paid(vertex, p, &mut paying(budget, stop))
}

/// What takes the pay for the next steps of a walk: the caller's balance, and a look at its stop.
type Pay<'p> = dyn FnMut(u64) -> Result<(), StitchError> + 'p;

/// `budget` charged, then a look at `stop`.
fn paying<'p>(
    budget: &'p mut Budget,
    stop: &'p Stop,
) -> impl FnMut(u64) -> Result<(), StitchError> + 'p {
    move |units| {
        budget.charge(units)?;
        stop.check()?;
        Ok(())
    }
}

/// [`ends_off`] by `pay`.
// perf: a unit an edge at the vertex and one for each use of it
fn ends_off_paid(
    vertex: scx_brep::Vertex<'_>,
    p: Point3,
    pay: &mut Pay<'_>,
) -> Result<f64, StitchError> {
    let mut far: f64 = 0.0;
    for e in vertex.edges() {
        pay(UNIT)?;
        let g = e.geometry();
        // A pcurve runs over the edge's interval min to max, whatever its use's sense:
        // its min end is at `ends[0]`, its max end at `ends[1]`.
        let at = g.ends.map(|v| v == vertex.id());
        if let EdgeShape::Curve { curve, interval } = &g.shape {
            for (hit, t) in at.into_iter().zip([interval.min(), interval.max()]) {
                if hit {
                    far = far.max(curve.point(t).distance(p));
                }
            }
        }
        for u in e.uses() {
            pay(UNIT)?;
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

/// Merges the vertices `gone` into `v0`: a unit for each, and for each run of a crossing read there.
pub(crate) fn merge(
    draft: &mut Draft,
    gone: &[VertexId],
    v0: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), StitchError> {
    let merged = draft.merge_vertices(gone, v0, &mut || {
        stop.check()?;
        budget.charge(1)?;
        Ok::<(), StitchError>(())
    })?;
    merged.ok_or(StitchError::Defect(StitchDefect::Draft))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_testkit::bodies::{Kind, generate};

    /// A failure of the sheets put together is told at a sheet's own entity: of any face, edge or
    /// vertex of the draft, the poles' edges too, the sheet named has it, and it is the same one. What
    /// no sheet has is not told as if one had.
    #[test]
    fn a_failure_of_the_result_is_told_at_an_entity_of_a_sheet() {
        let made = |kind, n| {
            let draft = generate(kind, 0, n).unwrap().draft;
            draft.finish(&Document::default()).unwrap().0
        };
        let bodies = [
            made(Kind::QuadSheet, 1),
            made(Kind::Sphere, 2),
            made(Kind::Sphere, 3),
        ];
        let sheets: Vec<&Brep> = bodies.iter().collect();
        let (mut items, mut start) = (Vec::new(), Vec::new());
        for (i, s) in (0..).zip(&sheets) {
            start.push(items.len());
            items.extend(sheet_items(s, Operand::from_raw(i), None, 1e-5));
        }
        start.push(items.len());
        let ix = Index {
            group_of: vec![None; items.len()],
            items: &items,
            start: &start,
        };
        let mut b = Build::new(&sheets, &ix, &[], sheets[0], Proofs::Prove);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        b.vertices(&mut budget, &stop).unwrap();
        b.copy(&mut budget, &stop).unwrap();

        let told =
            |at: Entity| {
                let cause =
                    match at {
                        Entity::Edge(edge) => scx_brep::FinishCause::MissingCurve { edge },
                        Entity::Face(face) => scx_brep::FinishCause::Structure(
                            scx_brep::StructureCause::FaceWithoutLoop { face },
                        ),
                        Entity::Vertex(vertex) => scx_brep::FinishCause::Structure(
                            scx_brep::StructureCause::LooseVertex { vertex },
                        ),
                        _ => unreachable!(),
                    };
                let e = StitchError::Defect(StitchDefect::Finish(Box::new(cause)));
                b.of_sheets(e, &mut Budget::unlimited(), &Stop::new())
            };
        let named = |at: Entity| match told(at) {
            StitchError::Defect(StitchDefect::Joined { operand, at, .. }) => {
                (sheets[operand.index()], at)
            }
            e => panic!("{at:?}: {e:?}"),
        };
        let mut poles = 0;
        for e in b.draft.edges() {
            let (sheet, Entity::Edge(at)) = named(Entity::Edge(e.id())) else {
                panic!("an edge")
            };
            let of = sheet.edge(at).unwrap();
            assert_eq!(Some(&of.geometry().shape), e.shape());
            assert_eq!(of.start().point(), e.start().unwrap().point());
            poles += usize::from(e.shape() == Some(&EdgeShape::Collapsed));
        }
        assert!(poles > 2, "the spheres' poles");
        for f in b.draft.faces() {
            let (sheet, Entity::Face(at)) = named(Entity::Face(f.id())) else {
                panic!("a face")
            };
            assert_eq!(sheet.face(at).unwrap().surface(), f.surface());
        }
        for v in b.draft.vertices() {
            let (sheet, Entity::Vertex(at)) = named(Entity::Vertex(v.id())) else {
                panic!("a vertex")
            };
            assert_eq!(sheet.vertex(at).unwrap().point(), v.point());
        }
        for at in [
            Entity::Face(FaceId::from_raw(9_999)),
            Entity::Edge(EdgeId::from_raw(9_999)),
            Entity::Vertex(VertexId::from_raw(9_999)),
        ] {
            let e = told(at);
            assert!(
                matches!(e, StitchError::Defect(StitchDefect::Finish(_))),
                "{e:?}"
            );
        }
    }

    /// The pole of a sphere of many lunes holds an edge for each side of each, used by both its faces, and
    /// one of no length for each lune, which starts and ends there. Every edge and every use is paid for
    /// before it is read: a short grant and a stop part of the way round end the walk at the next of them.
    #[test]
    fn a_vertex_of_many_edges_is_paid_for_and_can_be_left_half_read() {
        let lunes = 300;
        let draft = generate(Kind::Sphere, 0, lunes).unwrap().draft;
        let body = draft.finish(&Document::default()).unwrap().0;
        let pole = body.vertices().max_by_key(|v| v.edges().count()).unwrap();
        let (edges, uses) = pole
            .edges()
            .fold((0, 0), |(e, u), edge| (e + 1, u + edge.uses().len()));
        assert!(edges >= 2 * lunes && uses >= 3 * lunes, "{edges} {uses}");
        let off = pole.point() + scx_num::vector3d::Vec3::new(0.0, 0.0, 0.25);
        let ask = |limit: u64, after: usize| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut asked = 0;
            let mut pay = paying(&mut budget, &stop);
            let far = ends_off_paid(pole, off, &mut |units| {
                asked += 1;
                pay(units)?;
                if asked == after {
                    stop.set();
                }
                Ok(())
            });
            drop(pay);
            (far, budget.used(), asked)
        };
        let (far, whole, _) = ask(u64::MAX, usize::MAX);
        assert!((far.unwrap() - 0.25).abs() < 1e-9);
        assert_eq!(whole, (edges + uses) as u64);
        for limit in [0, 1, whole / 2, whole - 1] {
            let (far, used, _) = ask(limit, usize::MAX);
            assert_eq!(far, Err(StitchError::Exhausted { limit }));
            assert_eq!(used, limit + 1);
        }
        assert!(ask(whole, usize::MAX).0.is_ok());
        let paid = edges + uses;
        for after in [1, 2, paid / 2, paid - 1] {
            let (far, _, asked) = ask(u64::MAX, after);
            assert_eq!((far, asked), (Err(StitchError::Cancelled), after + 1));
        }
    }
}
