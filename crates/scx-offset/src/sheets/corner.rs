// Written for solidcorex. Apache-2.0.
//! Sharp edges two offset faces share, with the offsets brought to meet there
//! ([`SheetCorners::Extended`]; the pin's joined sheet offset, solidcraft#32027).
//!
//! Each face is first moved on its own, as [`offset_sheets`](super::offset_sheets) does. Across a
//! sharp edge the two images of the edge then lie apart. Each is moved, along its own face's offset
//! surface, onto the other's ([`mate_sheet_edges`]): that is the section of the two offsets, and
//! the edges beside it run on along their own curves, or are cut back on them, to where they
//! cross it. The two are then one curve, which the stitch joins as it joins a smooth edge's.
//!
//! The two needn't end at the same places: a floor and a wall that meet along a slanted line slide
//! along it by different lengths. Each is then cut where the other ends, the part both have is
//! joined, and what one has past it stays an edge of that face alone (solidcraft#37149).
//!
//! A closed rim is one edge on each, begun where a seam lies on one and somewhere else on the other: it
//! is begun anew, or cut, so that both begin at one place (`closed_cuts`).
//!
//! A ball's rim may pass over the ball's poles as it moves: its two sides are cut to match as a whole
//! (`rims`). A ball cut by two planes that cross on it is joined too, but refused where a pole then
//! comes into the round face or leaves it.
//!
//! A face on a spline that is a plane, cylinder or cone is read as that surface first, so a copy is
//! joined as what it copies. A ball cut flat isn't read so from its copy yet, and is refused by its
//! edge there.
//! A wall that is no such surface isn't joined to a flat face yet, nor at more than one edge.

use std::collections::{BTreeMap, BTreeSet};

use core::fmt;

use scx_brep::op::{Became, Cx, Done, Event, Raise, Report, Warning};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Located, Locus, Operand};
use scx_check::{CheckError, Finding};
use scx_curve::{Curve, Inversion};
use scx_local::{Extended, LocalError, mate_sheet_edges};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_stitch::Seam;
use scx_surface::Surface;

use super::{DefectCause, OffsetSheetsError, SheetFace, absent};
use crate::faces::FaceOffset;
use crate::join::left_open;

mod rims;

/// What becomes of a sharp edge between two faces offset together
/// ([`offset_sheets_with`](super::offset_sheets_with)).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum SheetCorners {
    /// Each face moves on its own, so its offsets come apart there.
    #[default]
    Apart,
    /// Each offset is extended until it meets the other's, or cut back where they cross, and the
    /// two share the edges where they meet: one for each the faces shared, or more or fewer where a
    /// closed rim or a ball's is cut anew ([`offset_sheets_with`](super::offset_sheets_with)).
    Extended,
}

/// Why two offsets don't meet at the edge their faces share ([`OffsetSheetsError::Corner`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum NotJoined {
    /// Three or more asked faces share the edge.
    SharedByMore,
    /// The two faces of a sheet face different ways across the edge, so they move apart to
    /// opposite sides.
    FacingApart,
    /// One offset can't be extended or cut back to the other's surface.
    Mate(LocalError),
    /// Each reaches the other's surface, but at places that have no part in common.
    Edges,
    /// The edge has the same face on both sides (a crease along a seam), and the face's two sides come
    /// apart there.
    SameFace,
}

impl NotJoined {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::SharedByMore | Self::FacingApart | Self::Edges | Self::SameFace => {
                ErrorKind::Refused
            }
            Self::Mate(e) => e.kind(),
        }
    }
}

impl fmt::Display for NotJoined {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SharedByMore => f.write_str("more than two of the faces share it"),
            Self::FacingApart => f.write_str("the faces face different ways there"),
            Self::Mate(e) => write!(f, "one doesn't reach the other: {e}"),
            Self::Edges => f.write_str("they reach each other's surface, but at different places"),
            Self::SameFace => f.write_str("it is a crease of one face, on both sides of it"),
        }
    }
}

impl std::error::Error for NotJoined {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Mate(e) => Some(e),
            _ => None,
        }
    }
}

/// The places a cause names are the moved sheets' own, which the caller never sees:
/// [`OffsetSheetsError::Corner`] names the body's edge and faces.
impl Located for NotJoined {
    fn loci(&self) -> Vec<Locus> {
        Vec::new()
    }
}

/// A sharp edge of the body, with the two sheets brought to meet there.
#[derive(Clone)]
pub(super) struct Met {
    edge: EdgeId,
    sheets: [usize; 2],
    faces: [FaceId; 2],
}

/// What [`meet`] brought together.
#[derive(Default)]
pub(super) struct Meetings {
    /// Every edge that is to be one edge of the result, with the middle of the part its sheets share.
    pub(super) met: Vec<(Met, Point3)>,
    /// The pairs `images` doesn't name: the second pieces of closed edges cut in two, and those of
    /// the balls' rims.
    pub(super) halves: Vec<Seam>,
    /// What the mating of each sheet said, in the order of the sheets, told of the sheet as it is
    /// stitched.
    pub(super) said: Vec<Said>,
}

/// What the mating of a sheet said, with the sheet's place.
pub(super) type Said = (usize, Report<Extended>);

/// The phase told before each sheet's edges are moved.
const MATE: &str = "offset sheets: mate";
/// The phase told before each stitch of the joined sheets.
pub(super) const STITCH: &str = "offset sheets: stitch";

/// `body` as its faces are read to be joined: one on a net that is read as a plane, cylinder, cone or
/// sphere is that surface, every id kept, so that a spline copy is joined as the face it copies. `None` where it
/// stays as given: nothing is to be joined, no net is such a surface, or geometry isn't to be promoted.
pub(super) fn read_as(
    body: &Brep,
    corners: SheetCorners,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, OffsetSheetsError> {
    // (a body of another resolution is refused where the offsets are stitched)
    if corners == SheetCorners::Apart || !cx.promotes() || body.resolution() != cx.doc.resolution()
    {
        return Ok(None);
    }
    scx_boolean::with_analytics(body, cx.doc, cx.settings.proofs, budget, cx.stop).map_err(|e| {
        unfinished(e.kind(), budget.limit()).unwrap_or_else(|| defect(DefectCause::Absent))
    })
}

/// Brings the sheets of each sharp edge's two faces to meet there. An edge whose `images` lie within
/// `sew` of each other at both ends and the middle is left to the stitch, which joins it. On return
/// `images` names the parts the two then share. What comes back is every edge two images of which are
/// to be one edge of the result, sharp or not: [`all_joined`] looks for each.
pub(super) fn meet(
    body: &Brep,
    sheets: &mut [Brep],
    made: &[FaceOffset],
    images: &mut BTreeMap<EdgeId, Vec<(usize, EdgeId)>>,
    sew: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Meetings, OffsetSheetsError> {
    // Read before any is moved: a corner's edges are told by where the offsets put them.
    let (mut sharp, mut joined) = (Vec::new(), Vec::new());
    for (&edge, on) in images.iter() {
        pay(budget, cx.stop, on.len())?;
        let [(i, a), rest @ ..] = on.as_slice() else {
            continue;
        };
        let mut apart = None;
        for (j, b) in rest {
            if !together((sheet(sheets, *i)?, *a), (sheet(sheets, *j)?, *b), sew)? {
                apart = Some((*j, *b));
            }
        }
        let Some((j, b)) = apart.or_else(|| rest.first().copied()) else {
            continue;
        };
        let faces = [face(made, *i)?, face(made, j)?];
        let met = Met {
            edge,
            sheets: [*i, j],
            faces,
        };
        if apart.is_none() {
            // (three images of one edge are no joint of two faces)
            if on.len() == 2 {
                joined.push((met, *a));
            }
            continue;
        }
        if on.len() > 2 {
            return Err(fail(edge, faces, NotJoined::SharedByMore));
        }
        if *i == j {
            return Err(fail(edge, faces, NotJoined::SameFace));
        }
        if faces_apart(body, edge, faces, [side(made, *i)?, side(made, j)?])? {
            return Err(fail(edge, faces, NotJoined::FacingApart));
        }
        sharp.push((met, [*a, b]));
    }
    let rims = rims::read(sheets, made, &sharp, sew, budget, cx.stop)?;
    // Each sheet's edges move together: two arcs of one rim, or a line that runs into an arc, can't
    // move one after the other.
    let mut onto: BTreeMap<usize, Vec<(&Met, EdgeId, &Surface)>> = BTreeMap::new();
    for (met, edges) in &sharp {
        pay(budget, cx.stop, 1)?;
        let [i, j] = met.sheets;
        for (k, e, other) in [(i, edges[0], j), (j, edges[1], i)] {
            let surface = &made.get(other).ok_or_else(absent)?.offset.surface;
            onto.entry(k).or_default().push((met, e, surface));
        }
    }
    let mut said = Vec::new();
    for (k, onto) in onto {
        pay(budget, cx.stop, onto.len())?;
        let asks: Vec<_> = onto.iter().map(|&(_, e, s)| (e, s)).collect();
        let before = sheet(sheets, k)?;
        cx.trace.event(Event::Phase(MATE));
        let mated = on_balance(
            budget,
            cx,
            |cx| mate_sheet_edges(before, &asks, cx),
            |made| made.as_ref().ok().map(|m| &m.report),
        )?;
        let mated = match mated {
            Ok(mated) => {
                said.push((k, mated.report));
                mated.body
            }
            Err(e) => {
                if let Some(e) = unfinished(e.kind(), budget.limit()) {
                    return Err(e);
                }
                let met = blamed(before, &onto, &e).ok_or_else(absent)?;
                return Err(fail(met.edge, met.faces, NotJoined::Mate(e)));
            }
        };
        *sheets.get_mut(k).ok_or_else(absent)? = mated;
    }
    // A ball's edges on one circle are cut and matched as one, and not edge by edge.
    let mut more = Vec::new();
    let mut whole = BTreeSet::new();
    for rim in &rims {
        whole.extend(rim.edges.iter().map(|&(n, _)| n));
        for (met, seam) in rims::match_up(rim, sheets, &sharp, &mut said, sew, budget, cx)? {
            joined.push((met, seam.edges[0]));
            more.push(seam);
        }
    }
    // Every cut is found before any is made, and each sheet is cut once for all its edges.
    let mut cuts: BTreeMap<usize, Vec<(usize, usize, Cut)>> = BTreeMap::new();
    for (n, (met, edges)) in sharp.iter().enumerate() {
        pay(budget, cx.stop, 1)?;
        if whole.contains(&n) {
            continue;
        }
        let [i, j] = met.sheets;
        let on = [(sheet(sheets, i)?, edges[0]), (sheet(sheets, j)?, edges[1])];
        let found = match (ends(on[0].0, on[0].1)?, ends(on[1].0, on[1].1)?) {
            (Some(one), Some(two)) => {
                let one_cut = open_cut(on[0], one, two, sew, budget, cx.stop)?;
                one_cut.zip(open_cut(on[1], two, one, sew, budget, cx.stop)?)
            }
            (None, None) => closed_cuts(on, sew, budget, cx.stop)?,
            // one closed and the other not: the open one's ends are no place on the other to start
            _ => None,
        };
        let (a, b) = found.ok_or_else(|| fail(met.edge, met.faces, NotJoined::Edges))?;
        for (side, k, cut) in [(0, i, a), (1, j, b)] {
            if !matches!(cut, Cut::None) {
                cuts.entry(k).or_default().push((n, side, cut));
            }
        }
    }
    let mut halves: BTreeMap<usize, [EdgeId; 2]> = BTreeMap::new();
    for (k, cuts) in cuts {
        let before = sheet(sheets, k)?;
        let edges_there = before.edges().len();
        let mut draft = before.edit();
        for (n, side, cut) in cuts {
            // perf: a cut reads the loops of its edge's one face
            pay(budget, cx.stop, edges_there)?;
            let (met, edges) = sharp.get_mut(n).ok_or_else(absent)?;
            let (edge, faces) = (met.edge, met.faces);
            let e = edges.get_mut(side).ok_or_else(absent)?;
            let at = match &cut {
                Cut::None => continue,
                Cut::Part { at, .. } => at.as_slice(),
                Cut::Start(at) | Cut::Halves(at) => core::slice::from_ref(at),
            };
            let old = draft.edge(*e).ok_or_else(absent)?.geometry().ends[0];
            let pieces = draft
                .split_edge_at(*e, at)
                .map_err(|c| defect(DefectCause::Cut(c)))?;
            let Some(&(_, piece)) = pieces.first() else {
                continue;
            };
            match cut {
                Cut::Part { starts: true, .. } => *e = piece,
                Cut::Part { .. } | Cut::None => {}
                Cut::Start(_) => {
                    *e = draft
                        .join_edges_at(old, &BTreeSet::new(), cx.doc)
                        .map_err(|_| fail(edge, faces, NotJoined::Edges))?
                        .survivor;
                }
                // The two run the same way: the piece from the one's start is the first of the one and
                // the second of the other.
                Cut::Halves(_) => {
                    let pair = halves.entry(n).or_insert([*e; 2]);
                    if side == 0 {
                        pair[0] = piece;
                    } else {
                        pair[1] = *e;
                        *e = piece;
                    }
                }
            }
        }
        let (made, changes) = draft
            .finish(cx.doc)
            .map_err(|u| defect(DefectCause::Finish(u.cause)))?;
        recut(&mut said, k, &changes, &made, budget, cx.stop)?;
        *sheets.get_mut(k).ok_or_else(absent)? = made;
    }
    for (n, (met, [a, b])) in sharp.into_iter().enumerate() {
        if whole.contains(&n) {
            images.remove(&met.edge);
            continue;
        }
        let [i, j] = met.sheets;
        images.insert(met.edge, vec![(i, a), (j, b)]);
        if let Some(&edges) = halves.get(&n) {
            more.push(Seam {
                sheets: [i, j],
                edges,
            });
            joined.push((met.clone(), edges[0]));
        }
        joined.push((met, a));
    }
    // A smooth edge's middle too is read now: the edges beside it may have shortened it.
    let mut all = Vec::with_capacity(joined.len());
    for (met, a) in joined {
        pay(budget, cx.stop, 1)?;
        // A pole is no edge to meet along.
        if let Some([_, middle, _]) = points(sheet(sheets, met.sheets[0])?, a)? {
            all.push((met, middle));
        }
    }
    Ok(Meetings {
        met: all,
        halves: more,
        said,
    })
}

/// Pays for `n` records before they are read, and heeds the stop.
pub(super) fn pay(budget: &mut Budget, stop: &Stop, n: usize) -> Result<(), OffsetSheetsError> {
    stop.check()
        .map_err(|_| OffsetSheetsError::Check(CheckError::Cancelled))?;
    let limit = budget.limit();
    budget
        .charge(n as u64)
        .map_err(|_| OffsetSheetsError::Check(CheckError::Exhausted { limit }))
}

/// `f`, an operation of its own, run on what `budget` has left, with what it spent charged to `budget`
/// once: what the scratch notes inside it, what only its `report` states, and what a failed one
/// notes as in no report. The caller keeps the report for what else it says. The stop is asked before it starts.
///
/// # Errors
///
/// A stop, or a spent budget, by the whole call's limit.
pub(super) fn on_balance<T, C>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> T,
    report: impl FnOnce(&T) -> Option<&Report<C>>,
) -> Result<T, OffsetSheetsError> {
    pay(budget, cx.stop, 0)?;
    let (before, since) = (budget.used(), cx.scratch.unreported());
    let made = cx.metered(budget, f);
    let inside = budget.used().saturating_sub(before);
    let lost = cx.scratch.take_unreported(since);
    let stated = report(&made).map_or(0, |report| report.work);
    let rest = stated.saturating_sub(inside).saturating_add(lost);
    let limit = budget.limit();
    budget
        .charge(rest)
        .map_err(|_| OffsetSheetsError::Check(CheckError::Exhausted { limit }))?;
    Ok(made)
}

/// What the mating of each sheet `said`, told of the entities it was said of as they are in the
/// stitched result `done`.
pub(super) fn said<C>(
    said: Vec<Said>,
    done: &mut Done<C>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetSheetsError> {
    let mut more = Report::empty(0);
    for (k, report) in said {
        if report.is_clean() {
            continue;
        }
        // (the first sheet is the one the stitch edits)
        let from = u32::try_from(k).map_err(|_| absent())?;
        let from = (k > 0).then(|| Operand::from_raw(from));
        let went = Became::read(from, &done.changes, &done.body, |n| pay(budget, stop, n))?;
        let (warnings, raised) = told_of(&report, &went, budget, stop)?;
        more.warnings.extend(warnings);
        more.raised.extend(raised);
    }
    done.report.extend(more);
    Ok(())
}

/// What the mating of sheet `k` `said`, told of the entities it was said of as they are once the sheet's
/// edges were cut anew: in `made`, by `changes`.
fn recut(
    said: &mut [Said],
    k: usize,
    changes: &Changes,
    made: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetSheetsError> {
    // (the sheets were mated in their order)
    let at = said.binary_search_by_key(&k, |(n, _)| *n).ok();
    let Some((_, report)) = at.and_then(|i| said.get_mut(i)) else {
        return Ok(());
    };
    if report.warnings.is_empty() && report.raised.is_empty() {
        return Ok(());
    }
    let went = Became::read(None, changes, made, |n| pay(budget, stop, n))?;
    (report.warnings, report.raised) = told_of(report, &went, budget, stop)?;
    Ok(())
}

/// The warnings and raises of `report`, each of all its entity became.
fn told_of<C>(
    report: &Report<C>,
    went: &Became<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Warning>, Vec<Raise>), OffsetSheetsError> {
    let (mut warnings, mut raised) = (Vec::new(), Vec::new());
    for w in &report.warnings {
        for entity in went.of(w.entity, |n| pay(budget, stop, n))? {
            warnings.push(Warning { entity, ..*w });
        }
    }
    for r in &report.raised {
        for entity in went.of(r.entity, |n| pay(budget, stop, n))? {
            raised.push(Raise { entity, ..*r });
        }
    }
    Ok((warnings, raised))
}

/// A stop or a spent budget as itself: it says nothing about the edge it came at.
pub(super) fn unfinished(kind: ErrorKind, limit: u64) -> Option<OffsetSheetsError> {
    match kind {
        ErrorKind::Exhausted => Some(OffsetSheetsError::Check(CheckError::Exhausted { limit })),
        ErrorKind::Cancelled => Some(OffsetSheetsError::Check(CheckError::Cancelled)),
        _ => None,
    }
}

/// Which of the edges `onto` the refusal `why` of `sheet` is about: the one it names, else one that
/// ends where what it names does, else the first.
fn blamed<'a>(
    sheet: &Brep,
    onto: &[(&'a Met, EdgeId, &Surface)],
    why: &LocalError,
) -> Option<&'a Met> {
    let named: Vec<EdgeId> = (why.loci().iter())
        .filter_map(|l| match l {
            Locus::Entity(Entity::Edge(e)) => Some(*e),
            _ => None,
        })
        .collect();
    let ends = |e: EdgeId| sheet.edge(e).map(|e| e.geometry().ends);
    let beside = |e: EdgeId| {
        ends(e).is_some_and(|at| {
            (named.iter().filter_map(|&n| ends(n))).any(|n| n.iter().any(|v| at.contains(v)))
        })
    };
    (onto.iter().find(|(_, e, _)| named.contains(e)))
        .or_else(|| onto.iter().find(|(_, e, _)| beside(*e)))
        .or_else(|| onto.first())
        .map(|(met, ..)| *met)
}

/// Where an edge is cut to be one with another along the same curve.
enum Cut {
    /// Nowhere.
    None,
    /// An open edge, at the parameters `at`, rising, where the part both have starts and ends.
    Part {
        at: Vec<f64>,
        /// Whether the first of them is where that part starts; else it starts where the edge does.
        starts: bool,
    },
    /// A closed edge that nothing else runs into, begun anew at this parameter.
    Start(f64),
    /// A closed edge that begins where a seam runs into it, cut in two where the other begins.
    Halves(f64),
}

/// Where the open edge `e` of `sheet`, from `own[0]` to `own[1]`, is to be cut: where `other` starts
/// and ends inside it. `None` where the other runs the other way, so none is shared.
fn open_cut(
    (sheet, e): (&Brep, EdgeId),
    own: [Point3; 2],
    other: [Point3; 2],
    sew: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cut>, OffsetSheetsError> {
    let edge = sheet.edge(e).ok_or_else(absent)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Some(Cut::None));
    };
    let mut inside = |p: Point3| -> Result<Option<f64>, OffsetSheetsError> {
        if own.iter().any(|&q| (p - q).length() <= sew) {
            return Ok(None);
        }
        Ok(foot_on(curve, interval, p, budget, stop)?
            .filter(|&(_, off)| off <= sew)
            .map(|(at, _)| at))
    };
    let (from, to) = (inside(other[0])?, inside(other[1])?);
    if let (Some(a), Some(b)) = (from, to)
        && a >= b
    {
        return Ok(None);
    }
    let at: Vec<f64> = from.into_iter().chain(to).collect();
    Ok(Some(if at.is_empty() {
        Cut::None
    } else {
        Cut::Part {
            at,
            starts: from.is_some(),
        }
    }))
}

/// Where two closed edges on one curve are to be cut so that they begin at one place. Where a closed
/// edge begins follows from where a seam lies, not from the shape: a leaning cut through a round bar
/// begins on the bar's seam, and its flat face's edge wherever its own was put. The one nothing else
/// runs into begins anew where the other does; where both have a seam there, each is cut in two at the
/// other's. `None` where one doesn't pass the other's start.
fn closed_cuts(
    on: [(&Brep, EdgeId); 2],
    sew: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Cut, Cut)>, OffsetSheetsError> {
    let mut read = Vec::with_capacity(2);
    for (sheet, e) in on {
        let edge = sheet.edge(e).ok_or_else(absent)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(Some((Cut::None, Cut::None)));
        };
        let start = edge.geometry().ends[0];
        let vertex = sheet.vertex(start).ok_or_else(absent)?;
        // (a curve with no period can't run on over its own ends)
        let free = curve.domain().period().is_some() && vertex.edges().all(|x| x.id() == e);
        read.push((curve, interval, vertex.point(), free));
    }
    let [(c, over_c, p, p_free), (d, over_d, q, q_free)] = read.as_slice() else {
        return Err(absent());
    };
    if (*p - *q).length() <= sew {
        return Ok(Some((Cut::None, Cut::None)));
    }
    let mut at = |curve: &Curve, over: &Extent1d, other: Point3| {
        Ok::<_, OffsetSheetsError>(
            foot_on(curve, over, other, budget, stop)?
                .filter(|&(_, off)| off <= sew)
                .map(|(at, _)| at),
        )
    };
    let (on_c, on_d) = (at(c, over_c, *q)?, at(d, over_d, *p)?);
    let (Some(on_c), Some(on_d)) = (on_c, on_d) else {
        return Ok(None);
    };
    Ok(Some(if *p_free {
        (Cut::Start(on_c), Cut::None)
    } else if *q_free {
        (Cut::None, Cut::Start(on_d))
    } else {
        (Cut::Halves(on_c), Cut::Halves(on_d))
    }))
}

/// The parameter of the foot of `p` inside `interval` of `curve`, with its distance; `None` where the
/// curve comes nearest at an end, or `p` has no foot.
fn foot_on(
    curve: &Curve,
    interval: &Extent1d,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, OffsetSheetsError> {
    pay(budget, stop, 1)?;
    match curve.invert_within(p, Some(interval), budget, stop) {
        Ok(Inversion::Inside(foot)) => Ok(Some((foot.at, (foot.point - p).length()))),
        Ok(_) => Ok(None),
        Err(e) => unfinished(e.kind(), budget.limit()).map_or(Ok(None), Err),
    }
}

/// Where the edge `e` of `sheet` starts and ends; `None` for a closed one or a pole.
fn ends(sheet: &Brep, e: EdgeId) -> Result<Option<[Point3; 2]>, OffsetSheetsError> {
    let edge = sheet.edge(e).ok_or_else(absent)?;
    let [a, b] = edge.geometry().ends;
    let at = |v| Ok::<_, OffsetSheetsError>(sheet.vertex(v).ok_or_else(absent)?.point());
    Ok(if a == b { None } else { Some([at(a)?, at(b)?]) })
}

/// Whether a face's distance is measured along its surface's natural normal; `None` for one that
/// stays where it is.
fn side(made: &[FaceOffset], i: usize) -> Result<Option<bool>, OffsetSheetsError> {
    let m = made.get(i).ok_or_else(absent)?;
    let (asked, along) = (m.distance.mm(), m.along.mm());
    Ok((asked != 0.0).then_some((asked < 0.0) == (along < 0.0)))
}

/// Whether the two faces that share `edge` of `body` face different ways across it: neighbours that
/// face one way run along their edge in opposite senses. `sides` as [`side`] gives them.
fn faces_apart(
    body: &Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
    sides: [Option<bool>; 2],
) -> Result<bool, OffsetSheetsError> {
    // (a third face that wasn't asked for may share the edge, so each is looked up)
    let edge = body.edge(edge).ok_or_else(absent)?;
    let [a, b] = faces.map(|f| edge.fins().find(|fin| fin.face == f));
    let (Some(a), Some(b), [Some(one), Some(two)]) = (a, b, sides) else {
        return Ok(false);
    };
    Ok((a.sense == b.sense) == (one == two))
}

fn defect(cause: DefectCause) -> OffsetSheetsError {
    OffsetSheetsError::Defect(Box::new(cause))
}

/// Refuses the stitched `body` where it left one of the edges `met` open: no edge that its two
/// faces share runs through the middle of the part they were to share. (Another edge of the same two
/// faces doesn't answer for it.)
pub(super) fn all_joined(
    met: &[(Met, Point3)],
    faces: &[SheetFace],
    body: &Brep,
    sew: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetSheetsError> {
    // The result's edges by the two faces they join, so that each of `met` reads only its own.
    let mut between: BTreeMap<[FaceId; 2], Vec<EdgeId>> = BTreeMap::new();
    for e in body.edges() {
        pay(budget, stop, 1)?;
        let mut fins = e.fins();
        if let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) {
            between
                .entry(pair(a.face, b.face))
                .or_default()
                .push(e.id());
        }
    }
    for (m, at) in met {
        pay(budget, stop, 1)?;
        let [a, b] = m.sheets.map(|i| faces.get(i).map(|f| f.face));
        let (a, b) = (a.ok_or_else(absent)?, b.ok_or_else(absent)?);
        let mut joined = false;
        for &e in between.get(&pair(a, b)).into_iter().flatten() {
            if let EdgeShape::Curve { curve, interval } = body.edge(e).ok_or_else(absent)?.shape()
                && foot_on(curve, interval, *at, budget, stop)?.is_some_and(|(_, off)| off <= sew)
            {
                joined = true;
                break;
            }
        }
        if !joined {
            return Err(fail(m.edge, m.faces, NotJoined::Edges));
        }
    }
    Ok(())
}

/// Two faces in the order of their ids.
fn pair(a: FaceId, b: FaceId) -> [FaceId; 2] {
    if a <= b { [a, b] } else { [b, a] }
}

/// Refuses the stitched `body` where two of its faces pass through each other, or where that can't
/// be told: joined, the sheet is taken as one that doesn't run through itself. What the look took
/// without a proof is given back, for the caller to note on the result.
// perf: each pair of faces whose boxes meet, asked once
pub(super) fn none_cross(
    faces: &[SheetFace],
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<Owed>, OffsetSheetsError> {
    let found = on_balance(
        budget,
        cx,
        |cx| scx_check::faces_cross(body, cx),
        |_| None::<&Report<Extended>>,
    )?;
    let found = found
        .map_err(|e| unfinished(e.kind(), budget.limit()).unwrap_or(OffsetSheetsError::Check(e)))?;
    // (each finding is read once, and one that refuses looks its faces up)
    let read = found.list.len() + found.undecided.len() + found.unchecked.len();
    pay(budget, cx.stop, read + 2 * faces.len())?;
    // The face of the source that a face of the result is the offset of, or closes the rim of.
    let of = |f: FaceId| {
        (faces.iter().find(|s| s.face == f || s.caps.contains(&f)))
            .map(|s| s.offset.face)
            .ok_or_else(absent)
    };
    for f in &found.list {
        if let Finding::FacesCross { a, b, witness, .. } = f {
            return Err(OffsetSheetsError::FacesCross {
                faces: [of(*a)?, of(*b)?],
                at: Some(*witness),
            });
        }
    }
    if let Some((a, b)) = found.undecided.iter().find_map(left_open) {
        return Err(OffsetSheetsError::FacesCross {
            faces: [of(a)?, of(b)?],
            at: None,
        });
    }
    Ok(found.unchecked.iter().map(|&(_, owed)| owed).collect())
}

/// Whether the two images of one edge lie within `sew` of each other at their ends and middle.
fn together(
    (one, a): (&Brep, EdgeId),
    (two, b): (&Brep, EdgeId),
    sew: f64,
) -> Result<bool, OffsetSheetsError> {
    let (Some(p), Some(q)) = (points(one, a)?, points(two, b)?) else {
        // A pole is no edge to meet along.
        return Ok(true);
    };
    Ok(p.iter().zip(q).all(|(p, q)| (*p - q).length() <= sew))
}

/// The start, the middle and the end of the edge `e` of `sheet`; `None` for a pole.
fn points(sheet: &Brep, e: EdgeId) -> Result<Option<[Point3; 3]>, OffsetSheetsError> {
    let edge = sheet.edge(e).ok_or_else(absent)?;
    Ok(match edge.shape() {
        EdgeShape::Curve { curve, interval } => {
            Some([interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t)))
        }
        EdgeShape::Collapsed => None,
    })
}

fn sheet(sheets: &[Brep], i: usize) -> Result<&Brep, OffsetSheetsError> {
    sheets.get(i).ok_or_else(absent)
}

fn face(made: &[FaceOffset], i: usize) -> Result<FaceId, OffsetSheetsError> {
    Ok(made.get(i).ok_or_else(absent)?.face)
}

fn fail(edge: EdgeId, faces: [FaceId; 2], why: NotJoined) -> OffsetSheetsError {
    OffsetSheetsError::Corner {
        edge,
        faces,
        why: Box::new(why),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{Mm, PlainCx, WarningKind};
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};

    /// What was said of an edge is said of both its pieces once it is cut, and once of the one edge they
    /// are joined into again. Other sheets' reports stay, and it is paid for and stops.
    #[test]
    fn what_a_mate_said_follows_the_edges_cut_since() {
        let doc = Document::default();
        let side = [Length::from_mm(10.0); 3];
        let body = scx_make::block(&Frame::WORLD, side, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let edge = body.edges().next().unwrap();
        let (e, over) = match edge.shape() {
            EdgeShape::Curve { interval, .. } => (edge.id(), *interval),
            EdgeShape::Collapsed => unreachable!(),
        };
        let report = || {
            let mut r = Report::empty(3);
            let kind = WarningKind::ChamferRanRound {
                at: [Mm::new(1.0); 3],
            };
            let (entity, before, after) = (e.into(), Accuracy::default(), Accuracy::default());
            r.warnings.push(Warning { entity, kind });
            r.raised.push(Raise {
                entity,
                before,
                after,
            });
            r
        };
        let mut said: Vec<Said> = vec![(0, report()), (2, report())];
        let told = |r: &Report<Extended>| {
            let warned: BTreeSet<Entity> = r.warnings.iter().map(|w| w.entity).collect();
            let raised: BTreeSet<Entity> = r.raised.iter().map(|w| w.entity).collect();
            assert_eq!(warned, raised);
            warned
        };
        let (mut all, stop) = (Budget::unlimited(), Stop::new());

        let mut draft = body.edit();
        let cuts = draft.split_edge_at(e, &[over.evaluate(0.3)]).unwrap();
        let (v, piece) = *cuts.first().unwrap();
        let (cut, changes) = draft.finish(&doc).unwrap();
        recut(&mut said, 1, &changes, &cut, &mut all, &stop).unwrap();
        assert_eq!(all.used(), 0, "sheet 1 said nothing");
        let halted = recut(
            &mut said.clone(),
            2,
            &changes,
            &cut,
            &mut Budget::new(1),
            &stop,
        );
        assert!(matches!(
            halted,
            Err(OffsetSheetsError::Check(CheckError::Exhausted { .. }))
        ));
        recut(&mut said, 2, &changes, &cut, &mut all, &stop).unwrap();
        let both = BTreeSet::from([Entity::from(e), piece.into()]);
        assert_eq!(
            said.iter().map(|(_, r)| told(r)).collect::<Vec<_>>(),
            [BTreeSet::from([e.into()]), both]
        );

        let mut draft = cut.edit();
        let one = draft.join_curves_at(v, &doc).unwrap().survivor;
        let (joined, changes) = draft.finish(&doc).unwrap();
        recut(&mut said, 2, &changes, &joined, &mut all, &stop).unwrap();
        assert_eq!(told(&said.last().unwrap().1), BTreeSet::from([one.into()]));
        assert!(joined.edge(one).is_some());

        stop.set();
        let halted = recut(&mut said, 2, &changes, &joined, &mut all, &stop);
        assert!(matches!(
            halted,
            Err(OffsetSheetsError::Check(CheckError::Cancelled))
        ));
    }
}
