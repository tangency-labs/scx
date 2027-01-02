// Written for solidcorex. Apache-2.0.
//! The edge stage (74 §4.3 steps 2 and 3): each sheet edge cut at the other sheets' vertices
//! that lie within coincidence of its inside, or within the gap asked for
//! ([`stitch_within`](crate::stitch_within)), then each pair of edges of two sheets with the
//! same ends joined where the certified symmetric Hausdorff distance of their curves is
//! within coincidence. The [`Bracket`]s from `scx_surface`'s gaps (SU6) and an exact test
//! for straight sides at the limit prove a pair within or beyond, or leave it [`Left::Undecided`].
//!
//! | solidcore at the pin (`heal/stitch`) | here |
//! |---|---|
//! | `bounds.rs`: `curves`, both directed gaps under an endpoint correspondence (64 cells of a centred mean-value form) | two [`curve_curve_gap`] calls, each the one-sided Hausdorff distance with no assumed correspondence, aimed [`Aim::Against`] the coincidence |
//! | `bounds.rs`: `curve_to_point`, `point_at_curve` | [`point_curve_gap`] for a vertex against an edge's inside |
//! | p2 split pass: a box tree of edges, each vertex's box grown by the tolerance, up to 10 loops | one [`BoxTree`] of edge boxes, one pass: a cut point is an existing vertex, so a cut makes no new point to cut at |
//! | p2 `glue_edges_at_vertex`: greedy per vertex, a 5-sample distance (0 for two lines) | candidates from identified ends and box overlap, accepted from a heap in (bound, ids) order; three or more sheets' edges on one curve are one edge of all their faces in radial order ([`Build::crowds`]), where the pin joins two and leaves the rest coincident with it; an edge with two possible partners and no such order is left open ([`Left::Ambiguous`]) |
//! | `MAX_PIECES`-style caps | a budget share per edge; a pair or touch left at it is [`Left::Undecided`] |

use core::cmp::{Ordering, Reverse};
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};
use std::sync::Arc;

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_base::union_find::Sets;
use scx_brep::op::{Raise, Warning, WarningKind};
use scx_brep::{
    Brep, Coincident, Document, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Fin,
    FinOrderError, FitCause, Operand, Origin, PcurveWriteError, RegionId, ShellId, UseGeom,
    VertexId,
};
use scx_curve::{Curve, CurveError, Line};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{BoundSite, Claim, DecisionSite, Mark, Method, Proofs, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::invert::Inversion;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::{
    Aim, Bracket, Definition, GapError, Short, Surface, curve_curve_gap, pcurve_edge_gap,
    point_curve_gap,
};

use crate::error::{
    EdgePending, StitchDefect, StitchError, StitchRefusal, StitchUnsupported, too_large,
};
use crate::points::Item;
use crate::report::{Joined, Left, OneSided, Split, Want};
use crate::stitch::{Build, Index, Seam};

pub(crate) mod bodies;
mod nearer;
mod one_sided;
mod stretches;
mod wide;

pub(crate) use one_sided::Apart;
pub(crate) use stretches::CutEdge;
use wide::{Meter, Wide, WideCut, choose};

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
    /// What its record allows, at least the zone; `reach` is that, or the gap asked for.
    record: f64,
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

/// The cuts of each edge, and what is open.
struct Cuts {
    made: Vec<Vec<Cut>>,
    left: Vec<Left>,
    /// The pairs of edges that may be one, by their places, for which a cut was kept back.
    open: BTreeMap<[usize; 2], Left>,
}

/// A [`Seam`] tested before anything is merged ([`met_seams`]).
#[derive(Clone, Copy)]
pub(crate) struct Met {
    seam: Seam,
    test: Test,
    allowance: f64,
    /// The mark of a sampled test ([`join_test`]).
    mark: Option<Mark>,
    /// The items at its two ends, `i < j` in each pair, where it is proved within.
    ends: [(usize, usize); 2],
    /// Whether its edges become one: only then are its ends one vertex each.
    joins: bool,
}

/// The seams tested, and whether an edge has more than one possible partner among them, so
/// that which of them join is still to be decided ([`Build::seams_joined`]).
pub(crate) type MetSeams = (Vec<Met>, bool);

/// The seams of `met` that join, set to `joins`, in their order.
pub(crate) fn set_joined(met: &mut [Met], joins: &[bool]) {
    for (m, &j) in met.iter_mut().zip(joins) {
        m.joins = j;
    }
}

/// The seams of `met` whose edges `apart` keeps apart, left open.
pub(crate) fn keep_open(met: &mut [Met], apart: &Apart) {
    for m in met {
        let [a, b] = m.seam.keys();
        m.joins &= !apart.keeps_open(a, b);
    }
}

/// The pairs of items that are one vertex, ascending: the ends of every seam that joins. So
/// sheets never share a vertex but at the end of an edge they share.
pub(crate) fn joined_ends(met: &[Met]) -> Vec<(usize, usize)> {
    let joined = met.iter().filter(|m| m.joins);
    let mut pairs: Vec<_> = joined.flat_map(|m| m.ends).collect();
    pairs.sort_unstable();
    pairs.dedup();
    pairs
}

/// Each of `seams` whose two edges have curves, once however often and whichever way round it
/// is given, tested as a pair of open edges is ([`pair_test`]) before a vertex is merged. A
/// seam whose edges are proved within while an end pair (start with start, end with end) is
/// not is [`Test::Beyond`]: the edges are no images of one edge. One proved within joins
/// where neither edge has another possible partner.
///
/// # Errors
///
/// [`join_test`]'s.
pub(crate) fn met_seams(
    sheets: &[&Brep],
    seams: &[Seam],
    (ix, gap, zone, proofs): (&Index<'_>, Option<f64>, f64, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<MetSeams, StitchError> {
    let each = share(budget, seams.len() + 1);
    let mut met: Vec<Met> = Vec::with_capacity(seams.len());
    let mut seen = BTreeSet::new();
    for &seam in seams {
        stop.check()?;
        budget.charge(UNIT)?;
        let [a, b] = seam.keys();
        if a == b || !seen.insert([a.min(b), a.max(b)]) {
            continue;
        }
        let read = |side: usize| -> Result<Option<SheetEdge<'_>>, StitchError> {
            let (Some(&sheet), Some(&id)) = (seam.sheets.get(side), seam.edges.get(side)) else {
                return Ok(None);
            };
            // an edge the sheet's own pass took out has no place left to be sewn along
            let Some(e) = sheets.get(sheet).and_then(|s| s.edge(id)) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
                return Ok(None);
            };
            let bx = e.bounding_box().ok_or_else(|| {
                StitchError::Defect(StitchDefect::Query {
                    operand: Operand::from_raw(sheet as u32),
                    at: Entity::Edge(id),
                })
            })?;
            Ok(Some(SheetEdge {
                sheet,
                id,
                at: id,
                curve,
                interval: *interval,
                record: edge_reach(&e, None, zone),
                reach: edge_reach(&e, gap, zone),
                ends: e.ends(),
                fins: e.fins().len(),
                bx,
            }))
        };
        let (Some(a), Some(b)) = (read(0)?, read(1)?) else {
            continue;
        };
        let allowance = a.reach.max(b.reach);
        let whole = |e: &SheetEdge<'_>| Piece {
            edge: 0,
            interval: e.interval,
            ends: e.ends,
            at: e.id,
        };
        let (mut test, mark) = pair_test(
            proofs,
            (&a, &whole(&a)),
            (&b, &whole(&b)),
            allowance,
            &mut Budget::new(each),
            budget,
            stop,
        )?;
        let mut ends = [(0, 0); 2];
        if matches!(test, Test::Within(_)) {
            let end = |k: usize| {
                let of = |e: &SheetEdge<'_>| ix.item(e.sheet, *e.ends.get(k)?);
                Some((of(&a)?, of(&b)?))
            };
            let (Some(s), Some(t)) = (end(0), end(1)) else {
                return Err(StitchError::Defect(StitchDefect::Draft));
            };
            if [s, t].into_iter().all(|(i, j)| ix.coincide(i, j)) {
                ends = [s, t].map(|(i, j)| paired(i, j));
            } else {
                test = Test::Beyond;
            }
        }
        met.push(Met {
            seam,
            test,
            allowance,
            mark,
            ends,
            joins: false,
        });
    }
    let mut partners: BTreeMap<(usize, EdgeId), usize> = BTreeMap::new();
    for m in met.iter().filter(|m| !matches!(m.test, Test::Beyond)) {
        for k in m.seam.keys() {
            *partners.entry(k).or_default() += 1;
        }
    }
    for m in &mut met {
        m.joins = matches!(m.test, Test::Within(_))
            && m.seam.keys().iter().all(|k| partners.get(k) == Some(&1));
    }
    Ok((met, partners.values().any(|&n| n > 1)))
}

/// How far edge `e` of a sheet reaches: its accuracy, at least `zone`; within `gap` an open
/// edge at least `gap` (RP5).
fn edge_reach(e: &scx_brep::Edge<'_>, gap: Option<f64>, zone: f64) -> f64 {
    let own = e.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
    match gap {
        Some(g) if e.fins().len() == 1 => own.max(g),
        _ => own,
    }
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
    /// Straddling the allowance where the search ended: (lower, upper), and the budget share
    /// that ran out, where that ended it.
    Open(f64, f64, Option<Exhausted>),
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
            None => Test::Open(b.lower(), b.upper(), None),
        }),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(StitchError::Cancelled),
        Err(GapError::Undecided { reached, why, .. }) => Ok(match reached.exceeds(allowance) {
            Some(true) => Test::Beyond,
            Some(false) => Test::Within(reached.upper()),
            None => {
                let spent = match why {
                    Short::Exhausted(e) => Some(e),
                    _ => None,
                };
                Test::Open(reached.lower(), reached.upper(), spent)
            }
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
        (Test::Open(a, b, s), Test::Open(c, d, t)) => Test::Open(a.max(c), b.max(d), s.or(t)),
        (Test::Open(a, b, s), Test::Within(c)) | (Test::Within(c), Test::Open(a, b, s)) => {
            Test::Open(a, b.max(c), s)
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

/// The gap a joined curved pair reports, from the `bound` its join was decided by: the site
/// of [`Owed::JoinedGap`](scx_num::cert::Owed::JoinedGap) (row PF3498). Under
/// [`Proofs::Prove`] [`tightened`], a certified upper bound; under `Defer` and `Sample` the
/// pin's sampled gap ([`sampled::joined_gap`]), with the fork's mark for the joined edge;
/// `known` where the join was itself sampled ([`join_test`]), whose `bound` is that gap
/// already. Never above `bound`.
///
/// `bound` stands, with no mark, where nothing is owed: a pair of lines (its bound is the
/// exact gap), two pieces of one curve, or a bound no wider than [`GAP_WIDTH`]. Two pieces of
/// one cut curve have the closed bound of their overhangs' enclosures (`curve_curve_gap`'s
/// same-curve bound, SD300) wherever that is within the allowance, already about the
/// overhang's own chord, so it is not searched again; it is only the gap reported.
///
/// # Errors
///
/// [`StitchError::Exhausted`] when `budget` runs out and [`StitchError::Cancelled`] when
/// `stop` is set.
fn joined_gap(
    proofs: Proofs,
    bound: f64,
    known: bool,
    (ei, pi): (&SheetEdge<'_>, &Piece),
    (ej, pj): (&SheetEdge<'_>, &Piece),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, Option<Mark>), StitchError> {
    if bound <= GAP_WIDTH
        || matches!((ei.curve, ej.curve), (Curve::Line(_), Curve::Line(_)))
        || ei.curve == ej.curve
    {
        return Ok((bound, None));
    }
    let pair = ((ei, pi), (ej, pj));
    let estimate = proofs
        .fork_bound(
            BoundSite::JoinedGap,
            &mut (),
            (pair, budget),
            |(), ((i, j), budget)| Ok(tightened(bound, i, j, budget, stop)),
            |(), lic, ((i, j), budget)| sampled::joined_gap(lic, bound, known, i, j, budget, stop),
        )
        .unwrap_or_else(|never: core::convert::Infallible| match never {});
    let mark = estimate.mark();
    let (gap, stamp) = estimate.into_parts();
    // the mark goes on the joined edge (`Joined::marks`): the gap is in no record
    debug_assert_eq!(stamp.is_deferred(), mark.is_some());
    Ok((gap?, mark))
}

/// Whether a curved pair is joined, against `allowance`: the site of
/// [`Owed::JoinMatch`](scx_num::cert::Owed::JoinMatch) (row PF3766). Under
/// [`Proofs::Sample`] the pin's sampled test ([`sampled::join_test`]), with the fork's mark;
/// otherwise [`proved_test`]. Two pieces of one curve are always tested by [`proved_test`]
/// (its same-curve bound is closed form).
///
/// # Errors
///
/// [`StitchError::Exhausted`] when `budget` runs out, [`StitchError::Cancelled`] when `stop`
/// is set and [`StitchError::Defect`] for a gap search that refuses its curves.
fn join_test(
    proofs: Proofs,
    (ei, pi): (&SheetEdge<'_>, &Piece),
    (ej, pj): (&SheetEdge<'_>, &Piece),
    allowance: f64,
    mine: &mut Budget,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Test, Option<Mark>), StitchError> {
    let input = ((ei, pi), (ej, pj), mine, budget);
    let decided = proofs
        .fork_decision_when(
            DecisionSite::JoinMatch,
            &mut (),
            input,
            |(), _| Ok(ei.curve != ej.curve),
            |(), (i, j, m, b)| Ok(proved_test(i, j, allowance, m, b, stop)),
            |(), lic, (i, j, m, b)| sampled::join_test(lic, i, j, allowance, m, b, stop),
        )
        .unwrap_or_else(|never: core::convert::Infallible| match never {});
    let mark = decided.mark();
    // the mark goes on the joined edge, or on the body for a pair not joined
    let test = decided.settle_with(|_| ())?;
    Ok((test, mark))
}

/// Rounding a placement can put the two ends of an open straight side on
/// opposite sides of the gap limit. Do not identify just one end. The interval
/// here only finds candidates for the joint test, never widens the gap.
///
/// Each pair of sides that end at a doubtful pair is asked whether its ends prove it within
/// the gap ([`line_ends_within`]). A vertex between two sides is the end of both, and stays
/// identified where either side fits, its far end doubtful or plainly within: taken from the
/// other side too, the side that joins would be left with its far end only. A side that does
/// not fit speaks against its ends only where both are doubtful.
///
/// Every pair, every edge read and every two sides compared is charged and polled.
///
/// # Errors
///
/// [`StitchError::Exhausted`] when `budget` runs out and [`StitchError::Cancelled`] when
/// `stop` is set.
pub(crate) fn match_ends_at_limit(
    sheets: &[&Brep],
    ix: &Index<'_>,
    pairs: &mut Vec<(usize, usize)>,
    gap: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), StitchError> {
    let mut votes = Votes::default();
    let (mut near, mut far) = (Vec::new(), Vec::new());
    for &(i, j) in pairs.iter() {
        step(budget, stop)?;
        let (Some(a), Some(b)) = (ix.items.get(i), ix.items.get(j)) else {
            return Err(StitchError::Defect(StitchDefect::Draft));
        };
        if a.operand == b.operand
            || a.reach > gap
            || b.reach > gap
            || !doubtful(a.point, b.point, gap)
        {
            continue;
        }
        for (it, sides) in [(a, &mut near), (b, &mut far)] {
            let v = sheets
                .get(it.operand.index())
                .and_then(|s| s.vertex(it.vertex))
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            open_sides(v.edges(), it, ix, gap, sides, budget, stop)?;
        }
        votes.of((i, j), (&near, &far), ix, gap, budget, stop)?;
    }
    pairs.retain(|pair| votes.held.contains(pair) || !votes.apart.contains(pair));
    Ok(())
}

/// One unit of work, and a look at `stop`.
fn step(budget: &mut Budget, stop: &Stop) -> Result<(), StitchError> {
    budget.charge(UNIT)?;
    stop.check()?;
    Ok(())
}

/// Whether rounding leaves open on which side of `gap` the distance of `a` and `b` lies.
fn doubtful(a: Point3, b: Point3, gap: f64) -> bool {
    use scx_num::interval::Ivl;

    let placed = |p: Point3| p.map(|x| Ivl::checked(x, x));
    let distance = (placed(a) - placed(b)).norm();
    distance.lo <= gap && gap <= distance.hi
}

/// What the sides at the doubtful pairs say of the pairs at their ends.
#[derive(Default)]
struct Votes {
    /// The ends of a side that fits.
    held: BTreeSet<(usize, usize)>,
    /// The ends, both doubtful, of a side not proved to fit.
    apart: BTreeSet<(usize, usize)>,
}

impl Votes {
    /// The votes of each side of `near` with each of `far`, the open sides at the doubtful
    /// pair `at`.
    fn of(
        &mut self,
        at: (usize, usize),
        (near, far): (&[Side<'_>], &[Side<'_>]),
        ix: &Index<'_>,
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StitchError> {
        for a in near {
            for b in far {
                step(budget, stop)?;
                let open = doubtful(a.point, b.point, gap);
                let both = ix.coincide(a.end, b.end);
                let other = paired(a.end, b.end);
                // Two doubtful ends: the earlier pair has asked this side. An end plainly
                // within or beyond asks nothing of its own.
                if !(open || both) || (open && both && other < at) {
                    continue;
                }
                if both && line_ends_within(a.line, b.line, gap) {
                    self.held.extend([at, other]);
                } else if open {
                    self.apart.extend([at, other]);
                }
            }
        }
        Ok(())
    }
}

/// A line and its parameters in the order the two ends are paired.
type LinePiece<'a> = (&'a Line, [f64; 2]);

/// An open straight side from a vertex, where the caller's gap governs it.
struct Side<'a> {
    /// The item at its other end.
    end: usize,
    /// That item's point.
    point: Point3,
    line: LinePiece<'a>,
}

/// The open straight sides among `edges`, those at `from`, into `out` (emptied first).
fn open_sides<'a>(
    edges: impl Iterator<Item = scx_brep::Edge<'a>>,
    from: &Item,
    ix: &Index<'_>,
    gap: f64,
    out: &mut Vec<Side<'a>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), StitchError> {
    out.clear();
    for e in edges {
        step(budget, stop)?;
        if e.fins().len() != 1 || e.accuracy().is_some_and(|r| r.acc.length().mm() > gap) {
            continue;
        }
        let EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        } = e.shape()
        else {
            continue;
        };
        let (lo, hi) = (interval.min(), interval.max());
        let (v, ts) = if e.start().id() == from.vertex {
            (e.end(), [lo, hi])
        } else {
            (e.start(), [hi, lo])
        };
        let (end, it) = ix
            .item(from.operand.index(), v.id())
            .and_then(|k| Some((k, ix.items.get(k)?)))
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        if it.reach <= gap {
            out.push(Side {
                end,
                point: it.point,
                line: (line, ts),
            });
        }
    }
    Ok(())
}

/// A correspondence of the ends bounds the whole distance of two segments:
/// at equal fractions their displacement is a convex combination of the two
/// end displacements. Use the line records themselves (not rounded points or
/// the vertices a merge has moved), and compare squares without rounding.
fn line_ends_within((a, ta): LinePiece<'_>, (b, tb): LinePiece<'_>, allowance: f64) -> bool {
    use scx_num::expansion::{Expansion, add3, difference3, dot3, scale3, sub3, vec3};

    let r = Expansion::of(allowance);
    let limit = r.mul(&r);
    let delta = difference3(a.origin(), b.origin());
    ta.into_iter().zip(tb).all(|(s, t)| {
        let u = scale3(&vec3(a.direction()), &Expansion::of(s));
        let v = scale3(&vec3(b.direction()), &Expansion::of(t));
        let d = add3(&delta, &sub3(&u, &v));
        dot3(&d, &d).sub(&limit).sign() <= 0
    })
}

/// Whether two pieces lie within `allowance` of each other, each of the other: both directed
/// gaps, the symmetric one the larger. Lines are read in closed form, any other pair by
/// [`join_test`], whose mark it gives.
///
/// # Errors
///
/// As [`join_test`].
fn pair_test(
    proofs: Proofs,
    (ei, pi): (&SheetEdge<'_>, &Piece),
    (ej, pj): (&SheetEdge<'_>, &Piece),
    allowance: f64,
    mine: &mut Budget,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Test, Option<Mark>), StitchError> {
    let (Curve::Line(a), Curve::Line(b)) = (ei.curve, ej.curve) else {
        return join_test(proofs, (ei, pi), (ej, pj), allowance, mine, budget, stop);
    };
    // A point's distance from a segment is convex along another segment, so each directed gap
    // of two segments is at one of the ends: four point gaps are the whole symmetric gap. Past
    // the first proved beyond, the rest cannot change it.
    let ends =
        |e: &SheetEdge<'_>, iv: &Extent1d| [e.curve.point(iv.min()), e.curve.point(iv.max())];
    let probes = ends(ei, &pi.interval)
        .map(|p| (p, ej, pj))
        .into_iter()
        .chain(ends(ej, &pj.interval).map(|p| (p, ei, pi)));
    let mut both = Test::Within(0.0);
    for (p, e, piece) in probes {
        if matches!(both, Test::Beyond) {
            break;
        }
        let r = on_share(mine, budget, |m| {
            point_curve_gap(
                p,
                e.curve,
                &piece.interval,
                Aim::Against(allowance),
                m,
                stop,
            )
        })?;
        both = larger(both, test(r, allowance, e.operand(), Entity::Edge(e.id))?);
    }
    // A rounded bracket can straddle even an exactly equal gap. A proved
    // correspondence makes the allowance itself a certified upper bound.
    if let Test::Open(_, _, None) = both {
        let ta = [pi.interval.min(), pi.interval.max()];
        let [lo, hi] = [pj.interval.min(), pj.interval.max()];
        if line_ends_within((a, ta), (b, [lo, hi]), allowance)
            || line_ends_within((a, ta), (b, [hi, lo]), allowance)
        {
            both = Test::Within(allowance);
        }
    }
    Ok((both, None))
}

/// The certified test of a curved pair against `allowance`: each directed gap in turn
/// (`curve_curve_gap` at [`Aim::Against`]), the symmetric one the larger; past the first
/// proved beyond, the rest cannot change it. The Prove arm of [`join_test`].
///
/// # Errors
///
/// As [`join_test`].
fn proved_test(
    (ei, pi): (&SheetEdge<'_>, &Piece),
    (ej, pj): (&SheetEdge<'_>, &Piece),
    allowance: f64,
    mine: &mut Budget,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Test, StitchError> {
    let aim = Aim::Against(allowance);
    let mut both = Test::Within(0.0);
    for (a, ia, b, ib) in [(ei, pi, ej, pj), (ej, pj, ei, pi)] {
        if matches!(both, Test::Beyond) {
            break;
        }
        let r = on_share(mine, budget, |m| {
            curve_curve_gap(a.curve, &ia.interval, b.curve, &ib.interval, aim, m, stop)
        })?;
        both = larger(both, test(r, allowance, a.operand(), Entity::Edge(a.id))?);
    }
    Ok(both)
}

/// A joined curved pair's gap tightened from the `bound` its join was decided by: both
/// directed gaps searched to [`GAP_WIDTH`], the larger upper bound. Where either search
/// ends short, its bracket's upper bound still holds, and the result is never above `bound`.
/// The Prove arm of [`joined_gap`].
// perf: SD393, about 60% of the #3458 cylinders-bridge stitch (both searches to GAP_WIDTH)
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

/// The Sample arms of [`Owed::JoinedGap`](scx_num::cert::Owed::JoinedGap) and
/// [`Owed::JoinMatch`](scx_num::cert::Owed::JoinMatch) (research 105).
mod sampled {
    use scx_curve::CurveError;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Licence, Unproved};
    use scx_surface::{CurveGapSamples, sampled_curve_curve_gap};

    use super::{Piece, SheetEdge, Test, on_share, proved_test, share};
    use crate::error::StitchError;

    /// The pin's quick check's samples (`do_stitching_body`'s five-point
    /// `CurveMaxDistanceBetween` before its precise one).
    const QUICK: usize = 5;

    /// The pin's test of whether two edges glue (`Stitch::do_stitching_body`): the test
    /// edge's curve (`ej`) sampled onto the lead's (`ei`), five points and then the precise
    /// check, each stopping at its first distance past `allowance` (the pin's `max_needed`);
    /// then, beyond the pin, the precise check the other way, so the test is of the symmetric
    /// gap the Prove arm tests. Within: the larger precise gap. Where a gap cannot be sampled
    /// (the share runs out, a distance is not finite, a curve the foot search refuses) the
    /// pair is tested by [`proved_test`] on what is left of the share.
    ///
    /// # Errors
    ///
    /// None of the fork's own: the value's are [`proved_test`]'s.
    // the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
    #[allow(clippy::unnecessary_wraps)]
    pub(super) fn join_test(
        lic: &Licence<'_>,
        (ei, pi): (&SheetEdge<'_>, &Piece),
        (ej, pj): (&SheetEdge<'_>, &Piece),
        allowance: f64,
        mine: &mut Budget,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Unproved<Result<Test, StitchError>>, core::convert::Infallible> {
        Ok(lic.unproved(matched(
            lic,
            (ei, pi),
            (ej, pj),
            allowance,
            mine,
            budget,
            stop,
        )))
    }

    /// [`join_test`]'s value.
    fn matched(
        lic: &Licence<'_>,
        (ei, pi): (&SheetEdge<'_>, &Piece),
        (ej, pj): (&SheetEdge<'_>, &Piece),
        allowance: f64,
        mine: &mut Budget,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Test, StitchError> {
        let checks = [
            (ej, pj, ei, pi, CurveGapSamples::Even(QUICK)),
            (ej, pj, ei, pi, CurveGapSamples::Precise),
            (ei, pi, ej, pj, CurveGapSamples::Precise),
        ];
        let mut most = 0.0_f64;
        for (a, ia, b, ib, samples) in checks {
            let r = on_share(mine, budget, |m| {
                sampled_curve_curve_gap(
                    lic,
                    (a.curve, &ia.interval),
                    (b.curve, &ib.interval),
                    samples,
                    Some(allowance),
                    m,
                    stop,
                )
            })?;
            match r {
                Ok(Some(g)) if g.mm() > allowance => return Ok(Test::Beyond),
                Ok(Some(g)) => {
                    if samples == CurveGapSamples::Precise {
                        most = most.max(g.mm());
                    }
                }
                Err(CurveError::Stopped) => return Err(StitchError::Cancelled),
                // fallback, declared (no pin retry): the certified test
                Ok(None) | Err(_) => {
                    return proved_test((ei, pi), (ej, pj), allowance, mine, budget, stop);
                }
            }
        }
        Ok(Test::Within(most))
    }

    /// The pin's reported gap of two edges it glues (`Stitch::do_stitching_body`, its
    /// `max_edge_gap` from `CurveMaxDistanceBetween`'s precise check): the larger of the two
    /// directed sampled gaps ([`sampled_curve_curve_gap`] under [`CurveGapSamples::Precise`]),
    /// on half of what is left of `budget` as the Prove arm takes it, never above `bound`.
    /// Where a gap cannot be sampled (the share runs out, a distance is not finite, a curve
    /// the foot search refuses) the join's proved `bound` stands, as the Prove arm keeps the
    /// bound its search reached: nothing runs again. Where the join was sampled (`known`)
    /// `bound` is that gap already, both ways, and is reported as it is.
    ///
    /// # Errors
    ///
    /// None of the fork's own: [`StitchError::Exhausted`] when `budget` runs out and
    /// [`StitchError::Cancelled`] when `stop` is set are the value's.
    // the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
    #[allow(clippy::unnecessary_wraps)]
    pub(super) fn joined_gap(
        lic: &Licence<'_>,
        bound: f64,
        known: bool,
        (ei, pi): (&SheetEdge<'_>, &Piece),
        (ej, pj): (&SheetEdge<'_>, &Piece),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Unproved<Result<f64, StitchError>>, core::convert::Infallible> {
        if known {
            return Ok(lic.unproved(Ok(bound)));
        }
        Ok(lic.unproved(larger(lic, bound, (ei, pi), (ej, pj), budget, stop)))
    }

    /// [`joined_gap`]'s value.
    fn larger(
        lic: &Licence<'_>,
        bound: f64,
        (ei, pi): (&SheetEdge<'_>, &Piece),
        (ej, pj): (&SheetEdge<'_>, &Piece),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, StitchError> {
        let mut mine = Budget::new(share(budget, 2));
        let mut most = 0.0_f64;
        for (a, ia, b, ib) in [(ei, pi, ej, pj), (ej, pj, ei, pi)] {
            let r = on_share(&mut mine, budget, |m| {
                sampled_curve_curve_gap(
                    lic,
                    (a.curve, &ia.interval),
                    (b.curve, &ib.interval),
                    CurveGapSamples::Precise,
                    None,
                    m,
                    stop,
                )
            })?;
            match r {
                Ok(Some(g)) => most = most.max(g.mm()),
                Err(CurveError::Stopped) => return Err(StitchError::Cancelled),
                Ok(None) | Err(_) => return Ok(bound),
            }
        }
        Ok(most.min(bound))
    }
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// What the edge stage did: the report's parts.
pub(crate) struct Edges {
    pub(crate) split: Vec<Split>,
    pub(crate) joined: Vec<Joined>,
    pub(crate) left: Vec<Left>,
    /// The joints found that would close a one-sided ring ([`one_sided`]). Where there are any
    /// nothing was joined, and the stitch is to be made again with them apart.
    pub(crate) again: Apart,
}

impl<'a> Build<'a> {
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
        let edges = self.curve_edges(zone, budget)?;
        // A sheet's own pass cuts nothing: its cuts are at other sheets' vertices. Along given
        // seams nothing is cut either: they are whole edges.
        let Cuts {
            made: cuts,
            mut left,
            open,
        } = if self.own || self.seams.is_some() {
            Cuts {
                made: edges.iter().map(|_| Vec::new()).collect(),
                left: Vec::new(),
                open: BTreeMap::new(),
            }
        } else {
            let nodes = self.nodes(zone)?;
            self.cuts(&edges, &nodes, zone, budget, stop)?
        };
        let (pieces, split) = self.cut(&edges, &cuts, zone, warnings, raised)?;
        for p in &pieces {
            let e = edges
                .get(p.edge)
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            self.edge_name.insert(p.at, (e.operand(), e.id));
        }
        let (joined, more, again) =
            self.join(&edges, &pieces, zone, doc, budget, stop, warnings, raised)?;
        // A pair that kept a cut back and that the join left open too is told by the join, and one
        // with both edges closed after all kept back nothing.
        let told: BTreeSet<(EdgeId, Entity)> = more
            .iter()
            .filter_map(|l| match l {
                Left::Undecided { edge, with, .. } => Some((*edge, *with)),
                _ => None,
            })
            .collect();
        let shut: BTreeSet<EdgeId> = joined.iter().map(|j| j.edge).collect();
        let closed = |k: &usize| match (edges.get(*k), cuts.get(*k)) {
            (Some(e), Some(cs)) => {
                cs.is_empty() && (shut.contains(&e.at) || self.draft.edge(e.at).is_none())
            }
            _ => false,
        };
        for (pair, l) in open {
            stop.check()?;
            let again =
                matches!(&l, Left::Undecided { edge, with, .. } if told.contains(&(*edge, *with)));
            if !again && !pair.iter().all(closed) {
                left.push(l);
            }
        }
        left.extend(more);
        left.sort_by(|a, b| {
            a.edge().cmp(&b.edge()).then_with(|| match (a, b) {
                (Left::Undecided { with: x, .. }, Left::Undecided { with: y, .. }) => x.cmp(y),
                (Left::OneSided { with: x, .. }, Left::OneSided { with: y, .. }) => x.cmp(y),
                _ => Ordering::Equal,
            })
        });
        Ok(Edges {
            split,
            joined,
            left,
            again,
        })
    }

    /// Which of the seams given join, in their order: those whose two edges are each other's
    /// only possible partner, and all those of a group of three or more that becomes one edge
    /// ([`Build::crowds`], the radial order included). Read on a draft of the sheets with no
    /// vertex merged, so a group that does not join leaves nothing sewn; the draft is not used
    /// after.
    pub(crate) fn seams_joined(
        &mut self,
        zone: f64,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<bool>, StitchError> {
        let seams = self.seams.unwrap_or_default();
        let edges = self.curve_edges(zone, budget)?;
        let whole: Vec<Vec<Cut>> = edges.iter().map(|_| Vec::new()).collect();
        let (pieces, _) = self.cut(&edges, &whole, zone, &mut Vec::new(), &mut Vec::new())?;
        let pairs = seam_pieces(seams, &edges, &pieces)?;
        let tests = seam_tests(seams, &pairs);
        let maybe = partners(&tests);
        let crowds = self.crowds(&maybe, &tests, &edges, &pieces, doc, budget, stop)?;
        let joined = joined_pairs(&tests, &maybe, &crowds);
        Ok(pairs.iter().map(|p| joined.contains(p)).collect())
    }

    /// The sheets' curve edges as the draft has them.
    fn curve_edges(
        &self,
        zone: f64,
        budget: &mut Budget,
    ) -> Result<Vec<SheetEdge<'a>>, StitchError> {
        let sheets = self.sheets;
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
                    record: edge_reach(&e, None, zone),
                    reach: edge_reach(&e, self.gap, zone),
                    ends: [a?, b?],
                    fins: e.fins().len(),
                    bx,
                });
            }
        }
        Ok(edges)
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
    /// the edge's inside, or of an open edge's within the gap asked for ([`wide`]), found through one
    /// box tree of the edges and proved by [`point_curve_gap`]. A vertex the gap leaves open is [`Left::Undecided`].
    fn cuts(
        &self,
        edges: &[SheetEdge<'_>],
        nodes: &BTreeMap<VertexId, Node>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Cuts, StitchError> {
        // An edge's own box is grown by its record alone.
        let grown = |e: &SheetEdge<'_>| {
            let all = (e.reach > e.record).then(|| e.bx.expanded(e.reach));
            all.flatten().unwrap_or(e.bx)
        };
        let boxes: Vec<Extent3d> = edges.iter().map(grown).collect();
        let tree = BoxTree::new(&boxes);
        let mut near: Vec<Vec<VertexId>> = edges.iter().map(|_| Vec::new()).collect();
        let mut tested = 0usize;
        // One space for every query: the walk's buffers are allocated once, not per vertex.
        let mut space = Overlaps::new();
        for (&v, node) in nodes {
            stop.check()?;
            let q = Extent3d::from_point(node.point).ok_or_else(|| {
                let (operand, vertex) = self.name_vertex(v);
                StitchError::Defect(StitchDefect::Query {
                    operand,
                    at: Entity::Vertex(vertex),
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
                // a vertex is of one body's sheets, and cuts no other's edge
                if node
                    .sheets
                    .first()
                    .is_some_and(|&s| !self.one_body(s, e.sheet))
                {
                    continue;
                }
                if slot.is_empty() {
                    tested += 1;
                }
                slot.push(v);
            }
        }
        self.keep_whole(edges, &mut near, budget, stop)?;
        // Half of what is left goes to the cuts, so the joins after them keep a share.
        let each = share(budget, tested.saturating_mul(2));
        let mut cuts: Vec<Vec<Cut>> = edges.iter().map(|_| Vec::new()).collect();
        let mut left = Vec::new();
        // The cuts across the gap asked for alone, past every record; and which vertex is cut at on
        // which sheet within the records.
        let mut wide: Vec<WideCut> = Vec::new();
        let mut held: BTreeSet<(VertexId, usize)> = BTreeSet::new();
        for (k, ((e, vs), out)) in edges.iter().zip(&near).zip(&mut cuts).enumerate() {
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
                    Test::Open(lower, upper, spent) => left.push(Left::Undecided {
                        edge: e.at,
                        with: Entity::Vertex(*v),
                        lower: mm(lower),
                        upper: mm(upper),
                        allowance: mm(allowance),
                        spent,
                    }),
                    Test::Within(gap) => {
                        if e.fins == 0 {
                            return Err(e.pending(EdgePending::Wire));
                        }
                        let past = gap > node.reach.max(e.record);
                        let at = foot(e.curve, node.point, &e.interval, &mut mine, budget, stop)?;
                        let foot = match at {
                            Ok(Inversion::Inside(f)) => f,
                            Ok(_) if past => continue,
                            Ok(_) => return Err(e.pending(EdgePending::NearEnd)),
                            Err(_) => return Err(e.pending(EdgePending::NurbsFoot)),
                        };
                        let (lo, hi) = (e.interval.min(), e.interval.max());
                        if past && self.near_an_end(e, foot.at, allowance)? {
                            continue;
                        }
                        if !(foot.at > lo && foot.at < hi) {
                            return Err(e.pending(EdgePending::NearEnd));
                        }
                        let cut = Cut {
                            at: foot.at,
                            vertex: *v,
                            gap,
                            far: self.far(e, foot.at, node.point)?,
                        };
                        if past {
                            let foot = e.curve.point(cut.at);
                            wide.push(WideCut {
                                edge: k,
                                away: foot.distance(node.point),
                                foot,
                                cut,
                            });
                        } else {
                            held.insert((*v, e.sheet));
                            out.push(cut);
                        }
                    }
                }
            }
        }
        // Which of them can end a joined piece is asked before the choice and after it: a cut not
        // chosen may have been another's only match.
        let mut open = BTreeMap::new();
        if !wide.is_empty() {
            let m = &mut Meter::new(budget, stop);
            let mut mates = Wide::new(edges, wide.len(), m)?;
            let mut wide = mates.matched(&cuts, wide, m)?;
            let choice = choose(edges, &cuts, &wide, &held, zone, m)?;
            left.extend(mates.ambiguous(&cuts, &wide, &choice.tied, m)?);
            let mut made = choice.made.into_iter().peekable();
            let mut place = 0..;
            wide.retain(|_| {
                made.next_if_eq(&place.next().unwrap_or(usize::MAX))
                    .is_some()
            });
            for w in mates.matched(&cuts, wide, m)? {
                let own = cuts.get_mut(w.edge);
                own.ok_or(StitchError::Defect(StitchDefect::Draft))?
                    .push(w.cut);
            }
            open = mates.into_open();
        }
        Ok(Cuts {
            made: cuts,
            left,
            open,
        })
    }

    /// Takes out of `near`, the vertices each edge may be cut at, those it is not cut at so that
    /// a joint left open stays apart ([`one_sided`]).
    fn keep_whole(
        &self,
        edges: &[SheetEdge<'_>],
        near: &mut [Vec<VertexId>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StitchError> {
        if self.apart.is_empty() {
            return Ok(());
        }
        stop.check()?;
        budget.charge(self.at.len() as u64)?;
        let mut items: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (k, at) in self.at.iter().enumerate() {
            if let Some(v) = at {
                items.entry(*v).or_default().push(k);
            }
        }
        for (e, vs) in edges.iter().zip(near) {
            if vs.is_empty() {
                continue;
            }
            let ends = self.end_items(e)?;
            let of = |v: &VertexId| items.get(v).map_or(&[][..], Vec::as_slice);
            stop.check()?;
            budget.charge(vs.iter().map(|v| of(v).len() as u64).sum())?;
            vs.retain(|v| {
                let here = of(v);
                !self.apart.keeps_whole((e.sheet, e.id), ends, here)
            });
        }
        Ok(())
    }

    /// Whether the point of `e` at `t` is within `by` of a vertex the edge ends at. No cut across a
    /// gap is made there, as the pin makes none (`check_interior_edge`): the piece left over would
    /// be shorter than the gap.
    fn near_an_end(&self, e: &SheetEdge<'_>, t: f64, by: f64) -> Result<bool, StitchError> {
        let p = e.curve.point(t);
        for v in e.ends {
            let v = self.draft.vertex(v);
            let v = v.ok_or(StitchError::Defect(StitchDefect::Draft))?;
            if v.point().distance(p) <= by {
                return Ok(true);
            }
        }
        Ok(false)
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
                    g.accuracy = before.map(Arc::new);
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
            let cut = CutEdge {
                pieces: ids.clone(),
                cuts: cs.iter().map(|c| (c.at, c.vertex)).collect(),
            };
            self.cut_edges.insert((e.operand(), e.id), cut);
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
        let after = Recorded::measured(Length::from_mm(far))
            .map(Arc::new)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let acc = after.acc;
        scx_brep::op::rewrite(&mut rec.accuracy, Some(after));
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
        let after = Recorded::measured(Length::from_mm(far))
            .map(Arc::new)
            .ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let acc = after.acc;
        scx_brep::op::rewrite(&mut rec.accuracy, Some(after));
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
    /// another possible partner; then the groups of three or more ([`Build::crowds`]).
    fn join(
        &mut self,
        edges: &[SheetEdge<'_>],
        pieces: &[Piece],
        zone: f64,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
        warnings: &mut Vec<Warning>,
        raised: &mut Vec<Raise>,
    ) -> Result<(Vec<Joined>, Vec<Left>, Apart), StitchError> {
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
            // the pairs to join are the seams given, already tested, and no other
            if self.seams.is_some() {
                break;
            }
            for (i, js) in candidates(ks, pieces, edges, self.own, budget, &mut space)? {
                lead.entry(i).or_default().extend(js);
            }
        }
        // One more than the leads: a lone lead keeps a part of the budget for the joins after it.
        let each = share(budget, lead.len() + 1);
        let mut tests: Vec<(usize, usize, Test, f64)> = Vec::new();
        // The marks of the sampled join tests (`Owed::JoinMatch`), by pair.
        let mut matches: BTreeMap<(usize, usize), Mark> = BTreeMap::new();
        // The pairs whose ends were merged, to be joined to the last one.
        let mut owed: Option<BTreeSet<(usize, usize)>> = None;
        if let Some(seams) = self.seams {
            let pairs = seam_pieces(seams, edges, pieces)?;
            tests = seam_tests(seams, &pairs);
            for (m, &p) in seams.iter().zip(&pairs) {
                if let Some(mark) = m.mark {
                    matches.insert(p, mark);
                }
            }
            let joins = seams.iter().zip(&pairs).filter(|(m, _)| m.joins);
            owed = Some(joins.map(|(_, &p)| p).collect());
            tests.retain(|&(i, j, ..)| !self.stays_open(edges, pieces, i, j));
        }
        for (&i, js) in &lead {
            stop.check()?;
            let mut mine = Budget::new(each);
            for &j in js {
                let (Some(pi), Some(pj)) = (pieces.get(i), pieces.get(j)) else {
                    continue;
                };
                let (ei, ej) = (edge(pi)?, edge(pj)?);
                if self.stays_open(edges, pieces, i, j) {
                    continue;
                }
                let allowance = ei.reach.max(ej.reach);
                let (both, mark) = pair_test(
                    self.proofs,
                    (ei, pi),
                    (ej, pj),
                    allowance,
                    &mut mine,
                    budget,
                    stop,
                )?;
                if let Some(m) = mark {
                    matches.insert((i, j), m);
                }
                tests.push((i, j, both, allowance));
            }
        }
        // Each piece's possible partners: proved within, or open.
        let maybe = partners(&tests);
        let alone = |k: usize| maybe.get(&k).is_some_and(|v| v.len() == 1);
        let mut left = Vec::new();
        let mut heap = BinaryHeap::new();
        for &(i, j, t, allowance) in &tests {
            match t {
                Test::Within(gap) if alone(i) && alone(j) => {
                    heap.push(Reverse((order_key(gap), i, j, order_key(allowance))));
                }
                Test::Beyond | Test::Within(_) => {}
                Test::Open(lower, upper, spent) => {
                    let (Some(pi), Some(pj)) = (pieces.get(i), pieces.get(j)) else {
                        continue;
                    };
                    left.push(Left::Undecided {
                        edge: pi.at.min(pj.at),
                        with: Entity::Edge(pi.at.max(pj.at)),
                        lower: mm(lower),
                        upper: mm(upper),
                        allowance: mm(allowance),
                        spent,
                    });
                }
            }
        }
        let crowds = self.crowds(&maybe, &tests, edges, pieces, doc, budget, stop)?;
        if let Some(want) = self.ask_bodies {
            let zone = doc.resolution().zone().mm();
            self.bodies =
                self.bodies(&maybe, &tests, &crowds, edges, pieces, zone, budget, stop)?;
            // the lines stay open in this stitch, which such a caller would refuse
            if self.bodies.is_some() && want == Want::Solid {
                return Ok((Vec::new(), left, Apart::default()));
            }
        }
        // The same tests on the same curves decide the same joins as before the vertices were
        // merged ([`Build::seams_joined`]): anything else would leave a sheet half sewn.
        if owed.is_some_and(|o| o != joined_pairs(&tests, &maybe, &crowds)) {
            return Err(StitchError::Defect(StitchDefect::Draft));
        }
        if self.one_sided == OneSided::LeaveOpen {
            let pair =
                |&(i, j, t, _): &PairTest| matches!(t, Test::Within(_)) && alone(i) && alone(j);
            let all = (edges, pieces);
            let open = self.ring_closers(&tests, pair, all, zone, budget, stop)?;
            if !open.is_empty() {
                let mut apart = self.apart_for(&open, &tests, all, budget, stop)?;
                let of_open = matches
                    .iter()
                    .filter(|&(&(i, j), _)| open.contains(&paired(i, j)));
                apart.marks.extend(of_open.map(|(_, &m)| m));
                return Ok((Vec::new(), Vec::new(), apart));
            }
            left.extend(self.left_open(edges, pieces, budget, stop)?);
        }
        let crowded: BTreeSet<usize> = crowds
            .iter()
            .flat_map(|c| c.order.iter().copied())
            .collect();
        for (&k, partners) in &maybe {
            if partners.len() > 1 && !crowded.contains(&k) {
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
            let bound = f64::from_bits(key);
            let mut marks: Vec<Mark> = matches.remove(&(i, j)).into_iter().collect();
            let known = !marks.is_empty();
            let (gap, mark) =
                joined_gap(self.proofs, bound, known, (ei, pi), (ej, pj), budget, stop)?;
            marks.extend(mark);
            let near = f64::from_bits(allowance) + gone.0.reach;
            let (s, sides) = self.glue(keep, gone, near, doc, budget, stop, warnings, raised)?;
            for pair in sides {
                let [a, b] = pair;
                shells.join(a, b);
            }
            warnings.push(Warning {
                entity: Entity::Edge(s),
                kind: WarningKind::Coincident,
            });
            joined.push(Joined {
                edge: s,
                gap: mm(gap),
                marks,
            });
        }
        for c in &crowds {
            stop.check()?;
            let (&lead, rest) = c
                .order
                .split_first()
                .ok_or(StitchError::Defect(StitchDefect::Draft))?;
            let piece = |k: usize| {
                let p = pieces
                    .get(k)
                    .ok_or(StitchError::Defect(StitchDefect::Draft))?;
                Ok::<_, StitchError>((edge(p)?, p))
            };
            let keep = piece(lead)?;
            // The widest gap from the kept piece, each read as a pair's is. One proof is owed
            // for it, however many of them were sampled.
            let (mut widest, mut owed) = (0.0f64, None);
            for (&k, &(bound, allowance)) in rest.iter().zip(&c.gaps) {
                let gone = piece(k)?;
                let known = matches.contains_key(&paired(lead, k));
                let (gap, mark) = joined_gap(self.proofs, bound, known, keep, gone, budget, stop)?;
                widest = widest.max(gap);
                owed = owed.or(mark);
                let near = allowance + gone.0.reach;
                let (_, sides) =
                    self.glue(keep, gone, near, doc, budget, stop, warnings, raised)?;
                for pair in sides {
                    let [a, b] = pair;
                    shells.join(a, b);
                }
            }
            // The decisions of all its pairs, those between two of the others too.
            let mut marks = Vec::new();
            for (n, &i) in c.order.iter().enumerate() {
                stop.check()?;
                for &j in c.order.iter().skip(n + 1) {
                    marks.extend(matches.remove(&paired(i, j)));
                }
            }
            marks.extend(owed);
            warnings.push(Warning {
                entity: Entity::Edge(keep.1.at),
                kind: WarningKind::Coincident,
            });
            joined.push(Joined {
                edge: keep.1.at,
                gap: mm(widest),
                marks,
            });
        }
        self.merge_shells(&shells)?;
        // a pair the sampled test kept apart, or joined but left: the body owes the decision
        self.marks.extend(matches.into_values());
        // and those that chose a joint left open, in a pass before this
        self.marks.extend(self.apart.marks.iter().copied());
        joined.sort_by_key(|j| j.edge);
        Ok((joined, left, Apart::default()))
    }

    /// Whether the edges of pieces `i` and `j` stay open beside each other ([`one_sided`]).
    fn stays_open(&self, edges: &[SheetEdge<'_>], pieces: &[Piece], i: usize, j: usize) -> bool {
        let part = |k: usize| {
            let p = pieces.get(k)?;
            let e = edges.get(p.edge)?;
            Some(((e.sheet, e.id), p.interval))
        };
        !self.apart.is_empty()
            && matches!((part(i), part(j)), (Some(a), Some(b)) if self.apart.parts_open(a, b))
    }

    /// The groups of three or more pieces that become one edge (row PF6623): every pair of the
    /// group proved within coincidence, every face at them a sheet's in one region, and the
    /// faces' radial order about the curve proved. The edge then has all their faces, as a
    /// stitch of the same sheets in two steps gives, whatever order the sheets come in. Read
    /// from the pieces before anything is joined.
    ///
    /// The pin's manifold gluing (`glue_edges_at_vertex`) joins two of them and leaves the
    /// others' edges lying on the joined one: two edges in one place, which the body check
    /// finds.
    ///
    /// Any other group is no crowd and stays [`Left::Ambiguous`]: a chain of partners whose
    /// ends are apart, a pair undecided, faces that leave the curve alike (sheets lying on
    /// each other) or a curve that stands still where they are read, or a solid's edge.
    ///
    /// The order is read again once the uses are on the kept edge ([`Self::radial`]), whose
    /// tangent, projected pcurves and accuracy, perhaps raised, decide it. Should that tie
    /// where this did not, the stitch is refused there ([`EdgePending::Radial`]): this order
    /// is not kept in its place, and no part of the group is tried.
    #[allow(clippy::too_many_arguments)]
    fn crowds(
        &self,
        maybe: &BTreeMap<usize, Vec<usize>>,
        tests: &[(usize, usize, Test, f64)],
        edges: &[SheetEdge<'_>],
        pieces: &[Piece],
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Crowd>, StitchError> {
        let lost = || StitchError::Defect(StitchDefect::Draft);
        if maybe.values().all(|v| v.len() < 2) {
            return Ok(Vec::new());
        }
        let mut within: BTreeMap<(usize, usize), (f64, f64)> = BTreeMap::new();
        for &(i, j, t, allowance) in tests {
            if let Test::Within(gap) = t {
                within.insert(paired(i, j), (gap, allowance));
            }
        }
        let piece = |k: usize| {
            let p = pieces.get(k).ok_or_else(lost)?;
            Ok::<_, StitchError>((edges.get(p.edge).ok_or_else(lost)?, p))
        };
        let mut out = Vec::new();
        let mut seen: BTreeSet<usize> = BTreeSet::new();
        for (&k, partners) in maybe {
            stop.check()?;
            if partners.len() < 2 || seen.contains(&k) {
                continue;
            }
            let mut order: Vec<usize> = partners.clone();
            order.push(k);
            order.sort_unstable();
            order.dedup();
            // Every member partner of all the others, and of nothing else.
            let mut whole = order
                .iter()
                .all(|m| maybe.get(m).is_some_and(|v| v.len() + 1 == order.len()));
            for (n, &i) in order.iter().enumerate() {
                if !whole {
                    break;
                }
                stop.check()?;
                whole = order
                    .iter()
                    .skip(n + 1)
                    .all(|&j| within.contains_key(&paired(i, j)));
            }
            if !whole {
                continue;
            }
            seen.extend(&order);
            let held = order
                .iter()
                .map(|&m| piece(m))
                .collect::<Result<Vec<_>, _>>()?;
            if !self.sheets_in_one_region(&held)? {
                continue;
            }
            let mut by: Vec<(usize, _)> = order.iter().copied().zip(held).collect();
            by.sort_by(|a, b| keep_order(a.1, b.1));
            let Some(&(lead, keep)) = by.first() else {
                continue;
            };
            let mid = keep.1.interval.mid();
            let at = keep.0.curve.point(mid);
            let mut ways = vec![Coincident::new(keep.1.at, mid)];
            let mut mine = Budget::new(share(budget, 1));
            for &(_, gone) in by.iter().skip(1) {
                let on = foot(gone.0.curve, at, &gone.1.interval, &mut mine, budget, stop)?;
                let (Ok(Inversion::Inside(f)), Ok(against)) = (on, self.against(keep, gone)) else {
                    break;
                };
                ways.push(Coincident::new(gone.1.at, f.at).against(against));
            }
            if ways.len() < by.len()
                || !order_proved(&self.draft, &ways, doc.resolution().zone().mm())?
            {
                continue;
            }
            let order: Vec<usize> = by.iter().map(|b| b.0).collect();
            let gaps = order
                .iter()
                .skip(1)
                .map(|&k| within.get(&paired(lead, k)).copied().ok_or_else(lost))
                .collect::<Result<_, _>>()?;
            out.push(Crowd { order, gaps });
        }
        Ok(out)
    }

    /// Whether `gone` runs against `keep`. A seam's edges run the same way ([`Seam`]), which a
    /// draft with their ends not merged yet does not show.
    fn against(
        &self,
        keep: (&SheetEdge<'_>, &Piece),
        gone: (&SheetEdge<'_>, &Piece),
    ) -> Result<bool, StitchError> {
        if self.seams.is_some() && keep.1.ends[0] != keep.1.ends[1] {
            return Ok(false);
        }
        runs_against(keep, gone)
    }

    /// Whether every face at the pieces is a sheet's, both its sides in one shell, and all
    /// their shells are in one region that is not solid.
    fn sheets_in_one_region(&self, held: &[(&SheetEdge<'_>, &Piece)]) -> Result<bool, StitchError> {
        let lost = || StitchError::Defect(StitchDefect::Draft);
        let mut one = None;
        for (_, p) in held {
            let e = self.draft.edge(p.at).ok_or_else(lost)?;
            if e.fins().len() == 0 {
                return Ok(false);
            }
            for fin in e.fins() {
                let [a, b] = self.draft.face(fin.face).ok_or_else(lost)?.record().sides;
                let region = self.draft.shell(a).ok_or_else(lost)?.record().region;
                let solid = self.draft.region(region).ok_or_else(lost)?.record().solid;
                if a != b || solid || *one.get_or_insert(region) != region {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Every face's sides and every wire and lone vertex moved to its shell's class's
    /// least shell, and the others removed: the joined sheets are one shell each.
    fn merge_shells(&mut self, shells: &Shells) -> Result<(), StitchError> {
        if shells.keys().next().is_none() {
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
        for gone in shells.keys() {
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
    /// stay as they are (row PF2024); so do those on an offset face whose images follow
    /// `keep`'s curve ([`Self::followed`], row PF7493).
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
        let reversed = runs_against((ek, pk), (eg, pg))?;
        let mut faces: Vec<FaceId> = fa.iter().map(|f| f.face).collect();
        faces.sort_unstable();
        faces.dedup();
        let same = !reversed && ek.curve == eg.curve && pk.interval == pg.interval;
        let zone = doc.resolution().zone().mm();
        let mut followed = BTreeMap::new();
        if !same && !reversed && pk.interval == pg.interval {
            for &f in &faces {
                if let Some(far) = self.followed(f, a, (ek, pk), near, zone, budget, stop)? {
                    followed.insert(f, far);
                }
            }
        }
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
        if same {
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
        let mut worst: Option<f64> = followed.values().copied().reduce(f64::max);
        faces.retain(|f| !followed.contains_key(f));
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
        // A search the budget ended says nothing of the curve and the face.
        let exhausted = |c: &PcurveWriteError| match c {
            PcurveWriteError::Gap {
                cause:
                    GapError::Undecided {
                        why: Short::Exhausted(x),
                        ..
                    },
                ..
            }
            | PcurveWriteError::Fit {
                cause: FitCause::Exhausted(x),
                ..
            } => Some(StitchError::from(*x)),
            _ => None,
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
                // the fitting writer fits one (BR9), its certified gap the bound. It stands off
                // the face by as much as the join proved, which may be past its own record
                // (a circle on a wall whose foot is a closed spline beside it, PF12940).
                Err(PcurveWriteError::NeedsFit { .. } | PcurveWriteError::OffSurface { .. }) => {
                    self.draft
                        .write_pcurves_fitting_within(
                            f,
                            (s, Length::from_mm(near)),
                            &doc,
                            Proofs::Prove,
                            budget,
                            stop,
                        )
                        .map_err(|cause| match cause {
                            PcurveWriteError::Fit {
                                cause: FitCause::Exhausted(spent),
                                ..
                            } => spent.into(),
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
                    if let Some(spent) = exhausted(&cause) {
                        return Err(spent);
                    }
                    return Err(StitchError::Defect(StitchDefect::Pcurve { face: f, cause }));
                }
            };
            for g in gaps {
                worst = Some(worst.map_or(g, |w| w.max(g)));
            }
        }
        if let Some(far) = worst {
            self.raise_edge(s, far, zone, warnings, raised)?;
        }
        if radial {
            return self.radial((ek, eg), s, zone);
        }
        Ok((s, vec![[s0, s1]]))
    }

    /// The uses of the draft edge `a` on the face `f` kept for `keep`'s curve: on an offset
    /// surface each pcurve of `a` whose image stays within `near` of that curve, parameter by
    /// parameter, is its trim still, with the certified gap as its bound, and the largest gap
    /// is returned. `None`, the face unchanged, where the face is another kind or a use is not
    /// proved so. The pin's glue keeps the deleted edge's trims (`edit_glue_edges`). Written
    /// anew they would be the curve's drop onto the surface, which finds one of a closed
    /// surface's two ends for both sides of its seam, and a procedural offset records no
    /// closure to tell them by (row PF7493).
    // perf: one gap search a use, in place of the drop and the fit
    #[allow(clippy::too_many_arguments)]
    fn followed(
        &mut self,
        f: FaceId,
        a: EdgeId,
        (keep, piece): (&SheetEdge<'_>, &Piece),
        near: f64,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, StitchError> {
        let defect = || StitchError::Defect(StitchDefect::Draft);
        let face = self.draft.face(f).ok_or_else(defect)?;
        let offset = matches!(face.surface(), Surface::Procedural(p)
            if matches!(p.definition(), Definition::Offset(_)));
        if !offset {
            return Ok(None);
        }
        let aim = Aim::Bound {
            allowance: near,
            width: zone / 64.0,
        };
        let mut bounds = Vec::new();
        let mut far = 0.0_f64;
        let uses = face.record().loops.iter().flat_map(|l| &l.uses);
        for u in uses.filter(|u| u.edge == a) {
            let UseGeom::Pcurve { curve, .. } = &u.geom else {
                return Ok(None);
            };
            let found = pcurve_edge_gap(
                face.surface(),
                curve,
                keep.curve,
                &piece.interval,
                aim,
                budget,
                stop,
            );
            let gap = match found {
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(StitchError::Cancelled),
                Ok(gap) | Err(GapError::Undecided { reached: gap, .. }) => gap.upper(),
                Err(_) => return Ok(None),
            };
            let (true, Some(rec)) = (
                gap <= near,
                Recorded::certified(
                    Claim::PcurveOnSurface,
                    Method::Interval,
                    Length::from_mm(gap),
                ),
            ) else {
                return Ok(None);
            };
            far = far.max(gap);
            bounds.push(Arc::new(rec));
        }
        self.draft
            .edit_face(f, |rec| {
                let uses = rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut());
                for (u, b) in uses.filter(|u| u.edge == a).zip(bounds) {
                    u.bound = Some(b);
                }
            })
            .ok_or_else(defect)?;
        Ok(Some(far))
    }

    /// The joined edge `s` of more than two fins put in radial order
    /// ([`Draft::order_fins`](scx_brep::Draft::order_fins)), with the shells that meet
    /// across each sector between two fins: a sector is one piece of space, so they are one
    /// shell (the pin's `edit_glue_edges` merging the shells about a glued edge).
    ///
    /// # Errors
    ///
    /// [`EdgePending::Radial`] where two faces leave the edge alike to second order or its
    /// curve stands still at its middle (no order is proved); [`StitchRefusal::RegionsMeet`] where a sector lies between shells of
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
                FinOrderError::Tied { .. } | FinOrderError::Still { .. } => {
                    ek.pending(EdgePending::Radial)
                }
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

/// Three or more pieces that become one edge ([`Build::crowds`]).
struct Crowd {
    /// The kept piece, then the others, in [`keep_order`].
    order: Vec<usize>,
    /// Each of the others' gap from the kept piece its join was decided by, and the allowance
    /// it is within.
    gaps: Vec<(f64, f64)>,
}

/// The pair of pieces each of the seams given names, every edge being one whole piece.
fn seam_pieces(
    seams: &[Met],
    edges: &[SheetEdge<'_>],
    pieces: &[Piece],
) -> Result<Vec<(usize, usize)>, StitchError> {
    let draft = || StitchError::Defect(StitchDefect::Draft);
    let mut at: BTreeMap<(usize, EdgeId), usize> = BTreeMap::new();
    for (k, p) in pieces.iter().enumerate() {
        let e = edges.get(p.edge).ok_or_else(draft)?;
        at.insert((e.sheet, e.id), k);
    }
    seams
        .iter()
        .map(|m| {
            let [a, b] = m.seam.keys().map(|k| at.get(&k).copied());
            Ok(paired(a.ok_or_else(draft)?, b.ok_or_else(draft)?))
        })
        .collect()
}

/// A pair of pieces, what its gap test proved, and the allowance it was held to.
type PairTest = (usize, usize, Test, f64);

/// The tests of the seams given ([`met_seams`]) as tests of the `pairs` of pieces they name.
fn seam_tests(seams: &[Met], pairs: &[(usize, usize)]) -> Vec<PairTest> {
    let mut tests: Vec<PairTest> = seams
        .iter()
        .zip(pairs)
        .map(|(m, &(i, j))| (i, j, m.test, m.allowance))
        .collect();
    tests.sort_by_key(|&(i, j, ..)| (i, j));
    tests
}

/// Each piece's possible partners: proved within, or open.
fn partners(tests: &[PairTest]) -> BTreeMap<usize, Vec<usize>> {
    let mut maybe: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &(i, j, t, _) in tests {
        if !matches!(t, Test::Beyond) {
            maybe.entry(i).or_default().push(j);
            maybe.entry(j).or_default().push(i);
        }
    }
    maybe
}

/// The pairs that become one edge: two pieces proved within that are each other's only
/// possible partner, and every pair of a crowd.
fn joined_pairs(
    tests: &[PairTest],
    maybe: &BTreeMap<usize, Vec<usize>>,
    crowds: &[Crowd],
) -> BTreeSet<(usize, usize)> {
    let alone = |k: usize| maybe.get(&k).is_some_and(|v| v.len() == 1);
    let mut out: BTreeSet<(usize, usize)> = tests
        .iter()
        .filter(|&&(i, j, t, _)| matches!(t, Test::Within(_)) && alone(i) && alone(j))
        .map(|&(i, j, ..)| paired(i, j))
        .collect();
    for c in crowds {
        for (n, &i) in c.order.iter().enumerate() {
            out.extend(c.order.iter().skip(n + 1).map(|&j| paired(i, j)));
        }
    }
    out
}

/// The pair of pieces `i` and `j` as the join tests name it: the lesser first.
fn paired(i: usize, j: usize) -> (usize, usize) {
    (i.min(j), i.max(j))
}

/// Whether the faces at `ways`, edges about to be one, have a proved radial order: not where
/// two leave alike or a curve stands still there.
///
/// # Errors
///
/// [`StitchDefect::Draft`] for a draft not ready to order, at any of the edges.
fn order_proved(
    draft: &scx_brep::Draft,
    ways: &[Coincident],
    zone: f64,
) -> Result<bool, StitchError> {
    match draft.radial_order_across(ways, zone) {
        Ok(_) => Ok(true),
        Err(FinOrderError::Tied { .. } | FinOrderError::Still { .. }) => Ok(false),
        Err(_) => Err(StitchError::Defect(StitchDefect::Draft)),
    }
}

/// Whether the piece `gone` runs against the coincident piece `keep`: by their ends, or for a
/// closed edge by its direction at its vertex.
///
/// # Errors
///
/// [`EdgePending::Direction`] for a closed edge whose directions there are neither alike nor
/// opposite.
fn runs_against(
    (ek, pk): (&SheetEdge<'_>, &Piece),
    (eg, pg): (&SheetEdge<'_>, &Piece),
) -> Result<bool, StitchError> {
    if pk.ends[0] != pk.ends[1] {
        return Ok(pk.ends[0] != pg.ends[0]);
    }
    let dir = |e: &SheetEdge<'_>, p: &Piece| e.curve.tangent_dir(p.interval.min(), Approach::Above);
    match (dir(ek, pk), dir(eg, pg)) {
        (Some(x), Some(y)) if x.dot(*y) > 0.5 => Ok(false),
        (Some(x), Some(y)) if x.dot(*y) < -0.5 => Ok(true),
        _ => Err(ek.pending(EdgePending::Direction)),
    }
}

/// The shells joins put together: each class led by its least shell.
type Shells = Sets<ShellId>;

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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_brep::{Draft, EdgeUse, FaceRecord, LoopRecord, ShellRecord, VertexRecord};
    use scx_curve::Line;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Plane, Surface};

    use super::*;

    /// Triangles on edges of their own along `x` from 0 to 1, each leaving it toward the
    /// `(y, z)` of `out`: the draft, the edges at their middles and the faces.
    fn triangles(out: &[(f64, f64)]) -> (Draft, Vec<Coincident>, Vec<FaceId>) {
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let (mut ways, mut faces) = (Vec::new(), Vec::new());
        for &(y, z) in out {
            let p = [
                Point3::ORIGIN,
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.5, y, z),
            ];
            let vs = p.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
            let es = [0, 1, 2].map(|i| {
                let j = (i + 1) % 3;
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::new(p[i], p[j] - p[i]).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                d.add_edge(EdgeGeom::new(shape, [vs[i], vs[j]])).unwrap()
            });
            let uses = es.map(|e| EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::ORIGIN)));
            let frame = Frame::new(p[0], Vec3::X.cross(p[2] - p[0]), Vec3::X).unwrap();
            let f = d
                .add_face(FaceRecord::new(
                    Surface::Plane(Plane::new(frame)),
                    [shell, shell],
                    vec![LoopRecord::new(uses.to_vec())],
                ))
                .unwrap();
            d.write_pcurves(f, &Document::default()).unwrap();
            ways.push(Coincident::new(es[0], 0.5));
            faces.push(f);
        }
        (d, ways, faces)
    }

    const ZONE: f64 = 1e-5;
    const TEE: [(f64, f64); 3] = [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0)];

    #[test]
    fn a_group_is_admitted_only_with_its_order_proved() {
        let (d, ways, _) = triangles(&TEE);
        assert_eq!(order_proved(&d, &ways, ZONE), Ok(true));
        let (d, ways, _) = triangles(&[TEE[0], TEE[1], TEE[0]]);
        assert_eq!(order_proved(&d, &ways, ZONE), Ok(false), "two leave alike");
    }

    /// A face with no pcurve on its edge cannot be ordered: a defect whichever edge it is at,
    /// not only the kept one.
    #[test]
    fn a_missing_pcurve_at_any_of_the_edges_is_a_defect() {
        for bad in 0..3 {
            let (mut d, ways, faces) = triangles(&TEE);
            d.edit_face(faces[bad], |rec| {
                rec.loops[0].uses[0].geom = UseGeom::Point(Point2::ORIGIN);
            })
            .unwrap();
            assert_eq!(
                order_proved(&d, &ways, ZONE),
                Err(StitchError::Defect(StitchDefect::Draft)),
                "edge {bad}"
            );
        }
    }

    /// A curve with an empty span at its middle (both its ends one point) is a
    /// valid curve with no direction there: no order is proved, and it is no defect.
    #[test]
    fn a_curve_standing_still_at_any_of_the_edges_has_no_proved_order() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.4, 0.6, 1.0, 1.0]).unwrap();
        let points = [0.0, 0.5, 0.5, 1.0].map(|x| [x, 0.0, 0.0]).to_vec();
        let still = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        for at in 0..3 {
            let (mut d, ways, faces) = triangles(&TEE);
            let edge = d.face(faces[at]).unwrap().record().loops[0].uses[0].edge;
            d.edge_mut(edge).unwrap().shape = EdgeShape::Curve {
                curve: still.clone(),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            assert_eq!(order_proved(&d, &ways, ZONE), Ok(false), "edge {at}");
        }
    }

    /// A flat sheet in `z = 0` of the polygon `p`, each side a line over 0 to 1.
    fn polygon(p: &[[f64; 2]]) -> Brep {
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let p: Vec<Point3> = p.iter().map(|p| Point3::new(p[0], p[1], 0.0)).collect();
        let vs: Vec<_> = p
            .iter()
            .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
            .collect();
        let uses = (0..p.len())
            .map(|i| {
                let j = (i + 1) % p.len();
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::new(p[i], p[j] - p[i]).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let e = d.add_edge(EdgeGeom::new(shape, [vs[i], vs[j]])).unwrap();
                EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::ORIGIN))
            })
            .collect();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let f = d
            .add_face(FaceRecord::new(
                Surface::Plane(Plane::new(frame)),
                [shell, shell],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
        d.write_pcurves(f, &Document::default()).unwrap();
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// The items of `sheets` within `gap`, and where each sheet's start.
    fn items(sheets: &[&Brep], gap: f64) -> (Vec<Item>, Vec<usize>) {
        let (mut items, mut start) = (Vec::new(), Vec::new());
        for (i, s) in (0..).zip(sheets) {
            start.push(items.len());
            items.extend(s.vertices().map(|v| Item {
                operand: Operand::from_raw(i),
                vertex: v.id(),
                point: v.point(),
                reach: gap,
            }));
        }
        start.push(items.len());
        (items, start)
    }

    const GAP: f64 = 1.0 / 8192.0;
    const OVER: f64 = 1.0 / 1_099_511_627_776.0;

    /// Facing sides of two edges each: the lower ones [`GAP`] / 2 apart at the bottom and
    /// [`GAP`] in the middle, the upper ones [`GAP`] apart and out of line by [`OVER`] at the
    /// top, which rounding hides. `reversed` mirrors them, the vertices in the other order.
    fn chains(reversed: bool) -> [Brep; 2] {
        [
            [
                [0.0, -1.0],
                [0.0, 0.0],
                [0.0, 1.0],
                [-1.0, 1.0],
                [-1.0, -1.0],
            ],
            [
                [1.0, -1.0],
                [1.0, 1.0],
                [GAP, 1.0 + OVER],
                [GAP, 0.0],
                [GAP / 2.0, -1.0],
            ],
        ]
        .map(|mut p| {
            if reversed {
                p.reverse();
                p = p.map(|[x, y]| [x, -y]);
            }
            polygon(&p)
        })
    }

    /// The lower side fits, its bottom plainly within, so the middle pair stays although the
    /// upper side speaks against it; only the top pair goes (#2386).
    #[test]
    fn a_side_that_fits_keeps_an_end_its_neighbour_does_not() {
        for reversed in [false, true] {
            let [a, b] = chains(reversed);
            for sheets in [[&a, &b], [&b, &a]] {
                let (items, start) = items(&sheets, GAP);
                let ix = Index {
                    items: &items,
                    start: &start,
                    group_of: Vec::new(),
                };
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut pairs = crate::points::pairs(&items, &mut budget, &stop).unwrap();
                assert_eq!(pairs.len(), 3, "bottom, middle and top enter");
                match_ends_at_limit(&sheets, &ix, &mut pairs, GAP, &mut budget, &stop).unwrap();
                let mut ys: Vec<f64> = pairs
                    .iter()
                    .map(|&(i, _)| {
                        if reversed {
                            -items[i].point.y
                        } else {
                            items[i].point.y
                        }
                    })
                    .collect();
                ys.sort_by(f64::total_cmp);
                assert_eq!(ys, [-1.0, 0.0], "reversed {reversed}");
            }
        }
    }

    /// Two squares [`GAP`] apart: each of the four walks is charged to the last step and no
    /// further, and stops where it is asked to, whether or not anything is found.
    #[test]
    fn the_walk_at_the_limit_is_charged_and_stopped_at_every_step() {
        let a = polygon(&[[-1.0, 0.0], [0.0, 0.0], [0.0, 1.0], [-1.0, 1.0]]);
        let b = polygon(&[[GAP, 0.0], [1.0, 0.0], [1.0, 1.0], [GAP, 1.0]]);
        let sheets = [&a, &b];
        let (items, start) = items(&sheets, GAP);
        let ix = Index {
            items: &items,
            start: &start,
            group_of: Vec::new(),
        };
        let clear = Stop::new();
        let found = crate::points::pairs(&items, &mut Budget::unlimited(), &clear).unwrap();
        let run = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let mut pairs = found.clone();
            match_ends_at_limit(&sheets, &ix, &mut pairs, GAP, &mut budget, stop)
                .map(|()| (pairs, budget.used()))
        };
        // Two pairs; at each two edges a vertex, and two by two sides.
        let work = 2 * (1 + 2 + 2 + 4);
        assert_eq!(run(work, &clear), Ok((found.clone(), work)));
        for short in 0..work {
            assert!(
                matches!(run(short, &clear), Err(StitchError::Exhausted { .. })),
                "{short}"
            );
        }
        let set = Stop::new();
        set.set();
        // Pairs that ask nothing (each vertex with itself), and sides that find nothing.
        let mut idle = vec![(0, 0); 3];
        let on = |pairs: &mut Vec<_>, limit, stop: &Stop| {
            match_ends_at_limit(&sheets, &ix, pairs, GAP, &mut Budget::new(limit), stop)
        };
        assert_eq!(on(&mut idle, 3, &set), Err(StitchError::Cancelled));
        assert!(matches!(
            on(&mut idle, 2, &clear),
            Err(StitchError::Exhausted { .. })
        ));
        assert_eq!(on(&mut idle, 3, &clear), Ok(()));

        // Edges the gap does not govern are paid for as they are passed: the last of them runs
        // the grant out, and a stop set as the second is read is seen there.
        let (from, v) = (&items[0], a.vertex(items[0].vertex).unwrap());
        let mut sides = Vec::new();
        let small = GAP / 2.0;
        let mut short = Budget::new(1);
        assert!(matches!(
            open_sides(v.edges(), from, &ix, small, &mut sides, &mut short, &clear),
            Err(StitchError::Exhausted { .. })
        ));
        let (stop, mut seen) = (Stop::new(), 0);
        let edges = v.edges().chain(v.edges()).inspect(|_| {
            seen += 1;
            if seen == 2 {
                stop.set();
            }
        });
        let mut budget = Budget::unlimited();
        assert_eq!(
            open_sides(edges, from, &ix, small, &mut sides, &mut budget, &stop),
            Err(StitchError::Cancelled)
        );
        assert_eq!((sides.len(), budget.used()), (0, 2));

        // Two sides against two: the last runs the grant out, and a stop is seen at the first.
        open_sides(v.edges(), from, &ix, GAP, &mut sides, &mut budget, &clear).unwrap();
        let mut votes = Votes::default();
        let both = (sides.as_slice(), sides.as_slice());
        assert_eq!(sides.len(), 2);
        assert_eq!(
            votes.of((0, 0), both, &ix, GAP, &mut Budget::unlimited(), &set),
            Err(StitchError::Cancelled)
        );
        assert!(matches!(
            votes.of((0, 0), both, &ix, GAP, &mut Budget::new(3), &clear),
            Err(StitchError::Exhausted { .. })
        ));
    }
}
