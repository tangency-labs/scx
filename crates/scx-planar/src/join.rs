// Written for solidcorex. Apache-2.0.
//! End-joining and simplifying: the step between a reader's loose pieces and
//! [`Region::new`](crate::Region::new) (research 79 DX9).
//!
//! [`join`] takes pieces (lines, arcs, whole circles) in no order and either direction, and
//! chains those whose ends lie within a stated gap, the resolution ([`Resolution`]: how
//! close two places must be to be one). Every join is reported with its gap, so a caller
//! sees how far each end moved. The ends of a join are made one point, their midpoint, so a
//! chain's joints are exact and a closed chain closes at any resolution.
//!
//! [`simplify`] replaces each run of lines that meet end to end by the fewest lines that
//! keep every point of the run within a stated distance (Douglas-Peucker). Arcs and circles
//! are kept as they are and end a run.
//!
//! | solidcore at the pin (`sketch_import.rs`) | here |
//! |---|---|
//! | a fixed 1e-4 mm default, clamped to `1e-9..10`, inside the application | the gap is the caller's [`Resolution`], with no default or clamp here |
//! | ends merged as the points of a sketch, the join not reported | each join a [`Join`] with its two ends, its gap and its point |
//! | `simplify_lines`: run vertices met within the join tolerance | joints are exact after [`join`]; a run goes on only through a shared point |
//! | a work budget that keeps an over-long run as drawn, noted as a warning | the same budget, as [`Simplified::complete`] |

use core::convert::Infallible;
use core::fmt;
use std::collections::BTreeMap;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::line::segment_point_distance_2d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;

use crate::Segment;
use crate::region::scan;

/// Which end of a piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PieceEnd {
    /// Where the piece starts.
    Start,
    /// Where the piece ends.
    End,
}

/// One end of one input piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EndRef {
    /// The piece, by its index in the input.
    pub piece: usize,
    /// Its end.
    pub end: PieceEnd,
}

/// Two ends made one point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Join {
    /// The lesser end (by piece, then start before end).
    pub a: EndRef,
    /// The greater end.
    pub b: EndRef,
    /// The distance between the two ends as given, rounded (at most the gap).
    pub gap: f64,
    /// The point they were made: the midpoint of the two ends.
    pub at: Point2,
}

/// One input piece as placed in a chain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Member {
    /// The piece, by its index in the input.
    pub piece: usize,
    /// Whether the chain runs it from its end to its start.
    pub reversed: bool,
}

/// Pieces joined end to end.
#[derive(Debug, Clone, PartialEq)]
pub struct Chain {
    /// The segments in order, each starting exactly where the one before ends, and (when
    /// `closed`) the last ending where the first starts. Moved ends are the join points.
    pub segments: Vec<Segment>,
    /// The pieces they came from, in the same order. A piece split where it was joined
    /// ([`Segment::moved_to`]) is named by each of its segments, one after the other.
    pub members: Vec<Member>,
    /// Whether the last piece joins the first.
    pub closed: bool,
}

/// What [`join`] made.
#[derive(Debug, Clone, PartialEq)]
pub struct Joined {
    /// The chains, by the least piece index each holds.
    pub chains: Vec<Chain>,
    /// Every join made, by gap, then by ends.
    pub joins: Vec<Join>,
}

/// Why pieces cannot be joined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum JoinError {
    /// A coordinate of a piece is a NaN or an infinity.
    NotFinite {
        /// The piece.
        piece: usize,
    },
}

impl JoinError {
    /// What the caller does next: the pieces are the caller's, so `Refused`.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "join_not_finite",
        }
    }
}

impl fmt::Display for JoinError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { piece } => {
                write!(f, "piece {piece} has a coordinate that is not finite")
            }
        }
    }
}

impl core::error::Error for JoinError {}

fn end_ref(id: usize) -> EndRef {
    EndRef {
        piece: id / 2,
        end: if id.is_multiple_of(2) {
            PieceEnd::Start
        } else {
            PieceEnd::End
        },
    }
}

fn midpoint(a: Point2, b: Point2) -> Point2 {
    Point2::new(a.x + (b.x - a.x) * 0.5, a.y + (b.y - a.y) * 0.5)
}

/// The cell of a coordinate in a grid of size `g`; far coordinates saturate, which only
/// puts more ends in one cell.
#[allow(clippy::cast_possible_truncation)]
fn cell(v: f64, g: f64) -> i64 {
    (v / g).floor() as i64
}

/// One end of a piece that has ends: its number (`2 * piece`, plus one for the end) and
/// its point.
#[derive(Clone, Copy)]
struct Endpoint {
    id: usize,
    at: Point2,
}

/// The chains of `pieces` joined where two ends lie within `res` of each other.
///
/// Each end joins at most one other end. Pairs are taken nearest first (ties by end index),
/// so the result does not depend on how the pieces are listed beyond their indices. A pair
/// of ends of two pieces joins, either connecting two chains or closing one (a piece never
/// closes on itself, and a circle has no ends). An end with several candidates within the
/// gap joins the nearest one that is still free, and the others stay open: a T-junction is
/// not a join.
///
/// Whether a pair is within the gap is decided on the rounded distance
/// `hypot(dx, dy) <= gap` (`scx_num::fmath::hypot`); a pair whose true distance differs from the gap by the last bit
/// may fall either side. The candidate pairs are found on a grid of the gap's size, so ends
/// that all lie within one gap of each other (a thousand pieces ending at one point) cost
/// the square of their number.
///
/// # Errors
///
/// [`JoinError::NotFinite`] for a piece with a NaN or infinite coordinate.
pub fn join(pieces: &[Segment], res: Resolution) -> Result<Joined, JoinError> {
    match join_until(pieces, res, |_| Ok::<(), Infallible>(())) {
        Ok(joined) => joined,
        Err(never) => match never {},
    }
}

/// [`join`], given up where `go_on` fails: it is asked for the units of work of each group of ends
/// that an end is held against, before that, and for one more before each pair within the gap is
/// kept.
pub(crate) fn join_until<E>(
    pieces: &[Segment],
    res: Resolution,
    mut go_on: impl FnMut(u64) -> Result<(), E>,
) -> Result<Result<Joined, JoinError>, E> {
    for (i, s) in pieces.iter().enumerate() {
        if !s.coordinates().iter().all(|c| c.is_finite()) {
            return Ok(Err(JoinError::NotFinite { piece: i }));
        }
    }
    let gap = res.zone().mm();
    let n = pieces.len();
    // The ends of the pieces that have ends: a circle's seam is not one.
    let ends: Vec<Endpoint> = pieces
        .iter()
        .enumerate()
        .filter(|(_, s)| !matches!(s, Segment::Circle { .. }))
        .flat_map(|(i, s)| {
            [
                Endpoint {
                    id: i * 2,
                    at: s.start(),
                },
                Endpoint {
                    id: i * 2 + 1,
                    at: s.end(),
                },
            ]
        })
        .collect();
    let mut grid: BTreeMap<(i64, i64), Vec<Endpoint>> = BTreeMap::new();
    for &e in &ends {
        grid.entry((cell(e.at.x, gap), cell(e.at.y, gap)))
            .or_default()
            .push(e);
    }
    let mut pairs: Vec<(f64, Endpoint, Endpoint)> = Vec::new();
    for &a in &ends {
        let (cx, cy) = (cell(a.at.x, gap), cell(a.at.y, gap));
        for dx in -1..=1_i64 {
            for dy in -1..=1_i64 {
                let key = (cx.saturating_add(dx), cy.saturating_add(dy));
                let Some(there) = grid.get(&key) else {
                    continue;
                };
                go_on(scan(there.len()))?;
                for &b in there {
                    if b.id > a.id && a.id / 2 != b.id / 2 {
                        let d = fmath::hypot(b.at.x - a.at.x, b.at.y - a.at.y);
                        if d <= gap {
                            go_on(1)?;
                            pairs.push((d, a, b));
                        }
                    }
                }
            }
        }
    }
    pairs.sort_by(|x, y| {
        x.0.total_cmp(&y.0)
            .then(x.1.id.cmp(&y.1.id))
            .then(x.2.id.cmp(&y.2.id))
    });
    // Per end: the end it joined and the point both became, the same from either side.
    let mut mate: Vec<Option<(usize, Point2)>> = vec![None; n * 2];
    let mut joins = Vec::new();
    for (d, a, b) in pairs {
        if mate.get(a.id).is_some_and(Option::is_some)
            || mate.get(b.id).is_some_and(Option::is_some)
        {
            continue;
        }
        let at = midpoint(a.at, b.at);
        for (me, other) in [(a.id, b.id), (b.id, a.id)] {
            if let Some(slot) = mate.get_mut(me) {
                *slot = Some((other, at));
            }
        }
        joins.push(Join {
            a: end_ref(a.id),
            b: end_ref(b.id),
            gap: d,
            at,
        });
    }
    let mate_of = |id: usize| mate.get(id).copied().flatten();

    let mut seen = vec![false; n];
    let mut chains = Vec::new();
    for first in 0..n {
        if seen.get(first).copied().unwrap_or(true) {
            continue;
        }
        let is_circle = pieces
            .get(first)
            .is_some_and(|s| matches!(s, Segment::Circle { .. }));
        // The chain's start: walk back from this piece's start to the chain's open end, or
        // (a closed chain) all the way round to this piece. So the least piece of a chain
        // always runs forward.
        let mut start_id = first * 2;
        if !is_circle {
            let mut cur = start_id;
            for _ in 0..=n {
                match mate_of(cur) {
                    None => {
                        start_id = cur;
                        break;
                    }
                    Some((m, _)) => {
                        // `m` ends the previous piece; that piece was entered by its other end.
                        cur = m ^ 1;
                        if cur / 2 == first {
                            break;
                        }
                    }
                }
            }
        }
        let mut segments = Vec::new();
        let mut members = Vec::new();
        let mut closed = is_circle;
        let mut id = start_id;
        // `id` is the end the next piece is entered by.
        for _ in 0..=n {
            let piece = id / 2;
            if let Some(flag) = seen.get_mut(piece) {
                *flag = true;
            }
            let Some(&original) = pieces.get(piece) else {
                break;
            };
            let reversed = id % 2 == 1;
            let s = if reversed {
                original.reversed()
            } else {
                original
            };
            let out_end = id ^ 1;
            let start = mate_of(id).map_or_else(|| s.start(), |(_, p)| p);
            let end = mate_of(out_end).map_or_else(|| s.end(), |(_, p)| p);
            for &s in s.moved_to([start, end]).segments() {
                segments.push(s);
                members.push(Member { piece, reversed });
            }
            match mate_of(out_end) {
                None => break,
                Some((m, _)) => {
                    if m == start_id {
                        closed = true;
                        break;
                    }
                    id = m;
                }
            }
        }
        chains.push(Chain {
            segments,
            members,
            closed,
        });
    }
    chains.sort_by_key(|c| c.members.iter().map(|m| m.piece).min());
    Ok(Ok(Joined { chains, joins }))
}

/// What [`simplify`] made.
#[derive(Debug, Clone, PartialEq)]
pub struct Simplified {
    /// The segments: every run of lines replaced, everything else as given.
    pub segments: Vec<Segment>,
    /// False when a run was too long for the work budget (about `64 n + 100 000` distance
    /// tests for `n` vertices) and was kept as given.
    pub complete: bool,
}

/// Which of `points` Douglas-Peucker keeps for `tol`: its ends, and every point further
/// than `tol` from the chord of its final neighbours. An explicit stack, so a long run
/// cannot overflow. `None` when the work budget ran out.
fn douglas_peucker(points: &[Point2], tol: f64) -> Option<Vec<bool>> {
    let n = points.len();
    let mut keep = vec![false; n];
    for k in [0, n.saturating_sub(1)] {
        *keep.get_mut(k)? = true;
    }
    let budget = n.saturating_mul(64).saturating_add(100_000);
    let mut work = 0usize;
    let mut stack = vec![(0usize, n.saturating_sub(1))];
    while let Some((i, j)) = stack.pop() {
        if j <= i + 1 {
            continue;
        }
        let (a, b) = (*points.get(i)?, *points.get(j)?);
        let (mut far, mut at) = (0.0_f64, i);
        for (k, q) in points.iter().enumerate().take(j).skip(i + 1) {
            work += 1;
            let (d, _) = segment_point_distance_2d(a, b, *q);
            if d > far {
                far = d;
                at = k;
            }
        }
        if work > budget {
            return None;
        }
        if far > tol {
            *keep.get_mut(at)? = true;
            stack.push((i, at));
            stack.push((at, j));
        }
    }
    Some(keep)
}

/// The lines through consecutive points.
fn lines(pts: &[Point2]) -> impl Iterator<Item = Segment> + '_ {
    pts.iter()
        .zip(pts.iter().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
}

/// Where a closed loop is cut: a loop of mixed segments starts at its first non-line, so no
/// run wraps the seam. A loop of lines only that chains end to start starts at its
/// lexicographically least vertex (by x, then y; the first such vertex if repeated). That vertex
/// is an extreme point of the loop, so it is a corner of every simplification and never lies in
/// the middle of a straight run: the result is the same whichever vertex the loop was given from.
fn loop_start(segments: &[Segment]) -> usize {
    if let Some(i) = segments
        .iter()
        .position(|s| !matches!(s, Segment::Line { .. }))
    {
        return i;
    }
    let n = segments.len();
    let chained = (0..n).all(|i| {
        segments
            .get(i)
            .zip(segments.get((i + 1) % n))
            .is_some_and(|(a, b)| a.end() == b.start())
    });
    if !chained {
        return 0;
    }
    segments
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| {
            let (a, b) = (a.start(), b.start());
            a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y))
        })
        .map_or(0, |(i, _)| i)
}

/// `segments`, a loop or an open chain, with each run of lines that meet end to end (the
/// end of one exactly the start of the next) replaced by the fewest lines keeping every
/// point of the run within `dist` of the new run. Arcs and circles are kept and end a run.
/// A run's ends are kept, so the segments around it still join.
///
/// A closed loop of lines only is thinned from its least vertex (see `loop_start`) and the vertex
/// farthest from it, so it simplifies alike from any start, and keeps at least three corners (a loop that would keep fewer is left as given). Whether the
/// simplified loop is still a valid region is [`Region::new`](crate::Region::new)'s to say:
/// a coarse `dist` can make a loop touch itself.
///
/// A `dist` that is not positive and finite changes nothing.
#[must_use]
pub fn simplify(segments: &[Segment], dist: Length, closed: bool) -> Simplified {
    let tol = dist.mm();
    if !(tol > 0.0 && tol.is_finite()) || segments.is_empty() {
        return Simplified {
            segments: segments.to_vec(),
            complete: true,
        };
    }
    let rot = if closed { loop_start(segments) } else { 0 };
    let ordered: Vec<Segment> = segments
        .iter()
        .skip(rot)
        .chain(segments.iter().take(rot))
        .copied()
        .collect();
    let mut out: Vec<Segment> = Vec::with_capacity(ordered.len());
    let mut complete = true;
    let mut run: Vec<Point2> = Vec::new();
    // The run's vertices thinned, or `None` when the budget ran out.
    let thin = |run: &[Point2], whole_loop: bool| -> Option<Vec<Point2>> {
        let keep = if whole_loop {
            // Split at the vertex farthest from the first: both halves keep their ends.
            let first = *run.first()?;
            let (far, _) = run
                .iter()
                .enumerate()
                .skip(1)
                .take(run.len().saturating_sub(2))
                .max_by(|a, b| first.distance(*a.1).total_cmp(&first.distance(*b.1)))?;
            let mut a = douglas_peucker(run.get(..=far)?, tol)?;
            a.extend(douglas_peucker(run.get(far..)?, tol)?.into_iter().skip(1));
            a
        } else {
            douglas_peucker(run, tol)?
        };
        Some(
            run.iter()
                .zip(&keep)
                .filter(|(_, k)| **k)
                .map(|(p, _)| *p)
                .collect(),
        )
    };
    let mut flush = |run: &mut Vec<Point2>, out: &mut Vec<Segment>, whole_loop: bool| {
        if run.len() >= 2 {
            let pts = match thin(run, whole_loop) {
                // A loop never drops below three corners (four points, the first repeated).
                Some(p) if !whole_loop || p.len() >= 4 => p,
                Some(_) => run.clone(),
                None => {
                    complete = false;
                    run.clone()
                }
            };
            out.extend(lines(&pts));
        }
        run.clear();
    };
    let all_lines = ordered.iter().all(|s| matches!(s, Segment::Line { .. }));
    for s in &ordered {
        match *s {
            Segment::Line { start, end } => {
                if run.last().is_some_and(|&l| l != start) {
                    flush(&mut run, &mut out, false);
                }
                if run.is_empty() {
                    run.push(start);
                }
                run.push(end);
            }
            other => {
                flush(&mut run, &mut out, false);
                out.push(other);
            }
        }
    }
    let whole = closed && all_lines && run.len() > 3 && run.first() == run.last();
    flush(&mut run, &mut out, whole);
    Simplified {
        segments: out,
        complete,
    }
}
