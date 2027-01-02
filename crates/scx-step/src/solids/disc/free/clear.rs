// Written for solidcorex. Apache-2.0.
//! Whether no two sections of a disc meet on its way along a free path.
//!
//! **Near one another.** Where the radius of curvature is larger than the disc's all along
//! ([`regular`]), two sections with less than half a turn between them do not meet: the plane
//! square to the way halfway through that turn is between them. Each point of the disc, carried
//! along without a twist, goes forward along the tangent, which leans from the normal of that
//! plane by less than a right angle on both sides of it.
//!
//! **Over a joint** ([`joined`]) the next run may start a little beside the end of the one before, and
//! lean from it, and that may take a point of the disc back. So each point is to go forward by more than
//! that within one zone of the joint, on either side by itself. Two sections that are not both so near
//! the same joint then have all of one side of each joint between them, and are apart where the path has
//! them: what is left is at the circle between two walls.
//!
//! **Where it comes back** ([`keeps_clear`]) each other pair of sections is shown to have a plane
//! between them. In a direction `e` a disc of radius `r` that faces along `T` reaches `r |T × e|`
//! from its centre. The pairs are taken many at a time, by the boxes of long parts of the path and
//! then by smaller and smaller pieces of it.

use std::f64::consts::PI;
use std::ops::Range;

use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use crate::curves::directrix::way::{Joint, Piece, Way, over};
use crate::import::DirectrixFault;

/// The most pieces that a path is looked at in for its bend, and the most pairs of them for where it
/// comes back.
const MOST: usize = 1 << 17;

/// A piece of the path.
pub(super) struct Cell<'a> {
    /// Which of its runs it is of, and which piece of that.
    pub(super) run: usize,
    of: &'a Piece,
    pub(super) span: [f64; 2],
    /// The most that the path turns on it, in radians.
    pub(super) turn: f64,
    /// How long it is (mm) at least and at most.
    length: Ivl,
    /// How far each point of the disc goes forward on it at least, for each mm of its length.
    ahead: f64,
}

/// The cells of a path ([`regular`]).
pub(super) struct Cells<'a> {
    pub(super) all: Vec<Cell<'a>>,
    runs: Vec<Stretch>,
}

/// The cells of one run.
struct Stretch {
    cells: Range<usize>,
    /// How long the run is (mm) at least.
    length: f64,
}

impl<'a> Cells<'a> {
    /// Those of the run `at`.
    fn of(&self, at: usize) -> &[Cell<'a>] {
        let cells = self.runs.get(at).map(|run| run.cells.clone());
        cells.and_then(|of| self.all.get(of)).unwrap_or_default()
    }
}

/// How many cells are paid for and the stop asked at once where they are gone through.
const BLOCK: usize = 256;

/// The pieces of `way`, one after another, on each of which its radius of curvature is proved to be
/// more than `radius` by the document's `zone`, and it turns by no more than a sixteenth of a turn.
/// `spend` is asked before each is looked at. Else why there are none, and on which run: the least radius
/// of that, to a part of the zone, where one is found that is no larger.
///
/// With q = |C'|² and h = |C' × C''|² that radius squared is q³ / h. What is tested is a difference, as
/// h is nothing where the path is straight.
///
/// # Errors
///
/// Those of `spend`.
pub(super) fn regular<'a, E>(
    way: &'a Way,
    radius: f64,
    zone: f64,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Result<Cells<'a>, (usize, DirectrixFault)>, E> {
    let (mut all, mut runs) = (Vec::new(), Vec::with_capacity(way.runs.len()));
    for (at, run) in way.runs.iter().enumerate() {
        let first = all.len();
        let mut length = Ivl::from(0.0);
        for of in &run.pieces {
            match piece_regular((at, of), [radius, zone], &mut all, spend)? {
                Ok(more) => length = length + more,
                Err(why) => return Ok(Err((at, why))),
            }
        }
        runs.push(Stretch {
            cells: first..all.len(),
            length: length.lo,
        });
    }
    Ok(Ok(Cells { all, runs }))
}

/// [`regular`] of one piece, whose cells are added to `out`; and how long it is.
fn piece_regular<'a, E>(
    (run, of): (usize, &'a Piece),
    [radius, zone]: [f64; 2],
    out: &mut Vec<Cell<'a>>,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Result<Ivl, DirectrixFault>, E> {
    if let Some(bend) = of.tightest().filter(|bend| radius >= bend - zone) {
        return Ok(Err(DirectrixFault::Tight(bend)));
    }
    let limit = (radius + zone).next_up();
    let least = (of.span[1] - of.span[0]) / f64::from(1_u32 << 31);
    let mut best = f64::INFINITY;
    let mut todo = vec![of.span];
    let mut proved = true;
    let mut long = Ivl::from(0.0);
    for _ in 0..MOST {
        let Some(span @ [lo, hi]) = todo.pop() else {
            break;
        };
        spend(1)?;
        let [_, v, a] = of.jet(over(span));
        let cross = v.cross(a);
        let (q, h) = (v.dot(v), cross.dot(cross));
        let speed = q.range();
        if speed.lo > 0.0 && speed.is_finite() && h.range().is_finite() {
            for t in [-1.0, 0.0, 1.0] {
                let (s, k) = (q.at(t), h.at(t));
                if k.lo > 0.0 {
                    best = best.min((s.square() * s / k).sqrt().hi);
                }
            }
            let target = if best <= limit {
                (best - zone * 0.25).max(0.0)
            } else {
                limit
            };
            let clear = q * q * q - h.scale(Ivl::from(target).square());
            let turn = ((Ivl::from(hi) - Ivl::from(lo)) * h.range().sqrt() / speed).hi;
            if clear.range().lo > 0.0 && turn <= PI / 8.0 {
                let width = Ivl::from(hi) - Ivl::from(lo);
                let length = width * speed.sqrt();
                long = long + length;
                // A point goes on by 1 - x of that with x = r √(h / q³), and 1 - x is no less than half
                // of 1 - x², which tells more where x is nearly 1.
                let one = Ivl::from(1.0);
                let x = Ivl::from(radius) * (h.range() / (speed * speed * speed)).sqrt();
                let left = (q * q * q - h.scale(Ivl::from(radius).square())).range();
                let half = Ivl::from(left.lo.max(0.0))
                    / (Ivl::from(speed.hi) * Ivl::from(speed.hi).square() * Ivl::from(2.0));
                let ahead = (one - x).lo.max(half.lo).max(0.0);
                out.push(Cell {
                    run,
                    of,
                    span,
                    turn,
                    length,
                    ahead,
                });
                continue;
            }
        }
        let mid = f64::midpoint(lo, hi);
        if hi - lo <= least || mid <= lo || mid >= hi {
            // A path that stops there and goes back is no less smooth to its numbers than any other.
            if let Some(turn) = goes_back(of, span).filter(|_| best > limit) {
                return Ok(Err(DirectrixFault::Corner(turn)));
            }
            proved = false;
            break;
        }
        todo.extend([[mid, hi], [lo, mid]]);
    }
    Ok(if best <= limit {
        Err(DirectrixFault::Tight(best))
    } else if proved && todo.is_empty() {
        Ok(long)
    } else {
        Err(DirectrixFault::Wall)
    })
}

/// What the joints of a path leave between its runs.
pub(super) struct Jumps {
    /// The most that a disc turns for it where each run starts, in radians.
    turns: Vec<f64>,
    /// How far (mm) all of them together take a point of the disc at most.
    far: f64,
    /// The most that a disc turns for all of them, in radians.
    turn: f64,
}

/// What the `joints` of `way` leave, where within one `zone` of each, and within half of either run, a
/// disc of `radius` goes forward by enough to make up for it, before the joint and after it. Else why not
/// and on which run. `spend` is asked before the cells there are looked at.
///
/// Two sections with up to 5/12 of a turn between them lean from the plane halfway by 75° at most, so a
/// step of `d` takes a point back from it by no more than d (1 + tan 75°) < 5 d of what it goes forward.
///
/// # Errors
///
/// Those of `spend`. [`DirectrixFault::FoldUndecided`] has the tightest bend seen on the one of the two
/// runs that has it.
pub(super) fn joined<E>(
    way: &Way,
    joints: &[Joint],
    cells: &Cells<'_>,
    [radius, zone]: [f64; 2],
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Result<Jumps, (usize, DirectrixFault)>, E> {
    let mut turns = vec![0.0; way.runs.len()];
    let (mut far, mut all) = (Ivl::from(0.0), Ivl::from(0.0));
    for joint in joints {
        let (at, [gap, lean]) = (joint.at, joint.most);
        let before = before(way, at);
        let step = Ivl::from(gap) + Ivl::from(radius) * Ivl::from(lean);
        let need = (step * Ivl::from(5.0)).hi;
        for (run, last) in [(before, true), (at, false)] {
            if ahead_beside(cells, (run, last), zone, need, spend)? {
                continue;
            }
            return Ok(Err(undecided(way, cells, at, spend)?));
        }
        // An angle up to half a turn is no more than π / 2 of its chord.
        let turned = Ivl::from(lean) * Ivl::from(1.571);
        if let Some(turn) = turns.get_mut(at) {
            *turn = turned.hi;
        }
        (far, all) = (far + step, all + turned);
    }
    let (far, turn) = (far.hi, all.hi);
    Ok(Ok(Jumps { turns, far, turn }))
}

/// Whether each point of the disc goes forward by more than `need` (mm) at the start of a run or at its
/// `last` end, over no more than the `zone` and half of the run.
fn ahead_beside<E>(
    cells: &Cells<'_>,
    (run, last): (usize, bool),
    zone: f64,
    need: f64,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<bool, E> {
    let of = cells.of(run);
    let half = cells.runs.get(run).map_or(0.0, |run| 0.5 * run.length);
    let mut left = Ivl::from(zone.min(half));
    let mut ahead = Ivl::from(0.0);
    for k in 0..of.len() {
        spend(1)?;
        let Some(cell) = of.get(if last { of.len() - 1 - k } else { k }) else {
            break;
        };
        let on = Ivl::from(left.lo.min(cell.length.lo));
        ahead = ahead + on * Ivl::from(cell.ahead);
        if ahead.lo > need {
            return Ok(true);
        }
        left = left - Ivl::from(cell.length.hi);
        if left.lo <= 0.0 {
            break;
        }
    }
    Ok(false)
}

/// The run before the joint where the run `at` starts.
fn before(way: &Way, at: usize) -> usize {
    at.checked_sub(1).unwrap_or(way.runs.len() - 1)
}

/// What is told of the joint where the run `at` starts if it is not proved that the disc clears it: the one
/// of the two runs there that bends most where its cells start and end, and that bend.
///
/// # Errors
///
/// Those of `spend`, which is asked once more at the end: a stop in the middle is no finding.
pub(super) fn undecided<E>(
    way: &Way,
    cells: &Cells<'_>,
    at: usize,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<(usize, DirectrixFault), E> {
    let mut most = (at, 0.0, 0.0);
    for at in [before(way, at), at] {
        let Some(run) = way.runs.get(at) else {
            continue;
        };
        for block in cells.of(at).chunks(BLOCK) {
            spend(2 * block.len())?;
            for t in block.iter().flat_map(|cell| cell.span) {
                let bend = run.bend(t);
                if bend > most.1 {
                    most = (at, bend, t);
                }
            }
        }
    }
    let (run, bend, parameter) = most;
    let bend = bend.recip();
    let why = if bend.is_finite() {
        DirectrixFault::FoldUndecided { bend, parameter }
    } else {
        DirectrixFault::Wall
    };
    spend(0)?;
    Ok((run, why))
}

/// The box around the path on some cells, and which those are.
#[derive(Clone, Copy)]
struct Part {
    from: usize,
    to: usize,
    at: Vec3<Ivl>,
}

/// The angle between the ways just before and just after the short part `[lo, hi]` of a piece, where it
/// is more than a right one. They are looked at so far off that rounding does not turn them.
fn goes_back(of: &Piece, [lo, hi]: [f64; 2]) -> Option<f64> {
    let [first, last] = of.span;
    let by = (last - first) / f64::from(1_u32 << 16);
    let [a, b] = [lo - by, hi + by].map(|t| of.jet(t.clamp(first, last))[1]);
    (a.dot(b) < 0.0).then(|| fmath::atan2(a.cross(b).length(), a.dot(b)))
}

/// Whether each two sections of a disc of `radius` with half a turn or more between them are apart by
/// more than `zone`, on the `cells` of a path; on a `closed` one they have as much between them either
/// way round. With `jumps` that are more than a part of the zone or turn by more than a little it is
/// shown for those with 5/12 of a turn or more. Else two fractions of the path where that is not proved. `spend` is asked before so many
/// pairs are looked at.
///
/// # Errors
///
/// Those of `spend`.
pub(super) fn keeps_clear<E>(
    cells: &Cells<'_>,
    jumps: &Jumps,
    closed: bool,
    [radius, zone]: [f64; 2],
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Result<(), [f64; 2]>, E> {
    // How much it has turned at most where each cell starts, and at the end.
    let mut turned = vec![Ivl::from(0.0)];
    for at in 0..cells.runs.len() {
        for block in cells.of(at).chunks(BLOCK) {
            spend(block.len())?;
            for cell in block {
                let last = turned.last().map_or_else(Ivl::whole, |t| *t);
                turned.push(last + Ivl::from(cell.turn));
            }
        }
        // With the joint at its end: that of the last one is the one with the start.
        let next = if at + 1 < cells.runs.len() { at + 1 } else { 0 };
        let joint = jumps.turns.get(next).copied().unwrap_or(0.0);
        if let Some(last) = turned.last_mut() {
            *last = *last + Ivl::from(joint);
        }
    }
    let cells = &cells.all[..];
    // Where two sections lean more than 75° from the plane halfway, each point goes forward by more than
    // (ρ - r) 2 sin 75° between them for the least radius ρ of the path, less what the joints turn: that
    // is over 1.3 zones, and the joints take back less than one. A disc smaller than the zone can turn by
    // any angle at a joint that leaves as little.
    let limit = if jumps.far <= 0.5 * zone && jumps.turn <= 0.6 {
        PI
    } else {
        PI * (5.0 / 6.0)
    };
    let turned_at = |k: usize| turned.get(k).copied().unwrap_or(Ivl::whole());
    // From the start of one cell to the end of another, and from the start of that one round to the end
    // of the one.
    let all = turned_at(cells.len());
    let between = |[from, start]: [usize; 2], [end, to]: [usize; 2]| {
        let round = if closed {
            all - turned_at(start) + turned_at(end)
        } else {
            Ivl::from(f64::INFINITY)
        };
        [(turned_at(to) - turned_at(from)).hi, round.hi]
    };
    let little = |turn: [f64; 2]| turn.into_iter().any(|turn| turn < limit);
    if little([all.hi, f64::INFINITY]) {
        return Ok(Ok(()));
    }
    spend(cells.len())?;
    let bound = Bound {
        radius: Ivl::from(radius),
        zone: Ivl::from(zone),
        limit,
    };
    // Each level has the boxes of twice as many cells.
    let mut levels: Vec<Vec<Part>> = vec![
        cells
            .iter()
            .enumerate()
            .map(|(k, cell)| Part {
                from: k,
                to: k + 1,
                at: cell.of.jet(Ivl::new(cell.span[0], cell.span[1]))[0],
            })
            .collect(),
    ];
    while let Some(below) = levels.last().filter(|l| l.len() > 1) {
        let both = |pair: &[Part]| match pair {
            &[a, b] => Some(Part {
                from: a.from,
                to: b.to,
                at: hull(a.at, b.at),
            }),
            pair => pair.first().copied(),
        };
        let level = below.chunks(2).filter_map(both).collect();
        levels.push(level);
    }
    let part = |[level, at]: [usize; 2]| levels.get(level).and_then(|l| l.get(at)).copied();
    let halves = |[level, at]: [usize; 2]| -> Vec<[usize; 2]> {
        let below = level.checked_sub(1);
        let of = below.map(|below| [[below, 2 * at], [below, 2 * at + 1]]);
        of.into_iter()
            .flatten()
            .filter(|h| part(*h).is_some())
            .collect()
    };
    let top = [levels.len() - 1, 0];
    let mut todo = vec![[top, top]];
    let mut looked = 0;
    while let Some([a, b]) = todo.pop() {
        looked += 1;
        spend(1)?;
        let (Some(one), Some(other)) = (part(a), part(b)) else {
            continue;
        };
        let turns = between([one.from, other.from], [one.to, other.to]);
        if little(turns) || bound.boxes(one.at, other.at) {
            continue;
        }
        let failed = [one.from, other.from];
        if looked > MOST {
            return Ok(Err(failed.map(|k| fraction(k, cells.len()))));
        }
        let (of_a, of_b) = (halves(a), halves(b));
        if a == b {
            // Its halves, each with itself and one with the other.
            if let &[l, r] = &of_a[..] {
                todo.extend([[l, l], [l, r], [r, r]]);
            } else {
                todo.extend(of_a.iter().map(|&h| [h, h]));
            }
        } else if of_a.is_empty() && of_b.is_empty() {
            let pair = [one.from, other.from].map(|k| cells.get(k));
            let [Some(p), Some(q)] = pair else {
                continue;
            };
            if !bound.apart([p, q], turns, &mut looked, spend)? {
                return Ok(Err(failed.map(|k| fraction(k, cells.len()))));
            }
        } else if of_b.is_empty() || (!of_a.is_empty() && a[0] >= b[0]) {
            todo.extend(of_a.into_iter().map(|h| [h, b]));
        } else {
            todo.extend(of_b.into_iter().map(|h| [a, h]));
        }
    }
    Ok(Ok(()))
}

/// The start of the cell `k` of so many, as a part of the way.
fn fraction(k: usize, of: usize) -> f64 {
    let [k, of] = [k, of].map(|n| u32::try_from(n).map_or(f64::INFINITY, f64::from));
    k / of
}

fn hull(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

/// What two sections have to be apart by.
struct Bound {
    radius: Ivl,
    zone: Ivl,
    /// Two with less of a turn between them are apart as it is.
    limit: f64,
}

impl Bound {
    /// Whether balls as wide as the disc about all of one box are apart from those about another.
    fn boxes(&self, a: Vec3<Ivl>, b: Vec3<Ivl>) -> bool {
        let gap = (b - a).map(|d| Ivl::from(d.mig()));
        gap.norm().lo > (self.radius * Ivl::from(2.0) + self.zone).hi
    }

    /// Whether the sections on two pieces are apart, wherever there is [`Self::limit`] or more between
    /// them: `on` is the most from the start of the first to the end of the second, and `round` from the
    /// start of the second to the end of the first.
    fn apart<E>(
        &self,
        [p, q]: [&Cell<'_>; 2],
        [on, round]: [f64; 2],
        looked: &mut usize,
        spend: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<bool, E> {
        let rate = |c: &Cell<'_>| Ivl::from(c.turn) / (Ivl::from(c.span[1]) - Ivl::from(c.span[0]));
        let (rate_p, rate_q) = (rate(p), rate(q));
        let mut todo = vec![[p.span, q.span]];
        while let Some([a, b]) = todo.pop() {
            // What is before the one and after the other is not between them, nor what is after the one
            // and before the other the other way round.
            let part = |rate: Ivl, from: f64, to: f64| rate * (Ivl::from(to) - Ivl::from(from));
            let less = part(rate_p, p.span[0], a[0]) + part(rate_q, b[1], q.span[1]);
            let more = part(rate_p, a[1], p.span[1]) + part(rate_q, q.span[0], b[0]);
            if (Ivl::from(on) - less).hi < self.limit || (Ivl::from(round) - more).hi < self.limit {
                continue;
            }
            *looked += 1;
            spend(1)?;
            let [Some(one), Some(other)] =
                [(p.of, a, rate_p), (q.of, b, rate_q)].map(|(of, s, r)| Reach::of(of, s, r))
            else {
                return Ok(false);
            };
            if self.plane_between(&one, &other) {
                continue;
            }
            // The longer one in halves.
            let first = one.moves.norm().hi >= other.moves.norm().hi;
            let [lo, hi] = if first { a } else { b };
            let mid = f64::midpoint(lo, hi);
            if *looked > MOST || mid <= lo || mid >= hi {
                return Ok(false);
            }
            let halves = [[mid, hi], [lo, mid]];
            todo.extend(halves.map(|h| if first { [h, b] } else { [a, h] }));
        }
        Ok(true)
    }

    /// Whether a plane is between all sections on the one piece and all on the other: square to the
    /// way between their middles, or to the way that one of them faces, or both on the whole.
    fn plane_between(&self, a: &Reach, b: &Reach) -> bool {
        let apart = b.middle - a.middle;
        let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
        let (faces_a, faces_b) = (mid(a.faces), mid(b.faces));
        let ways = [
            mid(apart),
            faces_a + faces_b,
            faces_a - faces_b,
            faces_a,
            faces_b,
        ];
        ways.into_iter().any(|way| {
            let way = way.map(Ivl::from);
            let along = apart.dot(way);
            let sign = Ivl::from(if along.mid() < 0.0 { -1.0 } else { 1.0 });
            let swing = |r: &Reach| {
                let by = r.moves.dot(way).mag();
                Ivl::new(-by, by)
            };
            let gap = (along + swing(a) + swing(b) + b.rest.dot(way) - a.rest.dot(way)) * sign;
            let need = (a.wide(way) + b.wide(way)) * self.radius + self.zone * way.norm();
            gap.lo > need.hi
        })
    }
}

/// The path on a short piece: `middle + s moves + rest` for some `s` from -1 to 1, and the way it
/// faces there.
struct Reach {
    middle: Vec3<Ivl>,
    moves: Vec3<Ivl>,
    rest: Vec3<Ivl>,
    faces: Vec3<Ivl>,
}

impl Reach {
    /// On `span`, where it turns by no more than `rate` for one of the parameter.
    fn of(piece: &Piece, [lo, hi]: [f64; 2], rate: Ivl) -> Option<Self> {
        let mid = f64::midpoint(lo, hi);
        let half = (hi - mid).max(mid - lo).next_up();
        let [middle, v, _] = piece.jet(Ivl::from(mid));
        let [_, _, a] = piece.jet(Ivl::new(lo, hi));
        let speed = v.norm();
        if speed.lo <= 0.0 {
            return None;
        }
        let half = Ivl::from(half);
        let lean = (rate * half).hi;
        let square = Ivl::new(0.0, (half.square() * Ivl::from(0.5)).hi);
        Some(Self {
            middle,
            moves: v * half,
            rest: a * square,
            faces: v.map(|x| x / speed + Ivl::new(-lean, lean)),
        })
    }

    /// How far a disc of radius one reaches along `way` from its centre, for each it faces along,
    /// times the length of `way`. The first is the closer one where that is nearly square to it, the
    /// other where it is nearly along it.
    fn wide(&self, way: Vec3<Ivl>) -> Ivl {
        let along = self.faces.dot(way).mig();
        let left = way.norm_squared() - Ivl::from(along).square();
        let least = Ivl::from(left.hi.max(0.0)).sqrt().hi;
        Ivl::from(least.min(self.faces.cross(way).norm().hi))
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;
    use crate::geom::bounded::CurvePiece;

    /// A disc smaller than the zone may turn by any angle at a joint and no point of it goes back by more
    /// than the disc is wide. Where the path goes straight back the disc meets itself far from the joint;
    /// where it turns by less than a right angle it does not.
    #[test]
    fn a_tiny_disc_that_goes_back_meets_itself() {
        let sizes = [9e-7, 1e-5];
        let line = |from: [f64; 3], way: [f64; 3], long: f64| CurvePiece {
            curve: Curve::Line(Line::new(from.into(), way.into()).unwrap()),
            range: Extent1d::new(0.0, long).unwrap(),
        };
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[-2.0, 0.5, 0.0], [-1.0, 0.0, 0.0], [0.0; 3]];
        let free = CurvePiece {
            curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
            range: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let out = line([0.0; 3], [1.0, 0.0, 0.0], 1.0);
        for (angle, apart) in [(PI, false), (PI - 1e-9, false), (1.5, true), (0.0, true)] {
            let (s, c) = fmath::sin_cos(angle);
            let back = line([1.0, 0.0, 0.0], [c, s, 0.0], 0.9);
            for parts in [vec![&out, &back], vec![&free, &out, &back]] {
                let all = parts.iter().enumerate().map(|(k, part)| (*part, 1, k));
                let (way, _) = Way::along(all, sizes[0]).unwrap();
                let spend = &mut |_| Ok::<_, ()>(());
                let cells = regular(&way, sizes[0], sizes[1], spend).unwrap().unwrap();
                let joints = way.joints().unwrap();
                let jumps = joined(&way, &joints, &cells, sizes, spend);
                let jumps = jumps.unwrap().unwrap();
                let clear = keeps_clear(&cells, &jumps, false, sizes, spend).unwrap();
                assert_eq!(clear.is_ok(), apart, "{angle}, {}: {clear:?}", parts.len());
            }
        }
    }

    /// A path is the same over a long span of its parameter as over a short one, also where it then hardly
    /// moves for one of it: it has each of its joints, that of its end with its start too, and a disc that
    /// goes back along it meets itself. So it is the other way along. Where it goes on it is clear.
    #[test]
    fn a_long_span_hides_no_joint() {
        let sizes = [9e-7, 1e-5];
        let spend = &mut |_| Ok::<_, ()>(());
        let line = |from: [f64; 3], way: [f64; 3]| CurvePiece {
            curve: Curve::Line(Line::new(from.into(), way.into()).unwrap()),
            range: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let free = |points: [[f64; 3]; 3], long: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, long, long, long]).unwrap();
            let n = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
            CurvePiece {
                curve: Curve::Nurbs(Arc::new(n)),
                range: Extent1d::new(0.0, long).unwrap(),
            }
        };
        let out = line([0.0; 3], [1.0, 0.0, 0.0]);
        let back = line([1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        for long in [1.0, 1e11, 1e12, 1e13] {
            let mut cases = vec![];
            for y in [0.0, 1e-8] {
                // Not all the way back, and all of it: closed.
                for end in [0.1, 0.0] {
                    let ways = [
                        [1.0, 0.0, 0.0],
                        [0.5 * (1.0 + end), y, 0.0],
                        [end, 0.0, 0.0],
                    ];
                    let [a, b, c] = ways;
                    let closed = end == 0.0;
                    cases.push((vec![out.clone(), free([a, b, c], long)], closed, false));
                    cases.push((vec![free([c, b, a], long), back.clone()], closed, false));
                }
            }
            let on = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.5, 0.0]];
            cases.push((vec![out.clone(), free(on, long)], false, true));
            let on = [[-2.0, 0.5, 0.0], [-1.0, 0.0, 0.0], [0.0; 3]];
            cases.push((vec![free(on, long), out.clone()], false, true));
            for (k, (parts, closed, apart)) in cases.iter().enumerate() {
                let all = parts.iter().enumerate().map(|(k, part)| (part, 1, k));
                let (mut way, _) = Way::along(all, sizes[0]).unwrap();
                assert_eq!(way.opening().unwrap() < 1e-12, *closed, "{long}, {k}");
                way.closed = *closed;
                let cells = regular(&way, sizes[0], sizes[1], spend).unwrap().unwrap();
                let joints = way.joints().unwrap();
                let at: Vec<_> = joints.iter().map(|joint| joint.at).collect();
                let all: &[usize] = if *closed { &[0, 1] } else { &[1] };
                assert_eq!(at, all, "{long}, {k}");
                let jumps = joined(&way, &joints, &cells, sizes, spend);
                let jumps = jumps.unwrap().unwrap();
                let clear = keeps_clear(&cells, &jumps, *closed, sizes, spend).unwrap();
                assert_eq!(clear.is_ok(), *apart, "{long}, {k}: {clear:?}");
            }
        }
    }

    /// Where a closed path stands still at its start, whether it leaves there or comes in, the joint there is
    /// not known, and that is the answer: never the others alone. Open, the same path has the one joint.
    #[test]
    fn a_closed_path_that_stands_still_at_its_start_gives_no_part_of_its_joints() {
        let line = |from: [f64; 3], way: [f64; 3]| CurvePiece {
            curve: Curve::Line(Line::new(from.into(), way.into()).unwrap()),
            range: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let free = |points: [[f64; 3]; 3]| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let n = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
            CurvePiece {
                curve: Curve::Nurbs(Arc::new(n)),
                range: Extent1d::new(0.0, 1.0).unwrap(),
            }
        };
        let (o, x) = ([0.0; 3], [1.0, 0.0, 0.0]);
        let leaves = [free([o, o, x]), line(x, [-1.0, 0.0, 0.0])];
        let comes_in = [line(o, x), free([x, o, o])];
        for parts in [leaves, comes_in] {
            let all = parts.iter().enumerate().map(|(k, part)| (part, 1, k));
            let (mut way, _) = Way::along(all, 9e-7).unwrap();
            assert_eq!(way.opening(), Some(0.0));
            let open: Vec<_> = way.joints().unwrap().iter().map(|j| j.at).collect();
            assert_eq!(open, [1]);
            way.closed = true;
            assert_eq!(way.joints().err(), Some(0));
            assert!(way.aligned(9e-7, 1.0).is_none());
        }
    }
}
