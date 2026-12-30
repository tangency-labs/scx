// Written for solidcorex. Apache-2.0.
//! The 3-D wire solve (the pin's `Sketch::solve_wires_with`, `lm`, `nudge` and
//! `group_rank`): coincident points merged into one unknown, fixed points constants, the
//! other constraints grouped by the free points they connect, each group solved by
//! Levenberg–Marquardt with exact Jacobians and its freedoms counted by rank.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::vector3d::Point3;

use super::kind::{WireKind, xyz};
use super::meter::{Meter, Short};
use super::num::{Dual, V};
use super::place::{Classes, first_reading, place};
use super::rollback::{Rollback, in_range, off, to_blame};
use super::{Operand, Oversized, WireReport, WireSolved, WireSystem};

/// Every residual below this ends a group's solve.
const TOL: f64 = 1e-10;
/// A constraint holds when each of its residuals is at most this (mm, or mm-weighted).
pub const ACCEPT: f64 = 1e-6;
/// Most Levenberg–Marquardt iterations of one group.
const MAX_ITERS: usize = 200;
/// Most unknowns of one connected group.
pub const MAX_WIRE_VARS: usize = 1_500;
/// Most residuals of one connected group.
pub const MAX_WIRE_ROWS: usize = 2 * MAX_WIRE_VARS;
/// The work (multiply-adds) a caller gives the solve, as the pin's: about a second.
pub const WIRE_WORK: u64 = 4_000_000_000;
/// No point moves more than this share of its group's size in one step.
const MAX_STEP: f64 = 0.05;
/// A run whose cost fell by at most [`STALL_DECREASE`] of itself over this many iterations,
/// with a residual still past [`STALL_RESIDUAL`], has stalled.
const STALL_ITERS: usize = 20;
const STALL_DECREASE: f64 = 1e-5;
const STALL_RESIDUAL: f64 = 1e-4;
/// Most times one run nudges a stalled start (see [`nudge`]).
const MAX_NUDGES: usize = 3;
/// How many readings of the whole sketch are kept back for the placing: most take one, and a
/// second of what goes back.
const JUDGING: f64 = 4.0;
/// Largest coordinate a placed point may have (the pin's `MAX_COORD`).
pub const MAX_COORD: f64 = 1e9;

/// A constraint's operand in a group: an unknown, or a constant.
#[derive(Clone, Copy)]
enum Pt {
    Var(usize),
    At(Point3),
}

/// One constraint of a group, its operands as unknowns or constants.
struct Block<'a> {
    id: usize,
    kind: &'a WireKind,
    pts: Vec<Pt>,
    /// The distinct unknowns it reads, in the order its derivatives are seeded.
    vars: Vec<usize>,
}

impl Block<'_> {
    fn new(id: usize, kind: &WireKind, pts: Vec<Pt>) -> Block<'_> {
        let mut vars = Vec::new();
        for p in &pts {
            if let Pt::Var(v) = p
                && !vars.contains(v)
            {
                vars.push(*v);
            }
        }
        Block {
            id,
            kind,
            pts,
            vars,
        }
    }

    fn at(x: &[f64], v: usize) -> Point3 {
        let c = |i: usize| x.get(3 * v + i).copied().unwrap_or(0.0);
        Point3::new(c(0), c(1), c(2))
    }

    fn residuals(&self, x: &[f64], out: &mut Vec<f64>) {
        let at: Vec<V<f64>> = self
            .pts
            .iter()
            .map(|p| match p {
                Pt::Var(v) => V::of(xyz(Self::at(x, *v))),
                Pt::At(q) => V::of(xyz(*q)),
            })
            .collect();
        self.kind.residuals(&at, out);
    }

    /// Its residuals with their derivatives by [`Self::vars`] (three per unknown).
    fn jacobian(&self, x: &[f64]) -> Vec<Dual> {
        let at: Vec<V<Dual>> = self
            .pts
            .iter()
            .map(|p| match p {
                Pt::Var(v) => {
                    let q = Self::at(x, *v);
                    let k = 3 * self.vars.iter().position(|u| u == v).unwrap_or(0);
                    V {
                        x: Dual::var(q.x, k),
                        y: Dual::var(q.y, k + 1),
                        z: Dual::var(q.z, k + 2),
                    }
                }
                Pt::At(q) => V::of(xyz(*q)),
            })
            .collect();
        let mut out = Vec::new();
        self.kind.residuals(&at, &mut out);
        out
    }

    fn holds(&self, x: &[f64]) -> bool {
        let mut r = Vec::new();
        self.residuals(x, &mut r);
        r.iter().all(|v| v.abs() <= ACCEPT)
    }
}

/// How a Levenberg–Marquardt run ended.
enum Lm {
    /// Where it ended (solved or not).
    Done(Vec<f64>),
    /// The numbers stopped being finite.
    Diverged,
    /// The solve's work ran out.
    OutOfTime,
}

fn union(parent: &mut [usize], a: usize, b: usize) {
    let (ra, rb) = (union_find::root(parent, a), union_find::root(parent, b));
    if ra != rb
        && let Some(s) = parent.get_mut(rb)
    {
        *s = ra;
    }
}

pub(super) fn dist(a: Point3, b: Point3) -> f64 {
    let (dx, dy, dz) = (a.x - b.x, a.y - b.y, a.z - b.z);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Solve a system's constraints, moving its points. With `hold`, that point is kept where it
/// is when the constraints allow (a drag); otherwise it moves like any other. With `count`,
/// the freedoms left are counted (a rank pass a drag's frames skip). A group that fails
/// leaves its points where they were; the other groups still solve. So it is with what moves a
/// curve's points to where it can't be built through them, a group or the constraints that
/// join or fix them: they fail, with what was solved against those points, and the rest is
/// placed. A point that is fixed where it stands moves nowhere, so what is solved against it
/// stays, also where another constraint on it fails.
///
/// A constraint fails by itself, and is left out, when its kind doesn't take the number of
/// points it names, or when a place it fixes something at is no number or [`MAX_COORD`] and
/// more from the origin along an axis. No point is moved to such a place either.
///
/// The work of the solves and the counts is charged to `budget` (multiply-adds; the pin gives
/// [`WIRE_WORK`]): a group the budget does not reach stays where it was, reported
/// `out_of_time`, its constraints not said to conflict. So is what the placing reads, where
/// any point moves, and up to four readings of the curves are kept back from the solves for it.
/// Where that runs out every point stays where it was, `out_of_time`; the constraints found to
/// fail until then are named. What was spent is charged also where it ran out: a solve ends
/// after the step that passes its share, so that may be more than there was.
///
/// # Errors
///
/// [`Stopped`] when `stop` is set: nothing is placed.
pub fn solve_wires(
    sys: &WireSystem,
    hold: Option<usize>,
    count: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<WireSolved, Stopped> {
    let limit = budget.remaining() as f64;
    let mut work = 0.0;
    let out = solve_in(sys, hold, count, limit, &mut work, stop, &|| stop.check());
    budget.record(work.min(u64::MAX as f64) as u64);
    out
}

pub(super) fn solve_in(
    sys: &WireSystem,
    hold: Option<usize>,
    count: bool,
    limit: f64,
    work: &mut f64,
    stop: &Stop,
    placing_stop: &dyn Fn() -> Result<(), Stopped>,
) -> Result<WireSolved, Stopped> {
    // Kept back from the solves, so that what they place can be judged when they use up the
    // rest.
    let kept = (JUDGING * first_reading(sys)).min(limit);
    let limit = limit - kept;
    // What the solves and counts may reach: nothing any more once one of them ran out.
    let mut reach = limit;
    let mut rep = WireReport::new();
    // What fails and what stays where it was with it: the rest still move.
    let mut rolled = Rollback::default();
    let positions = &sys.points;
    let n_pts = positions.len();
    let slot = |s: usize| (s < n_pts).then_some(s);
    // Each constraint's operands: a point's slot, or where fixed geometry is. A constraint
    // whose operands the caller could not place, or that names a point that is not there, a
    // place no sketch accepts or more or fewer points than its kind reads, fails.
    let mut cons: Vec<(usize, &WireKind, Vec<Operand>)> = Vec::new();
    for (id, c) in sys.constraints.iter().enumerate() {
        let refs = c.operands.as_ref().filter(|ops| {
            c.kind.reads(ops.len())
                && !matches!(c.kind, WireKind::Fix { at } if !in_range(at))
                && ops.iter().all(|o| match o {
                    Operand::Moving(s) => slot(*s).is_some(),
                    Operand::Fixed(at) => in_range(*at),
                })
        });
        if let Some(refs) = refs {
            cons.push((id, &c.kind, refs.clone()));
        } else {
            rolled.name([id]);
        }
    }
    // Points made coincident are one: classes of points, each one unknown (or constant).
    let mut parent: Vec<usize> = (0..n_pts).collect();
    for (_, k, pts) in &cons {
        if let (WireKind::Coincident, [Operand::Moving(a), Operand::Moving(b)]) =
            (k, pts.as_slice())
        {
            union(&mut parent, *a, *b);
        }
    }
    let class: Vec<usize> = (0..n_pts)
        .map(|s| union_find::root(&mut parent, s))
        .collect();
    let class_of = |r: &Operand| match r {
        Operand::Moving(s) => class.get(*s).copied(),
        Operand::Fixed(_) => None,
    };
    let held = hold.and_then(slot);
    let held_class = held.and_then(|h| class.get(h).copied());
    // Where each class starts: where it is fixed, else where the held point was put, else
    // where its first point is. Once its group is solved, where that puts it.
    let mut start: BTreeMap<usize, Point3> = BTreeMap::new();
    for (s, c) in class.iter().enumerate() {
        if let Some(at) = positions.get(s) {
            start.entry(*c).or_insert(*at);
        }
    }
    if let (Some(h), Some(c)) = (held, held_class)
        && let Some(at) = positions.get(h)
    {
        start.insert(c, *at);
    }
    // The places each class is held at, as they are listed.
    let mut held_at: BTreeMap<usize, Vec<Point3>> = BTreeMap::new();
    // The joins and fixes a class's points don't meet where they are, which moves them, and by
    // how much.
    let mut movers: BTreeMap<usize, Vec<(usize, f64)>> = BTreeMap::new();
    let now = |o: &Operand| match o {
        Operand::Moving(s) => positions.get(*s).copied(),
        Operand::Fixed(at) => Some(*at),
    };
    for (id, k, pts) in &cons {
        let asked = match (k, pts.as_slice()) {
            (WireKind::Fix { at }, [o]) => now(o).map(|o| (o, *at)),
            (WireKind::Coincident, [a, b]) => now(a).zip(now(b)),
            _ => None,
        };
        if let Some((a, b)) = asked
            && a != b
            && let Some(c) = pts.iter().find_map(class_of)
        {
            movers.entry(c).or_default().push((*id, off(a, b)));
        }
        // A Fix, or a point made coincident with fixed geometry: held at that place.
        let place = match (k, pts.as_slice()) {
            (WireKind::Fix { at }, [Operand::Moving(s)])
            | (
                WireKind::Coincident,
                [Operand::Moving(s), Operand::Fixed(at)] | [Operand::Fixed(at), Operand::Moving(s)],
            ) => Some((*s, *at)),
            _ => None,
        };
        if let Some((c, at)) = place.and_then(|(s, at)| class.get(s).map(|c| (*c, at))) {
            held_at.entry(c).or_default().push(at);
        }
    }
    // The classes whose points don't all stand in one place. A class is named by one of them.
    let mut apart = vec![false; n_pts];
    for (c, at) in class.iter().zip(positions) {
        if positions.get(*c) != Some(at)
            && let Some(apart) = apart.get_mut(*c)
        {
            *apart = true;
        }
    }
    let mut fixed: BTreeMap<usize, Point3> = BTreeMap::new();
    let mut fixed_apart: Vec<usize> = Vec::new();
    for (c, places) in &held_at {
        let meets_all = |at: &Point3| places.iter().all(|to| dist(*at, *to) <= ACCEPT);
        // Where its points stand, when a fix is exactly there and every other is met there: such
        // a point doesn't move, whichever fix is listed first. Else the first place listed.
        let stands = (positions.get(*c).copied())
            .filter(|at| apart.get(*c) == Some(&false) && places.contains(at) && meets_all(at));
        let Some(at) = stands.or_else(|| places.first().copied()) else {
            continue;
        };
        if stands.is_none() && !meets_all(&at) {
            // Two fixes of one point (joined points) in different places.
            fixed_apart.push(*c);
        }
        fixed.insert(*c, at);
        start.insert(*c, at);
    }
    // Its points stay, and what asks them to be elsewhere fails, wherever it is listed.
    for c in fixed_apart {
        rolled.name(to_blame(movers.get(&c).map_or(&[], Vec::as_slice)));
        rolled.put_back(vec![c]);
    }
    rolled.note_still(&fixed, &class, positions);
    // The other constraints, grouped by the free classes they connect, with the joins and fixes
    // that have no point to move.
    let rel: Vec<usize> = (0..cons.len())
        .filter(|i| {
            cons.get(*i).is_some_and(|(_, k, pts)| {
                !matches!(k, WireKind::Coincident | WireKind::Fix { .. })
                    || pts.iter().all(|o| class_of(o).is_none())
            })
        })
        .collect();
    let mut gparent: Vec<usize> = (0..n_pts).collect();
    for i in &rel {
        let Some((_, _, pts)) = cons.get(*i) else {
            continue;
        };
        let free: Vec<usize> = pts
            .iter()
            .filter_map(class_of)
            .filter(|c| !fixed.contains_key(c))
            .collect();
        for w in free.windows(2) {
            if let [a, b] = w {
                union(&mut gparent, *a, *b);
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut unmet = Vec::new();
    for i in &rel {
        let Some((id, k, pts)) = cons.get(*i) else {
            continue;
        };
        if let Some(c) = pts
            .iter()
            .filter_map(class_of)
            .find(|c| !fixed.contains_key(c))
        {
            groups
                .entry(union_find::root(&mut gparent, c))
                .or_default()
                .push(*i);
        } else {
            // Every point fixed: it holds or it doesn't.
            let at: Vec<Point3> = pts
                .iter()
                .filter_map(|r| match r {
                    Operand::Moving(s) => class.get(*s).and_then(|c| start.get(c)).copied(),
                    Operand::Fixed(at) => Some(*at),
                })
                .collect();
            let holds = k
                .residuals_at(&at)
                .iter()
                .all(|v| v.is_finite() && v.abs() <= ACCEPT);
            let ends: Vec<usize> = pts.iter().filter_map(class_of).collect();
            let unit = rolled.add(vec![*id], ends.clone(), &ends);
            if !holds {
                unmet.push(unit);
            }
        }
    }
    for unit in unmet {
        rolled.reject(unit);
    }
    let mut rank = 0usize;
    // The group that moves each free class, for a curve that can't be built again.
    let mut group_of: BTreeMap<usize, usize> = BTreeMap::new();
    // The solved groups, counted once every group is solved: the count must not use up the
    // work a later group needs to solve.
    let mut to_count = Vec::new();
    for members in groups.values() {
        let mut vars: Vec<usize> = Vec::new();
        let mut var_of: BTreeMap<usize, usize> = BTreeMap::new();
        let mut blocks = Vec::with_capacity(members.len());
        for i in members {
            let Some((id, k, pts)) = cons.get(*i) else {
                continue;
            };
            let pts: Vec<Pt> = pts
                .iter()
                .map(|r| match r {
                    Operand::Fixed(at) => Pt::At(*at),
                    Operand::Moving(s) => {
                        let c = class.get(*s).copied().unwrap_or(*s);
                        match fixed.get(&c) {
                            Some(at) => Pt::At(*at),
                            None => Pt::Var(*var_of.entry(c).or_insert_with(|| {
                                vars.push(c);
                                vars.len() - 1
                            })),
                        }
                    }
                })
                .collect();
            blocks.push(Block::new(*id, k, pts));
        }
        let n = vars.len().saturating_mul(3);
        let rows: usize = blocks.iter().map(|b| b.kind.rows(b.pts.len())).sum();
        let reads: Vec<usize> = members
            .iter()
            .filter_map(|i| cons.get(*i))
            .flat_map(|(_, _, pts)| pts.iter().filter_map(class_of))
            .filter(|c| fixed.contains_key(c))
            .collect();
        let group = rolled.add(blocks.iter().map(|b| b.id).collect(), vars.clone(), &reads);
        group_of.extend(vars.iter().map(|c| (*c, group)));
        if n > MAX_WIRE_VARS || rows > MAX_WIRE_ROWS {
            if rep.oversized.is_none_or(|o| o.unknowns <= n) {
                rep.oversized = Some(Oversized { unknowns: n, rows });
            }
            rolled.put_back(vars);
            continue;
        }
        if vars.iter().any(|c| rolled.is_back(*c)) {
            // It was to be solved against a place that is given up.
            continue;
        }
        let x0: Vec<f64> = vars
            .iter()
            .flat_map(|c| xyz(start.get(c).copied().unwrap_or_default()))
            .collect();
        let hold_var = held_class.and_then(|c| var_of.get(&c).copied());
        let mut x = Lm::Diverged;
        if let Some(h) = hold_var {
            x = lm(&blocks, n, &x0, Some(h), reach, work, stop)?;
            if matches!(&x, Lm::Done(x) if !blocks.iter().all(|b| b.holds(x))) {
                x = Lm::Diverged;
            }
        }
        if matches!(x, Lm::Diverged) {
            x = lm(&blocks, n, &x0, None, reach, work, stop)?;
        }
        match x {
            Lm::Done(x) if blocks.iter().all(|b| b.holds(&x)) => {
                for (v, c) in vars.iter().enumerate() {
                    let to = Block::at(&x, v);
                    // Where the group moved it, a join it met to what may be off did not.
                    if start
                        .insert(*c, to)
                        .is_some_and(|was| off(was, to) > ACCEPT)
                        && let Some(by) = movers.get_mut(c)
                    {
                        by.retain(|(_, off)| *off > ACCEPT);
                    }
                }
                if count {
                    to_count.push((blocks, n, rows, x));
                }
            }
            Lm::Done(x) => {
                rolled.name(blocks.iter().filter(|b| !b.holds(&x)).map(|b| b.id));
                rolled.put_back(vars);
            }
            Lm::Diverged => {
                rolled.reject(group);
            }
            // Out of work: this group and the ones after it stay where they are, and their
            // constraints are not said to conflict.
            Lm::OutOfTime => {
                rep.out_of_time = true;
                rolled.put_back(vars);
                reach = f64::NEG_INFINITY;
            }
        }
    }
    for (blocks, n, rows, x) in &to_count {
        match group_rank(blocks, *n, *rows, x, reach, work) {
            Some(r) => rank = rank.saturating_add(r),
            None => rep.uncounted = true,
        }
    }
    let mut unsolved = 0;
    if count {
        let classes: BTreeSet<usize> = class.iter().copied().collect();
        let free = classes.iter().filter(|c| !fixed.contains_key(c)).count();
        unsolved = free.saturating_mul(3);
        rep.dof = unsolved.saturating_sub(rank);
    }
    let classes = Classes {
        of: &class,
        places: &start,
        group_of: &group_of,
        movers: &movers,
    };
    let mut meter = Meter::new(kept + (limit - *work).max(0.0), placing_stop);
    let points = place(sys, &classes, &mut rolled, &mut meter);
    *work += meter.used();
    (rep.ok, rep.failing) = rolled.report();
    let points = match points {
        Ok(points) => points,
        Err(Short::Stopped) => return Err(Stopped),
        // Nothing that wasn't judged is kept, so no group takes a freedom.
        Err(Short::Spent) => {
            rep.dof = unsolved;
            rep.ok = false;
            rep.out_of_time = true;
            positions.clone()
        }
    };
    Ok(WireSolved {
        points,
        report: rep,
    })
}

/// A dense square matrix, row-major.
#[derive(Clone)]
struct Mat {
    rows: usize,
    cols: usize,
    data: Vec<f64>,
}

impl Mat {
    fn zeros(rows: usize, cols: usize) -> Mat {
        Mat {
            rows,
            cols,
            data: vec![0.0; rows.saturating_mul(cols)],
        }
    }
    fn get(&self, r: usize, c: usize) -> f64 {
        self.data.get(r * self.cols + c).copied().unwrap_or(0.0)
    }
    fn set(&mut self, r: usize, c: usize, v: f64) {
        if let Some(x) = self.data.get_mut(r * self.cols + c) {
            *x = v;
        }
    }
    fn add(&mut self, r: usize, c: usize, v: f64) {
        if let Some(x) = self.data.get_mut(r * self.cols + c) {
            *x += v;
        }
    }
    fn swap_rows(&mut self, a: usize, b: usize) {
        if a == b {
            return;
        }
        for c in 0..self.cols {
            self.data.swap(a * self.cols + c, b * self.cols + c);
        }
    }
}

/// `A x = b` by Gaussian elimination with partial pivoting, its multiply-adds added to `ops`
/// (rows it skips cost nothing); `None` when singular (the pin's `linalg::solve_counted`).
fn solve_counted(mut a: Mat, mut b: Vec<f64>, ops: &mut f64) -> Option<Vec<f64>> {
    let n = a.rows;
    if a.cols != n || b.len() != n {
        return None;
    }
    for k in 0..n {
        let mut piv = k;
        let mut best = a.get(k, k).abs();
        for r in k + 1..n {
            let v = a.get(r, k).abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        if !best.is_finite() || best <= 1e-300 {
            return None;
        }
        a.swap_rows(k, piv);
        b.swap(k, piv);
        let d = a.get(k, k);
        let bk = *b.get(k)?;
        for r in k + 1..n {
            let f = a.get(r, k) / d;
            if f == 0.0 {
                continue;
            }
            *ops += (n - k) as f64;
            for c in k..n {
                let v = a.get(k, c);
                a.add(r, c, -f * v);
            }
            *b.get_mut(r)? -= f * bk;
        }
    }
    let mut x = vec![0.0; n];
    for k in (0..n).rev() {
        let mut s = *b.get(k)?;
        for c in k + 1..n {
            s -= a.get(k, c) * *x.get(c)?;
        }
        *x.get_mut(k)? = s / a.get(k, k);
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// The rank of `a` by reduction to row echelon form (pivots past `tol`), its multiply-adds
/// added to `ops`; `None` once they pass `limit` (the pin's `linalg::rank_counted`).
fn rank_counted(mut a: Mat, tol: f64, ops: &mut f64, limit: f64) -> Option<usize> {
    let mut row = 0;
    for col in 0..a.cols {
        if row >= a.rows {
            break;
        }
        let mut piv = row;
        let mut best = a.get(row, col).abs();
        for r in row + 1..a.rows {
            let v = a.get(r, col).abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        if best.is_nan() || best <= tol {
            continue;
        }
        a.swap_rows(row, piv);
        let d = a.get(row, col);
        for c in 0..a.cols {
            let v = a.get(row, c) / d;
            a.set(row, c, v);
        }
        for r in 0..a.rows {
            if r == row {
                continue;
            }
            let f = a.get(r, col);
            if f == 0.0 {
                continue;
            }
            *ops += a.cols as f64;
            if *ops > limit {
                return None;
            }
            for c in 0..a.cols {
                let v = a.get(row, c);
                a.add(r, c, -f * v);
            }
        }
        row += 1;
    }
    Some(row)
}

/// Levenberg–Marquardt on one connected group of `n` unknowns from `x0`; with `hold`, that
/// unknown point is also pulled to where it starts. The damping is the same for every
/// unknown (so a step moves the points as little as it can) and scales with the largest
/// curvature (so a group solves alike at any size); no point moves more than [`MAX_STEP`] of
/// the group's size in one step.
fn lm(
    blocks: &[Block],
    n: usize,
    x0: &[f64],
    hold: Option<usize>,
    limit: f64,
    work: &mut f64,
    stop: &Stop,
) -> Result<Lm, Stopped> {
    let target = hold.map(|h| Block::at(x0, h));
    let residuals = |x: &[f64]| -> Vec<f64> {
        let mut r = Vec::new();
        for b in blocks {
            b.residuals(x, &mut r);
        }
        if let (Some(h), Some(t)) = (hold, target) {
            let p = Block::at(x, h);
            r.extend([p.x - t.x, p.y - t.y, p.z - t.z]);
        }
        r
    };
    let cost = |r: &[f64]| r.iter().map(|v| v * v).sum::<f64>();
    // The group's size: every point its constraints read, fixed ones too.
    let size = {
        let all = blocks.iter().flat_map(|b| b.pts.iter()).map(|p| match p {
            Pt::Var(v) => Block::at(x0, *v),
            Pt::At(q) => *q,
        });
        let far = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let near = Point3::new(-f64::INFINITY, -f64::INFINITY, -f64::INFINITY);
        let (lo, hi) = all.fold((far, near), |(lo, hi), p| {
            (
                Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
            )
        });
        if lo.x <= hi.x {
            dist(lo, hi).max(1.0)
        } else {
            1.0
        }
    };
    let mut x = x0.to_vec();
    let mut r = residuals(&x);
    let mut costs = vec![cost(&r)];
    let mut lambda = 1e-3;
    let mut nudges = 0;
    for _ in 0..MAX_ITERS {
        stop.check()?;
        if r.iter().all(|v| v.abs() < TOL) {
            break;
        }
        if let Some(was) = costs
            .len()
            .checked_sub(STALL_ITERS + 1)
            .and_then(|i| costs.get(i))
        {
            let now = costs.last().copied().unwrap_or(0.0);
            if was - now <= STALL_DECREASE * was && r.iter().any(|v| v.abs() > STALL_RESIDUAL) {
                break;
            }
        }
        // (JᵀJ + λI) dx = −Jᵀr, built constraint by constraint over the unknowns each reads.
        let mut a = Mat::zeros(n, n);
        let mut g = vec![0.0; n];
        for b in blocks {
            let rows = b.jacobian(&x);
            let cols: Vec<usize> = b
                .vars
                .iter()
                .flat_map(|v| [3 * v, 3 * v + 1, 3 * v + 2])
                .collect();
            for row in &rows {
                for (i, ci) in cols.iter().enumerate() {
                    let ji = row.d.get(i).copied().unwrap_or(0.0);
                    if ji == 0.0 {
                        continue;
                    }
                    if let Some(gi) = g.get_mut(*ci) {
                        *gi -= ji * row.v;
                    }
                    for (j, cj) in cols.iter().enumerate() {
                        let jj = row.d.get(j).copied().unwrap_or(0.0);
                        if jj != 0.0 {
                            a.add(*ci, *cj, ji * jj);
                        }
                    }
                }
            }
        }
        if let (Some(h), Some(t)) = (hold, target) {
            let p = Block::at(&x, h);
            for (axis, v) in [p.x - t.x, p.y - t.y, p.z - t.z].into_iter().enumerate() {
                a.add(3 * h + axis, 3 * h + axis, 1.0);
                if let Some(gi) = g.get_mut(3 * h + axis) {
                    *gi -= v;
                }
            }
        }
        let top = (0..n).map(|c| a.get(c, c)).fold(0.0f64, f64::max);
        // How far a point has still to go, from the residuals that are lengths and the held
        // point's distance from where it was put.
        let held_off = hold
            .zip(target)
            .map_or(0.0, |(h, t)| dist(Block::at(&x, h), t));
        let off_mm = blocks
            .iter()
            .filter(|b| b.kind.in_mm())
            .fold(held_off, |m, b| {
                let mut v = Vec::new();
                b.residuals(&x, &mut v);
                v.iter().fold(m, |m, r| m.max(r.abs()))
            });
        let mut improved = false;
        for _ in 0..12 {
            if *work > limit {
                // Out of work, though perhaps already solved to what is accepted.
                return Ok(if r.iter().all(|v| v.abs() <= ACCEPT) {
                    Lm::Done(x)
                } else {
                    Lm::OutOfTime
                });
            }
            let mut damped = a.clone();
            for c in 0..n {
                damped.add(c, c, lambda * (top + 1e-12));
            }
            let Some(mut dx) = solve_counted(damped, g.clone(), work) else {
                lambda *= 10.0;
                continue;
            };
            // At least twice what is still off, so a length asked to grow far gets there.
            let reach = (MAX_STEP * size).max(2.0 * off_mm);
            let origin = Point3::new(0.0, 0.0, 0.0);
            let longest = (0..n / 3)
                .map(|v| dist(Block::at(&dx, v), origin))
                .fold(0.0f64, f64::max);
            if longest > reach {
                let s = reach / longest;
                for v in &mut dx {
                    *v *= s;
                }
            }
            let trial: Vec<f64> = x.iter().zip(&dx).map(|(a, b)| a + b).collect();
            let rt = residuals(&trial);
            if rt.iter().all(|v| v.is_finite()) && cost(&rt) < cost(&r) {
                x = trial;
                r = rt;
                lambda = (lambda / 3.0).max(1e-12);
                improved = true;
                break;
            }
            lambda *= 4.0;
        }
        costs.push(cost(&r));
        if !improved {
            // No step lowers the cost: a constraint whose residual does not change to first
            // order where it starts (lines exactly or nearly parallel that must make an angle,
            // the through point of a semicircle whose radius must change) stalls the rest. Its
            // own points are nudged off that start, a few times at most; not while a dragged
            // point is pulled (that pass's compromise is thrown away anyway).
            if hold.is_none() && nudges < MAX_NUDGES && nudge(blocks, &mut x, nudges) {
                nudges += 1;
                r = residuals(&x);
                // The stall window starts again from the nudged start.
                costs.clear();
                costs.push(cost(&r));
                lambda = 1e-3;
                continue;
            }
            break;
        }
    }
    Ok(if x.iter().all(|v| v.is_finite()) {
        Lm::Done(x)
    } else {
        Lm::Diverged
    })
}

/// Move the free points of the constraints still off by a thousandth of each one's own size
/// (the shortest step between its consecutive points: a line's length, not the gap between
/// two lines), in directions fixed by `round` (the same every run). Returns whether any moved.
fn nudge(blocks: &[Block], x: &mut [f64], round: usize) -> bool {
    let mut moved = false;
    let stuck: Vec<&Block> = blocks.iter().filter(|b| !b.holds(x)).collect();
    for b in stuck {
        let at: Vec<Point3> = b
            .pts
            .iter()
            .map(|p| match p {
                Pt::Var(v) => Block::at(x, *v),
                Pt::At(q) => *q,
            })
            .collect();
        let size = at
            .windows(2)
            .filter_map(|w| match w {
                [a, b] => Some(dist(*a, *b)),
                _ => None,
            })
            .filter(|d| *d > 1e-9)
            .fold(f64::INFINITY, f64::min);
        let size = if size.is_finite() { size } else { 1.0 };
        for v in &b.vars {
            for axis in 0..3 {
                let k = (3 * v + axis + 7 * round) as f64 + 1.0;
                if let Some(c) = x.get_mut(3 * v + axis) {
                    *c += 1e-3 * size * ((k * 0.618_033_988_749_895).fract() - 0.5);
                    moved = true;
                }
            }
        }
    }
    moved
}

/// The rank of a solved group's constraints, the freedoms they take, its work added to
/// `work`; `None` when the solve's work runs out.
fn group_rank(
    blocks: &[Block],
    n: usize,
    rows: usize,
    x: &[f64],
    limit: f64,
    work: &mut f64,
) -> Option<usize> {
    if *work > limit {
        return None;
    }
    let mut j = Mat::zeros(rows, n);
    let mut row = 0;
    for b in blocks {
        for r in b.jacobian(x) {
            for (i, v) in b.vars.iter().enumerate() {
                for axis in 0..3 {
                    j.set(
                        row,
                        3 * v + axis,
                        r.d.get(3 * i + axis).copied().unwrap_or(0.0),
                    );
                }
            }
            row += 1;
        }
    }
    rank_counted(j, 1e-8, work, limit)
}
