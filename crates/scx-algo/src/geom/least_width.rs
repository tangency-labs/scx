// Written for solidcorex. Apache-2.0.
//! The least distance between two parallel planes with a set of points between them
//! ([`least_width`]): the size of the narrowest flatness, parallelism or perpendicularity zone that
//! holds measured points. A verdict rests on it, so both a lower and an upper bound are proved.
//!
//! **The width a way.** Planes facing the unit way `n` are `w(n) = max p.n - min p.n` apart. For any
//! mean `d` of differences of two points, `w(n) >= d.n`: a weighted mean of such differences is a
//! lower bound for every way at once.
//!
//! **The search.** The ways are cut into cells: all ways, up to their sign, into the triangles two
//! to a face of three faces of a cube, and the ways that turn about an axis into the four sides of
//! a square. The halves of a cell meet at the middle of its longest side, whose place on the cube's
//! face is an exact double, so the cells always cover all ways. In a cell with the corner ways `u_i`
//! every way is a mean of them, shortened by no more than the cell's size makes it, which gives
//! `w(n) >= min_i d.u_i` over the cell. The best `d` is found with the narrowest way of the flat
//! cell, as the two sides of a small matrix game on the points that reach farthest: the two bounds
//! then differ by the square of the cell's size alone. A cell that cannot hold a way as narrow as
//! the narrowest met is dropped, a cell with its bounds within the accuracy is done, and any other
//! is halved. Points that reach farthest nowhere in a cell are dropped with their proof for its
//! halves, so a small cell reads few of a large set.
//!
//! **Rounding.** The points are read from the middle of their box, so what counts is the size of the
//! set, not how far out it stands: [`WIDTH_ROUNDINGS`] roundings of it, included in both bounds.
//! Of points that reach as far the one with the least coordinates is taken, so their order changes no
//! bit of the answer.

use core::fmt;
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::rc::Rc;

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::error::ErrorKind;
use scx_num::vector3d::{Point3, UnitVec3, Vec3, sqrt};

/// Which ways two parallel planes may face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Facing {
    /// Any way: a flatness zone, held by nothing.
    Any,
    /// At the angle they stand at to this axis, turned about it by any angle: a zone square to one
    /// datum plane (perpendicularity), whose normal is the axis.
    About(UnitVec3),
    /// Only the way they are given: a zone parallel to a datum plane.
    Held,
}

/// The narrowest pair of planes ([`least_width`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LeastWidth {
    /// The points lie between two planes facing [`Self::normal`] this far apart, proved. The least
    /// width is no more, but for planes that turn about an axis: there the way is itself rounded, and
    /// it is no more than this and three times the rounding.
    pub width: f64,
    /// No two planes that may face as asked and hold the points are nearer to each other, proved.
    /// Below [`Self::width`] by no more than the accuracy asked for, or twice the rounding where that
    /// is more, and seven times the rounding besides (four times for planes that face any way).
    pub at_least: f64,
    /// The part of each bound that is allowance for rounding, `2.1e-12` for a set that reaches 100
    /// from its middle.
    pub rounding: f64,
    /// The way the planes face, on the side of the way given.
    pub normal: UnitVec3,
    /// A point of the plane halfway between them, to the rounding of its coordinates.
    pub middle: Point3,
    /// Whether planes were found that face a way more than a thousandth of a radian from
    /// [`Self::normal`] and are as narrow to within the accuracy and the rounding. Of the ways
    /// found the one nearest to the way given is the answer then (of two just as near, either), and
    /// the width is what it is whichever it is. `false` is no proof that there are none: the search
    /// ends once the width is known.
    pub tied: bool,
}

/// Why [`least_width`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NoWidth {
    /// No points.
    NoPoints,
    /// A coordinate is not finite, or the set is too large for its size to be.
    NotFinite,
    /// The accuracy is not above zero and finite.
    Accuracy,
    /// The points fix no way: they lie on one line (or, for planes that turn about an axis, on one
    /// line along it) to within rounding, so planes facing many ways hold them equally well.
    OnOneLine,
    /// The budget ran out. What it had proved by then may already settle a limit.
    Exhausted {
        /// The budget.
        budget: Exhausted,
        /// The least width is no less, proved.
        at_least: f64,
        /// The least width is no more, proved.
        at_most: f64,
    },
    /// The caller stopped it.
    Stopped,
}

impl NoWidth {
    /// The error's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoPoints => "width_no_points",
            Self::NotFinite => "width_not_finite",
            Self::Accuracy => "width_accuracy",
            Self::OnOneLine => "width_on_one_line",
            Self::Exhausted { .. } => "budget_exhausted",
            Self::Stopped => "stopped",
        }
    }
}

impl fmt::Display for NoWidth {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoPoints => f.write_str("there are no points"),
            Self::NotFinite => f.write_str("a point is not finite"),
            Self::Accuracy => f.write_str("the accuracy is not above zero"),
            Self::OnOneLine => f.write_str("the points lie on one line and fix no plane"),
            Self::Exhausted {
                budget,
                at_least,
                at_most,
            } => write!(f, "{budget}: the width is from {at_least} to {at_most}"),
            Self::Stopped => Stopped.fmt(f),
        }
    }
}

impl std::error::Error for NoWidth {}

/// The rounding allowed for, in units of `f64::EPSILON` times the distance of the farthest point
/// from the middle of the set. A mean of differences of two points along a way of the search is
/// within 43 of them. A way about an axis is itself rounded, as the axis and the way given are:
/// that adds at most 52.
pub const WIDTH_ROUNDINGS: f64 = 96.0;

/// The rounding of a set so small that the squares of its sizes are no doubles.
const SMALLEST: f64 = 1e-150;

/// How many points are read between two looks at the budget and the stop.
const POINTS_AT_ONCE: usize = 4096;

/// The most halvings of a cell: the places of its corners are exact doubles to there.
const MAX_HALVINGS: u32 = 96;

/// The most steps of one cell's game: each adds a point that reaches farther, and four to eight are
/// the rule. A game cut short leaves bounds that hold, wider.
const MAX_STEPS: usize = 32;

/// The angle, in radians, from which two ways are told apart ([`LeastWidth::tied`]).
const APART: f64 = 1e-3;

type V = [f64; 3];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn length(a: V) -> f64 {
    sqrt(dot(a, a))
}

fn unit(a: V) -> V {
    let l = length(a);
    a.map(|x| x / l)
}

fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// A cell the search starts from: its face of the cube and its corners there.
type FirstCell = (u8, Vec<[f64; 2]>);

/// The ways the planes may face, and what the points are to them. A way is read as a vector `v` a
/// point's reading `q` has the place `q.v` along.
#[derive(Clone, Copy)]
enum Ways {
    /// Every way; a reading is the point itself.
    All,
    /// `v = (1, cos, sin)` of the turn; a reading is the point's fixed place along the axis and its
    /// two places across it, each times its share of the way.
    Turn {
        /// The axis times its share.
        fixed: V,
        /// The two ways across it, times theirs.
        across: [V; 2],
    },
}

impl Ways {
    fn read(&self, p: V) -> V {
        match self {
            Self::All => p,
            Self::Turn { fixed, across } => [dot(p, *fixed), dot(p, across[0]), dot(p, across[1])],
        }
    }

    /// The corner at the exact place `at` on the face `face`.
    fn corner(&self, face: u8, at: [f64; 2]) -> V {
        let [a, b] = at;
        match self {
            Self::All => unit(match face {
                0 => [a, b, 1.0],
                1 => [1.0, a, b],
                _ => [b, 1.0, a],
            }),
            Self::Turn { .. } => {
                let [x, y] = match face {
                    0 => [1.0, a],
                    1 => [-a, 1.0],
                    2 => [-1.0, -a],
                    _ => [a, -1.0],
                };
                let l = sqrt(x * x + y * y);
                [1.0, x / l, y / l]
            }
        }
    }

    /// The way in the cell at the mean of its corners with the weights `by`.
    fn mean(&self, corners: &[V], by: V) -> V {
        let mut m = [0.0; 3];
        for (c, w) in corners.iter().zip(by) {
            m = [m[0] + w * c[0], m[1] + w * c[1], m[2] + w * c[2]];
        }
        match self {
            Self::All => unit(m),
            Self::Turn { .. } => {
                let l = sqrt(m[1] * m[1] + m[2] * m[2]);
                [1.0, m[1] / l, m[2] / l]
            }
        }
    }

    /// How short a mean of the corners can be, at least: only the turning part is a mean.
    fn shortest(&self, corners: &[V]) -> f64 {
        match (self, corners) {
            (Self::Turn { .. }, [a, b]) => sqrt((0.5 * (1.0 + a[1] * b[1] + a[2] * b[2])).max(0.0)),
            _ => 1.0,
        }
    }

    /// The least and the greatest that `d.v` can be over the cell, from its values at the corners.
    fn range(&self, corners: &[V], shortest: f64, d: V) -> [f64; 2] {
        let fixed = match self {
            Self::All => 0.0,
            Self::Turn { .. } => d[0],
        };
        let part = |c: &V| match self {
            Self::All => dot(d, *c),
            Self::Turn { .. } => d[1] * c[1] + d[2] * c[2],
        };
        let lo = corners.iter().map(part).fold(f64::INFINITY, f64::min);
        let hi = corners.iter().map(part).fold(f64::NEG_INFINITY, f64::max);
        match self {
            // a way of the cell is a mean of the corners over its length, at most 1: a value of
            // one sign keeps it, and the width is never below zero nor a point's lead past its size
            Self::All => [lo.max(0.0), if hi <= 0.0 { hi } else { f64::INFINITY }],
            Self::Turn { .. } => [
                fixed + if lo >= 0.0 { lo } else { lo / shortest },
                fixed + if hi <= 0.0 { hi } else { hi / shortest },
            ],
        }
    }

    /// The unit way in space of `v`.
    fn way(&self, v: V) -> V {
        match self {
            Self::All => v,
            Self::Turn { fixed, across } => {
                let at = |i: fn(&V) -> f64| i(fixed) + v[1] * i(&across[0]) + v[2] * i(&across[1]);
                unit([at(|x| x[0]), at(|x| x[1]), at(|x| x[2])])
            }
        }
    }
}

/// A set of ways: a face, its corners' exact places on it, and the points that can reach farthest
/// either way somewhere in it.
struct Cell {
    face: u8,
    places: Vec<[f64; 2]>,
    halvings: u32,
    top: Rc<[V]>,
    low: Rc<[V]>,
}

/// What is known of a cell: no way in it is narrower than `at_least`, and `way` is `width` wide.
#[derive(Clone, Copy)]
struct Known {
    at_least: f64,
    width: f64,
    way: V,
}

/// A cell still open, the one with the least bound taken first, the one made first of two.
struct Open {
    known: Known,
    made: u64,
    cell: Cell,
}

impl PartialEq for Open {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Open {}
impl PartialOrd for Open {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Open {
    fn cmp(&self, o: &Self) -> Ordering {
        let least = o.known.at_least.total_cmp(&self.known.at_least);
        least.then(o.made.cmp(&self.made))
    }
}

/// Why a cell was not read to its end.
enum Ended {
    Exhausted(Exhausted),
    Stopped,
}

/// Pays for reading `points` points: a unit, and one more for every 64.
fn pay(budget: &mut Budget, stop: &Stop, points: usize) -> Result<(), Ended> {
    budget
        .charge(1 + points as u64 / 64)
        .map_err(Ended::Exhausted)?;
    stop.check().map_err(|_| Ended::Stopped)
}

/// Reads all of `points` with `each`, every block of them paid and the stop asked before it is read.
fn walk<P>(
    points: &[P],
    budget: &mut Budget,
    stop: &Stop,
    mut each: impl FnMut(&P),
) -> Result<(), Ended> {
    for block in points.chunks(POINTS_AT_ONCE) {
        pay(budget, stop, block.len())?;
        block.iter().for_each(&mut each);
    }
    Ok(())
}

/// Which of two points comes first, by their coordinates.
fn order(a: V, b: V) -> Ordering {
    let each = a.iter().zip(&b).map(|(x, y)| x.total_cmp(y));
    each.fold(Ordering::Equal, Ordering::then)
}

/// The point that reaches farthest, and how far: of equals the first by its coordinates, in whatever
/// order they are met.
struct Farthest {
    at: f64,
    point: V,
}

impl Farthest {
    const NONE: Self = Self {
        at: f64::NEG_INFINITY,
        point: [0.0; 3],
    };

    fn meet(&mut self, at: f64, point: V) {
        if at > self.at || (at == self.at && order(point, self.point).is_lt()) {
            *self = Self { at, point };
        }
    }
}

/// The reading farthest along `v`.
fn farthest(points: &[V], v: V) -> V {
    let mut best = Farthest::NONE;
    for &p in points {
        best.meet(dot(p, v), p);
    }
    best.point
}

/// The sets of one, two or three of the first `n` places, each in order: its places, and how many
/// of the three they are.
fn sets(n: usize) -> impl Iterator<Item = ([usize; 3], usize)> {
    (1_u32..1 << n)
        .filter(|s| s.count_ones() <= 3)
        .map(move |s| {
            let mut places = [0; 3];
            for (place, i) in places.iter_mut().zip((0..n).filter(|i| s >> i & 1 == 1)) {
                *place = i;
            }
            (places, s.count_ones() as usize)
        })
}

/// The cofactors of the square of the first `size` (one, two or three) of `rows` and `columns` in
/// `m`.
fn cofactors(m: &[V], rows: [usize; 3], columns: [usize; 3], size: usize) -> Option<[V; 3]> {
    let at = |r: usize, c: usize| -> Option<f64> {
        m.get(*rows.get(r)?)?.get(*columns.get(c)?).copied()
    };
    let mut out = [[0.0; 3]; 3];
    match size {
        1 => out[0][0] = 1.0,
        2 => {
            out[0] = [at(1, 1)?, -at(1, 0)?, 0.0];
            out[1] = [-at(0, 1)?, at(0, 0)?, 0.0];
        }
        _ => {
            let row = |r: usize| Some([at(r, 0)?, at(r, 1)?, at(r, 2)?]);
            let [a, b, c] = [row(0)?, row(1)?, row(2)?];
            out = [cross(b, c), cross(c, a), cross(a, b)];
        }
    }
    Some(out)
}

/// The most rows of a [`game`]: no more than three of them keep a weight, and a step of the search
/// adds one.
const ROWS: usize = 4;

/// The answer of the game with the pay `m[row][column]`, `columns` of them and at most [`ROWS`]
/// rows: the weights of the rows whose least mean pay over the columns is greatest, and the weights
/// of the columns whose greatest mean pay over the rows is least. The two are equal; each is found
/// among the square parts of the game, one of which holds both, and compared by its own value, so
/// rounding makes them a little worse and never wrong.
// perf: a step of a cell plays one game, so nothing here is on the heap.
fn game(m: &[V], columns: usize) -> ([f64; ROWS], V) {
    let mut best_rows = (f64::NEG_INFINITY, [0.0; ROWS]);
    let mut best_columns = (f64::INFINITY, [0.0; 3]);
    for (r, size) in sets(m.len()) {
        for (c, _) in sets(columns).filter(|(_, n)| *n == size) {
            let Some(co) = cofactors(m, r, c, size) else {
                continue;
            };
            let by_row = co.map(|x| x[0] + x[1] + x[2]);
            let by_column =
                [0, 1, 2].map(|j: usize| co.iter().filter_map(|x| x.get(j)).sum::<f64>());
            // weights are of one sign: means of the rows or the columns. Each is shared by its own
            // sum: the two differ by their rounding, and where the square is singular that is all
            // there is of them, so weights of 0 would pass as a mean and name no way
            let shares = |w: V| {
                let whole: f64 = w.iter().sum();
                let w = w.map(|x| x / whole);
                (whole.is_finite() && w.iter().all(|x| *x >= 0.0)).then_some(w)
            };
            if let Some(w) = shares(by_row) {
                let mut full = [0.0; ROWS];
                for (i, w) in r.iter().zip(w).take(size) {
                    if let Some(x) = full.get_mut(*i) {
                        *x = w;
                    }
                }
                let mean = |j: usize| {
                    let parts = m.iter().zip(&full).filter_map(|(x, w)| Some(x.get(j)? * w));
                    parts.sum::<f64>()
                };
                let value = (0..columns).map(mean).fold(f64::INFINITY, f64::min);
                if value > best_rows.0 {
                    best_rows = (value, full);
                }
            }
            if let Some(w) = shares(by_column) {
                let mut full = [0.0; 3];
                for (j, w) in c.iter().zip(w).take(size) {
                    if let Some(x) = full.get_mut(*j) {
                        *x = w;
                    }
                }
                let value = m
                    .iter()
                    .map(|x| dot(*x, full))
                    .fold(f64::NEG_INFINITY, f64::max);
                if value < best_columns.0 {
                    best_columns = (value, full);
                }
            }
        }
    }
    (best_rows.1, best_columns.1)
}

/// The search over one set of ways.
struct Search {
    ways: Ways,
    rounding: f64,
    /// How near a cell's two bounds are to be.
    accuracy: f64,
}

impl Search {
    /// The bounds over `cell`, no closer than they need be once no way in it is as narrow as `best`;
    /// its points thinned to those that can reach farthest in it.
    fn read(
        &self,
        cell: &mut Cell,
        best: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Known, Ended> {
        let corners: Vec<V> = cell
            .places
            .iter()
            .map(|&at| self.ways.corner(cell.face, at))
            .collect();
        let shortest = self.ways.shortest(&corners);
        let third = 1.0 / corners.len() as f64;
        let mut way = self.ways.mean(&corners, [third; 3]);
        let mut known = Known {
            at_least: 0.0,
            width: f64::INFINITY,
            way,
        };
        // the differences the game is played on, and their weights
        let mut cuts: Vec<V> = Vec::new();
        for step in 0..MAX_STEPS {
            pay(budget, stop, cell.top.len() + cell.low.len())?;
            let (high, low) = (
                farthest(&cell.top, way),
                farthest(&cell.low, way.map(|x| -x)),
            );
            let d = sub(high, low);
            let width = dot(d, way).max(0.0);
            if width < known.width {
                known = Known {
                    width,
                    way,
                    ..known
                };
            }
            if step == 0 {
                // a point behind another at every way of the cell reaches farthest at none
                let margin = 0.25 * self.rounding;
                let keep = |from: V, sign: f64| {
                    let ways = self.ways;
                    let corners = corners.clone();
                    move |p: &V| {
                        let lead = sub(*p, from).map(|x| sign * x);
                        ways.range(&corners, shortest, lead)[1] >= -margin
                    }
                };
                let (top, low) = (keep(high, 1.0), keep(low, -1.0));
                cell.top = cell.top.iter().copied().filter(top).collect();
                cell.low = cell.low.iter().copied().filter(low).collect();
            }
            if cuts.contains(&d) {
                break;
            }
            cuts.push(d);
            let pays: Vec<V> = cuts
                .iter()
                .map(|d| {
                    let mut row = [0.0; 3];
                    for (x, c) in row.iter_mut().zip(&corners) {
                        *x = dot(*d, *c);
                    }
                    row
                })
                .collect();
            let (rows, columns) = game(&pays, corners.len());
            let mut mean = [0.0; 3];
            for (d, w) in cuts.iter().zip(&rows) {
                mean = [mean[0] + w * d[0], mean[1] + w * d[1], mean[2] + w * d[2]];
            }
            let least = self.ways.range(&corners, shortest, mean)[0];
            known.at_least = known.at_least.max(least);
            if self.past(known.at_least, best)
                || known.width - known.at_least <= 0.5 * self.accuracy
            {
                break;
            }
            way = self.ways.mean(&corners, columns);
            let mut used = rows.iter();
            cuts.retain(|_| used.next().is_some_and(|w| *w > 0.0));
        }
        Ok(known)
    }

    /// Whether a cell with the bound `at_least` has no way as narrow as `best`. The two are rounded
    /// each its own way: only a bound past `best` by more than the rounding tells it. The cell of the
    /// narrowest way stays.
    fn past(&self, at_least: f64, best: f64) -> bool {
        at_least > best + self.rounding
    }

    /// The two halves of `cell`, cut across its longest side.
    fn halves(cell: &Cell) -> Option<[Cell; 2]> {
        let far = |a: &[f64; 2], b: &[f64; 2]| {
            let (x, y) = (a[0] - b[0], a[1] - b[1]);
            x * x + y * y
        };
        let part = |places: Vec<[f64; 2]>| Cell {
            face: cell.face,
            places,
            halvings: cell.halvings + 1,
            top: cell.top.clone(),
            low: cell.low.clone(),
        };
        let middle = |a: [f64; 2], b: [f64; 2]| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
        match *cell.places.as_slice() {
            [a, b] => {
                let m = middle(a, b);
                Some([part(vec![a, m]), part(vec![m, b])])
            }
            [a, b, c] => {
                let sides = [(a, b, c), (b, c, a), (c, a, b)];
                let (a, b, c) = sides.into_iter().reduce(|s, t| {
                    if far(&t.0, &t.1) > far(&s.0, &s.1) {
                        t
                    } else {
                        s
                    }
                })?;
                let m = middle(a, b);
                Some([part(vec![a, m, c]), part(vec![m, b, c])])
            }
            _ => None,
        }
    }

    /// The least bound over all ways, and every way found that is as narrow to within the accuracy
    /// and the rounding.
    fn run(
        &self,
        cells: Vec<Cell>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Vec<Known>), NoWidth> {
        let mut best = f64::INFINITY;
        let mut done: Vec<Known> = Vec::new();
        let mut open: BinaryHeap<Open> = BinaryHeap::new();
        let mut made = 0;
        let nothing = Known {
            at_least: 0.0,
            width: f64::INFINITY,
            way: [0.0; 3],
        };
        let mut next: Vec<(Cell, Known)> = cells.into_iter().map(|c| (c, nothing)).collect();
        loop {
            let mut waiting = next.into_iter();
            while let Some((mut cell, over)) = waiting.next() {
                let known = match self.read(&mut cell, best, budget, stop) {
                    Ok(known) => known,
                    Err(Ended::Stopped) => return Err(NoWidth::Stopped),
                    Err(Ended::Exhausted(budget)) => {
                        let left = waiting.map(|(_, k)| k).chain([over]);
                        let left = left.chain(open.iter().map(|o| o.known)).chain(done);
                        let least = left.map(|k| k.at_least).fold(best, f64::min);
                        return Err(NoWidth::Exhausted {
                            budget,
                            at_least: (least - self.rounding).max(0.0),
                            at_most: best + self.rounding,
                        });
                    }
                };
                // a half is no wider open than its whole was
                let at_least = known.at_least.max(over.at_least);
                let known = Known { at_least, ..known };
                best = best.min(known.width);
                if self.past(known.at_least, best) {
                    continue;
                }
                if known.width - known.at_least <= self.accuracy || cell.halvings >= MAX_HALVINGS {
                    done.push(known);
                } else {
                    made += 1;
                    open.push(Open { known, made, cell });
                }
            }
            let Some(o) = open.pop().filter(|o| !self.past(o.known.at_least, best)) else {
                break;
            };
            let halves = Self::halves(&o.cell).into_iter().flatten();
            next = halves.map(|c| (c, o.known)).collect();
        }
        done.retain(|k| !self.past(k.at_least, best));
        let least = done.iter().map(|k| k.at_least).fold(best, f64::min);
        done.retain(|k| k.width <= best + self.accuracy + self.rounding);
        Ok((least, done))
    }
}

/// The least distance between two parallel planes that hold `points` between them or on them, for
/// planes that face `normal` or turn from it as `facing` says.
///
/// The answer is two proved bounds, all rounding included: planes [`LeastWidth::width`] apart do hold
/// the points, and none nearer than [`LeastWidth::at_least`] do. A zone of a size not below
/// `width` holds the points and a zone smaller than `at_least` does not; between the two the points
/// are too near the limit to tell. For planes that turn about an axis, the first of these needs
/// three times the rounding more (see [`LeastWidth::width`]). `accuracy` is how far apart the two
/// may be, in the points' unit (the rounding comes on top, see [`LeastWidth::at_least`]). It is the
/// least of all ways the planes may face, not of those near `normal`.
///
/// The order of the points changes nothing, and points given twice only what the budget pays. A set that is turned or moved
/// has the same width to within the two bounds.
///
/// ```
/// use scx_algo::geom::least_width::{Facing, least_width};
/// use scx_num::budget::{Budget, Stop};
/// use scx_num::vector3d::{Point3, UnitVec3};
///
/// // A square plate 40 across with one corner 0.2 up.
/// let plate = [(0.0, 0.0, 0.0), (40.0, 0.0, 0.0), (40.0, 40.0, 0.2), (0.0, 40.0, 0.0)]
///     .map(|(x, y, z)| Point3::new(x, y, z));
/// let width = |facing| {
///     least_width(&plate, UnitVec3::Z, facing, 1e-9, &mut Budget::new(100_000), &Stop::new())
///         .unwrap()
/// };
/// // Held level the planes are 0.2 apart; free to lean, they halve that.
/// assert!((width(Facing::Held).width - 0.2).abs() < 1e-11);
/// let free = width(Facing::Any);
/// assert!(free.at_least <= 0.1 && (free.width - 0.1).abs() < 1e-5);
/// ```
///
/// # Errors
///
/// [`NoWidth`]. The budget pays a unit for each step of a cell and one more for every 64 points it
/// reads, and the same for each time the whole set is read to begin with (eight at most), before
/// it is.
pub fn least_width(
    points: &[Point3],
    normal: UnitVec3,
    facing: Facing,
    accuracy: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<LeastWidth, NoWidth> {
    if !(accuracy > 0.0 && accuracy.is_finite()) {
        return Err(NoWidth::Accuracy);
    }
    let ended = |e: Ended| match e {
        Ended::Stopped => NoWidth::Stopped,
        Ended::Exhausted(budget) => NoWidth::Exhausted {
            budget,
            at_least: 0.0,
            at_most: f64::INFINITY,
        },
    };
    let (mut finite, mut lo, mut hi) = (true, [f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    walk(points, budget, stop, |p| {
        finite &= p.to_vec().is_finite();
        for ((l, h), x) in lo.iter_mut().zip(&mut hi).zip([p.x, p.y, p.z]) {
            *l = l.min(x);
            *h = h.max(x);
        }
    })
    .map_err(ended)?;
    if points.is_empty() {
        return Err(NoWidth::NoPoints);
    }
    if !finite {
        return Err(NoWidth::NotFinite);
    }
    // + 0.0: a negative zero is a zero
    let middle = |i: fn(V) -> f64| 0.5 * i(lo) + 0.5 * i(hi) + 0.0;
    let centre = [middle(|v| v[0]), middle(|v| v[1]), middle(|v| v[2])];
    let (mut from_middle, mut size): (Vec<V>, f64) = (Vec::new(), 0.0);
    walk(points, budget, stop, |p| {
        let p = sub([p.x, p.y, p.z], centre).map(|x| x + 0.0);
        // not-a-number is no size either
        let away = length(p);
        size = if away <= size { size } else { away };
        from_middle.push(p);
    })
    .map_err(ended)?;
    if !size.is_finite() {
        return Err(NoWidth::NotFinite);
    }
    let rounding = WIDTH_ROUNDINGS * f64::EPSILON * size + SMALLEST;
    // the last reading, of the answer itself, so that no search done is lost for want of it
    pay(budget, stop, 2 * points.len()).map_err(ended)?;
    let given: V = [normal.x, normal.y, normal.z];

    // The answer facing `way`, `at_least` proved for all ways (without its rounding).
    let answer = |way: V, at_least: f64, tied: bool| {
        let high = dot(farthest(&from_middle, way), way);
        let low = dot(farthest(&from_middle, way.map(|x| -x)), way);
        let to = 0.5 * (high + low);
        let middle = Point3::new(
            centre[0] + to * way[0],
            centre[1] + to * way[1],
            centre[2] + to * way[2],
        );
        let normal = Vec3::new(way[0], way[1], way[2]).normalized();
        Ok(LeastWidth {
            width: (high - low).max(0.0) + rounding,
            at_least: (at_least.min(high - low) - rounding).max(0.0),
            rounding,
            normal: normal.ok_or(NoWidth::NotFinite)?,
            middle,
            tied,
        })
    };
    let held = |way: V| answer(way, f64::INFINITY, false);

    let square: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let [a, b, c, d] = square;
    // how thin the set is to have no way of its own
    let thin = 4.0 * rounding;
    let (ways, places): (Ways, Vec<FirstCell>) = match facing {
        Facing::Held => return held(given),
        Facing::Any => {
            let mut far = |from: V| {
                let mut best = Farthest::NONE;
                walk(&from_middle, budget, stop, |p| {
                    best.meet(length(sub(*p, from)), *p);
                })
                .map_err(ended)?;
                Ok::<V, NoWidth>(best.point)
            };
            let from = far([0.0; 3])?;
            let line = sub(far(from)?, from);
            let along = length(line);
            let mut aside = 0.0_f64;
            walk(&from_middle, budget, stop, |p| {
                aside = aside.max(length(cross(sub(*p, from), line)) / along);
            })
            .map_err(ended)?;
            if along <= thin || aside <= thin {
                return Err(NoWidth::OnOneLine);
            }
            let faces = 0..3_u8;
            let cut = faces.flat_map(|f| [(f, vec![a, b, c]), (f, vec![a, c, d])]);
            (Ways::All, cut.collect())
        }
        Facing::About(axis) => {
            let axis: V = [axis.x, axis.y, axis.z];
            // square to the axis, from the world's axis least along it
            let [x, y, z] = axis.map(f64::abs);
            let least = if x <= y && x <= z {
                [1.0, 0.0, 0.0]
            } else if y <= z {
                [0.0, 1.0, 0.0]
            } else {
                [0.0, 0.0, 1.0]
            };
            let e = unit(cross(axis, least));
            let f = cross(axis, e);
            let (along, aside) = (dot(given, axis), length(cross(axis, given)));
            if aside == 0.0 {
                // the way of the axis itself: turning about it changes nothing. However little a
                // way leans, its turns are searched: a half turn moves each side of the points by
                // twice the lean, and so the width by up to four times it
                return held(given);
            }
            let ways = Ways::Turn {
                fixed: axis.map(|x| along * x),
                across: [e, f].map(|v| v.map(|x| aside * x)),
            };
            // from the point farthest from the axis, as the points' order is to change nothing
            // across the axis itself, not by the share the way has of it: how little the way leans
            // says nothing of how far apart the points stand
            let turning = |p: V, from: V| {
                let d = sub(p, from);
                let (x, y) = (dot(d, e), dot(d, f));
                sqrt(x * x + y * y)
            };
            let mut far = |from: V| {
                let mut best = Farthest::NONE;
                walk(&from_middle, budget, stop, |p| {
                    best.meet(turning(*p, from), *p);
                })
                .map_err(ended)?;
                Ok::<Farthest, NoWidth>(best)
            };
            let from = far([0.0; 3])?.point;
            if far(from)?.at <= thin {
                return Err(NoWidth::OnOneLine);
            }
            let side = |k: u8| (k, vec![[-1.0, 0.0], [1.0, 0.0]]);
            (ways, (0..4).map(side).collect())
        }
    };
    let mut readings: Vec<V> = Vec::new();
    walk(&from_middle, budget, stop, |p| readings.push(ways.read(*p))).map_err(ended)?;
    let readings: Rc<[V]> = readings.into();
    let cells = places.into_iter().map(|(face, places)| Cell {
        face,
        places,
        halvings: 0,
        top: readings.clone(),
        low: readings.clone(),
    });
    let search = Search {
        ways,
        rounding,
        // half, as the answer may be wider than the narrowest met by as much again
        accuracy: (0.5 * accuracy).max(rounding),
    };
    let (at_least, found) = search.run(cells.collect(), budget, stop)?;
    // of ways as narrow, the one nearest to the way given; the narrowest of those beside it
    let turned = |k: &Known| {
        let way = ways.way(k.way);
        // planes facing either side are the same planes
        let same_side = matches!(ways, Ways::Turn { .. }) || dot(way, given) >= 0.0;
        if same_side { way } else { way.map(|x| -x) }
    };
    let found: Vec<(V, f64)> = found.iter().map(|k| (turned(k), k.width)).collect();
    let near = |a: V, b: V| length(cross(a, b)) <= APART;
    let nearest = found.iter().copied().reduce(|s, t| {
        if dot(t.0, given) > dot(s.0, given) {
            t
        } else {
            s
        }
    });
    let Some((nearest, _)) = nearest else {
        return Err(NoWidth::NotFinite);
    };
    let beside = found.iter().copied().filter(|k| near(k.0, nearest));
    let (way, _) = beside.fold(
        (nearest, f64::INFINITY),
        |s, t| if t.1 < s.1 { t } else { s },
    );
    let tied = found.iter().any(|k| !near(k.0, way));
    answer(way, at_least, tied)
}
