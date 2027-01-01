// Written for solidcorex. Apache-2.0.
// After solidcore at commit ad0b97bd24: `solidcore-kernel/src/sweep/skin_through_stack.rs` and its
// use in `primitive/primitive_creation/p3/construct.rs` (`through_stack`).
// Upstream record (verbatim from there): Not upstream: skins through sections stacked on parallel
// planes that neither fold back nor turn inside out between sections of very different size.
// Changes: one wall at a time; the skin is `skin_hermite`'s, its slopes homogeneous; a wall made
// again that is not proved apart owes `Owed::HeightSlices`; the refusal says what was seen of the last
// wall tried and where on it; a wall seen wrong that is kept is warned of; the reading is paid for.

//! A loft's wall that runs back past a section, or through itself, between sections on parallel
//! planes, and the wall made in its place ([`remade`]).
//!
//! The interpolating skin spaces its sections by how far their points move. Where a wide section
//! lies close over a narrow one most of that is sideways, and the height overshoots: the wall runs
//! up, down and up again. Spaced by the heights the sections' sizes overshoot instead, through zero
//! too.
//!
//! **Seen wrong** ([`wrong`]). The wall is read on a grid, and its contours at heights of the stack
//! are joined up from it. It is wrong where it passes an end plane, folds through an inner
//! section's plane, shrinks to a point and opens on the far side, or where a contour crosses itself
//! or bounds an inside turned out; and only where a finer grid says so too. This chooses between two
//! constructions and proves nothing of either: a wall not seen wrong is made as it always was, and
//! what [`super::crossing`] proves of a wall is asked of both.
//!
//! **Made again.** Cubics from section to section at the planes' heights. At an inner section the
//! wall leans as the mean of the steps on either side, each weighted by how far the wall moves on the
//! *other* side, so by the shorter move the more; an end's piece bends one way. The height then
//! rises all the way, and a level slice is one mix of whole sections. Across a section the wall is
//! smooth to the first derivative, not the second. Where the wall runs far sideways in a small gap
//! the derivative is taken longer, which rounds the rim. If that wall is seen wrong too it meets
//! the sections square to their planes, and if that one is, the loft is refused
//! ([`LoftRefusal::NoSoundWall`]) with what was seen of the last wall tried.
//!
//! **With held ends** ([`remade_held`]). A wall spaced by its curves with square or drafted ends is not
//! read here first: it is made again only where [`super::crossing`] or [`super::slab`] shows it to run through
//! itself or back through an end section, and then once, its ends as they are held. It is taken only where it is proved
//! to rise all the way ([`rises`]); that its contours are clear of themselves is read as above.
//!
//! **Paid.** Every loop of the reading and of the making again is paid from the caller's balance and
//! polls the stop, a unit for [`A_UNIT`] visits. A wall of more than [`MOST_POINTS`] is not read, which
//! is another answer than one read and found clear ([`Reading`]).

use core::iter;

use scx_brep::op::{LoftFault, Mm, Warning, WarningKind};
use scx_brep::{Entity, RegionId};
use scx_curve::{bounded_radius_tol, curve_radius_tol};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector};
use scx_nurbs_surface::skin::{Across, Skinned, skin_hermite};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::crossing::spend;
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::scale::{Scale, scale};
use super::slices::{apart, rises};

/// How finely a wall is read.
#[derive(Debug, Clone, Copy)]
struct Grid {
    /// Rows in each knot span across the sections.
    rows: usize,
    /// Columns inside each curved span along them, at least.
    between: usize,
}

/// The grids a wall is read on: the second confirms what the first shows. A contour is joined up
/// straight between two columns and two rows, so what only the coarser one shows is the grid's.
const GRIDS: [Grid; 2] = [
    Grid {
        rows: 24,
        between: 0,
    },
    Grid {
        rows: 96,
        between: 3,
    },
];
/// Columns along the sections, where their spans are fewer.
const COLUMNS: usize = 96;
/// How many heights contours are made at together, so that those of a tall stack are never all held.
const TOGETHER: usize = 64;
/// The most points a wall is read on. One of more is not looked at.
const MOST_POINTS: usize = 1 << 21;
/// What a contour must be wrong by to count, over its own size: more than sampling can invent.
const MARGIN: f64 = 1e-3;
/// What a wall must pass an end plane by to count, over the gap to the next plane.
const PAST: f64 = 1e-2;
/// What a fold must reach either side of an inner plane by to count, over the narrower gap beside
/// it: any such fold cuts the section itself, so only rounding is let off.
const FOLD: f64 = 1e-4;
/// The longest derivative at a section over that of a wall rising evenly: at 3 the height would
/// stand still between two such sections.
const MOST_ROUNDING: f64 = 2.4;
/// How many parts of each span across the sections a rim's radius is read at.
const RIM: usize = 64;
/// How often a stretch of two such parts is cut by a third to find its tightest place: to a
/// 16,000th of it.
const NARROWED: u32 = 24;
/// A step sideways that is only rounding, over the one on the section's other side.
const STILL: f64 = 1e-9;
/// How many places visited cost one unit: one is a few additions.
const A_UNIT: u64 = 64;
/// What a point and two derivatives of a curve count for, in visits.
pub(super) const A_DERIVATIVE: usize = 16;
/// What a control point of a skin counts for where one is made or its slices are told apart.
pub(super) const A_POINT: usize = 16;
/// How many units are paid at once, the stop polled with them.
const UNITS_AT_ONCE: u64 = 16;

/// The caller's balance and stop, for loops of many short steps.
pub(super) struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// Visits not paid yet.
    visits: u64,
}

impl<'a> Meter<'a> {
    pub(super) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        let visits = 0;
        Self {
            budget,
            stop,
            visits,
        }
    }

    /// Counts `n` visits about to be made.
    pub(super) fn step(&mut self, n: usize) -> Result<(), LoftError> {
        self.visits = self.visits.saturating_add(n as u64);
        if self.visits < A_UNIT * UNITS_AT_ONCE {
            return Ok(());
        }
        self.settle()
    }

    /// Pays for what is counted, a unit begun as a whole one.
    pub(super) fn settle(&mut self) -> Result<(), LoftError> {
        let units = self.visits.div_ceil(A_UNIT);
        self.visits = 0;
        spend(self.budget, self.stop, units)
    }
}

/// What the samples of a wall say against it, and where on it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Doubt {
    seen: LoftFault,
    place: Point3,
}

impl Doubt {
    /// The warning for the wall built all the same.
    pub(super) fn warning(&self) -> Warning {
        Warning {
            entity: Entity::Region(RegionId::OUTSIDE),
            kind: WarningKind::LoftWallMayCross {
                seen: self.seen,
                at: self.place.to_array().map(Mm::new),
            },
        }
    }
}

/// What reading a wall gave. No answer proves anything of it.
#[derive(Debug, Clone, Copy)]
pub(super) enum Reading {
    /// Read, and nothing seen wrong.
    Clear,
    /// Not read: too many points, or none to go by.
    Unread,
    /// Seen wrong on the coarser grid, and not read on the finer one.
    Unconfirmed(Doubt),
    /// Seen wrong on both.
    Wrong(Doubt),
}

/// What one grid shows.
enum Seen {
    Clear,
    Unread,
    Wrong(Doubt),
}

/// Three or more parallel planes in order.
#[derive(Debug, Clone, Copy)]
pub(super) struct Stack<'a> {
    /// A point of the first plane.
    pub(super) origin: Point3,
    /// The unit normal.
    pub(super) unit: Vec3,
    /// The last plane's height along `unit`, of either sign.
    pub(super) last: f64,
    /// Each plane's height over the last's, from 0 to 1.
    pub(super) heights: &'a [f64],
}

/// A point in the planes' own coordinates.
type Flat = [f64; 2];
/// The wall across its sections at one place along them: points and their heights over the last's.
type Column = Vec<(Flat, f64)>;
/// A polygon's side with its place, its reach along the longer way and across it.
type Placed = (usize, [f64; 2], [f64; 2], (Flat, Flat));
/// The contours at one height, in order across the sections, each with whether the wall rises
/// through it; `None` where some columns pass that height more often than others.
type Contours = Option<Vec<(Vec<Flat>, bool)>>;

/// Twice the signed area of the triangle `a`, `b`, `c`.
const fn turn(a: Flat, b: Flat, c: Flat) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// The sides of a closed polygon.
fn sides(polygon: &[Flat]) -> impl Iterator<Item = (Flat, Flat)> + Clone + '_ {
    let next = polygon.iter().copied().cycle().skip(1);
    polygon.iter().copied().zip(next)
}

/// Whether two segments go through each other.
fn cross((a, b): (Flat, Flat), (c, d): (Flat, Flat)) -> bool {
    turn(a, b, c) * turn(a, b, d) < 0.0 && turn(c, d, a) * turn(c, d, b) < 0.0
}

fn area(polygon: &[Flat]) -> f64 {
    let Some(&o) = polygon.first() else {
        return 0.0;
    };
    0.5 * sides(polygon).map(|(a, b)| turn(o, a, b)).sum::<f64>()
}

/// The width and height of a polygon's box.
fn extent(polygon: &[Flat]) -> Flat {
    Extent2d::hull(polygon.iter().map(|&p| Point2::from(p)))
        .map_or([f64::NEG_INFINITY; 2], |b| b.size().to_array())
}

/// The distance on a contour that counts: [`MARGIN`] of its box's diagonal.
fn least(polygon: &[Flat]) -> f64 {
    let [w, h] = extent(polygon);
    MARGIN * fmath::hypot(w, h)
}

/// Whether `p` is inside the polygon, and its distance from it.
fn place(polygon: &[Flat], p: Flat, meter: &mut Meter<'_>) -> Result<(bool, f64), LoftError> {
    let (mut inside, mut nearest) = (false, f64::INFINITY);
    for (a, b) in sides(polygon) {
        meter.step(1)?;
        if (a[1] > p[1]) != (b[1] > p[1]) && (turn(a, b, p) > 0.0) == (b[1] > a[1]) {
            inside = !inside;
        }
        let [q, a, b] = [p, a, b].map(Point2::from_array);
        nearest = nearest.min(scx_num::line::distance_to_segment_2d(q, a, b));
    }
    Ok((inside, nearest))
}

/// Whether the polygon turns one way, once round.
fn convex(polygon: &[Flat]) -> bool {
    let (mut left, mut right) = (false, false);
    for ((a, b), c) in sides(polygon).zip(polygon.iter().copied().cycle().skip(2)) {
        let t = turn(a, b, c);
        left |= t > 0.0;
        right |= t < 0.0;
    }
    let up = || sides(polygon).map(|(a, b)| b[1] > a[1]);
    let changes = up().zip(up().skip(1)).filter(|(p, q)| p != q).count();
    !(left && right) && changes <= 2
}

/// Where the polygon crosses itself with more than [`MARGIN`] of its box on either side of the
/// crossing.
// perf: sides are paired by their reach along the longer way only, so a comb's cost grows with the
// square of its teeth; every pair visited is paid.
fn crosses_itself(polygon: &[Flat], meter: &mut Meter<'_>) -> Result<Option<Flat>, LoftError> {
    // (three walks round it, and one more for the order)
    meter.step(4 * polygon.len())?;
    if convex(polygon) {
        return Ok(None);
    }
    let [w, h] = extent(polygon);
    let (small, whole) = (MARGIN * w * h, area(polygon));
    // Each side with its place, in order of where it starts along the longer way: only those that
    // start before one ends can cross it.
    let along = usize::from(w < h);
    let span = |(a, b): (Flat, Flat), k: usize| {
        let of = |p: Flat| p.get(k).copied().unwrap_or(0.0);
        [of(a).min(of(b)), of(a).max(of(b))]
    };
    let mut in_order: Vec<Placed> = sides(polygon)
        .enumerate()
        .map(|(i, s)| (i, span(s, along), span(s, 1 - along), s))
        .collect();
    in_order.sort_by(|p, q| p.1[0].total_cmp(&q.1[0]));
    let mut rest = in_order.iter();
    while let Some(&(i, reach, across, one)) = rest.next() {
        for &(j, _, other_across, other) in rest.clone().take_while(|o| o.1[0] <= reach[1]) {
            meter.step(1)?;
            let clear = other_across[0] > across[1] || other_across[1] < across[0];
            if clear || !cross(one, other) {
                continue;
            }
            let ((i, first), (j, (c, d))) = if i < j {
                ((i, one), (j, other))
            } else {
                ((j, other), (i, one))
            };
            let (p, q) = (turn(first.0, first.1, c), turn(first.0, first.1, d));
            let t = p / (p - q);
            let at = [c[0] + t * (d[0] - c[0]), c[1] + t * (d[1] - c[1])];
            meter.step(j - i)?;
            let mut lobe = vec![at];
            lobe.extend(polygon.iter().skip(i + 1).take(j - i));
            let lobe = area(&lobe);
            if lobe.abs() > small && (whole - lobe).abs() > small {
                return Ok(Some(at));
            }
        }
    }
    Ok(None)
}

/// Where two contours at one height run through each other by more than `least`: at a side of `a`
/// that goes through one of `b`.
fn run_through(
    a: &[Flat],
    b: &[Flat],
    least: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Flat>, LoftError> {
    let mut met = None;
    'sides: for s in sides(a) {
        for t in sides(b) {
            meter.step(1)?;
            if cross(s, t) {
                met = Some(s.0);
                break 'sides;
            }
        }
    }
    if met.is_none() {
        return Ok(None);
    }
    for (a, b) in [(a, b), (b, a)] {
        let (mut within, mut without) = (false, false);
        for &p in a {
            let (inside, far) = place(b, p, meter)?;
            if far > least {
                within |= inside;
                without |= !inside;
            }
        }
        if within && without {
            return Ok(met);
        }
    }
    Ok(None)
}

/// What shows that the contours at one height bound no solid, and where: one crosses itself or
/// another, or goes round the inside the wrong way. `outward` is the sign of a section's own area.
fn no_solid(
    contours: &[(Vec<Flat>, bool)],
    outward: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<(LoftFault, Flat)>, LoftError> {
    for (c, _) in contours {
        if let Some(at) = crosses_itself(c, meter)? {
            return Ok(Some((LoftFault::Crosses, at)));
        }
    }
    for (i, (a, _)) in contours.iter().enumerate() {
        for (b, _) in contours.iter().skip(i + 1) {
            meter.step(a.len() + b.len())?;
            let least = least(a).max(least(b));
            if let Some(at) = run_through(a, b, least, meter)? {
                return Ok(Some((LoftFault::Crosses, at)));
            }
        }
    }
    // The solid lies once inside what goes round it once, and nowhere else.
    let sense = |c: &[Flat], rises: bool| -> Option<i32> {
        let [w, h] = extent(c);
        let a = area(c) * outward;
        (a.abs() > MARGIN * w * h).then_some(if (a > 0.0) == rises { 1 } else { -1 })
    };
    'contours: for (i, (c, rises)) in contours.iter().enumerate() {
        meter.step(2 * c.len())?;
        let (Some(own), Some(&p)) = (sense(c, *rises), c.first()) else {
            continue;
        };
        let mut round = 0;
        for (j, (other, up)) in contours.iter().enumerate() {
            if i == j {
                continue;
            }
            meter.step(3 * other.len())?;
            let (inside, far) = place(other, p, meter)?;
            if far <= least(other) {
                continue 'contours;
            }
            if inside {
                let Some(s) = sense(other, *up) else {
                    continue 'contours;
                };
                round += s;
            }
        }
        if !(0..=1).contains(&round) || !(0..=1).contains(&(round + own)) {
            return Ok(Some((LoftFault::InsideOut, p)));
        }
    }
    Ok(None)
}

/// The distinct knots of `knots` with `between` more parameters in every span.
fn places(knots: &KnotVector, between: usize) -> Vec<f64> {
    let at: Vec<f64> = knots.breakpoints().map(|(u, _)| u).collect();
    let mut out: Vec<f64> = at.first().copied().into_iter().collect();
    for (a, b) in at.iter().zip(at.iter().skip(1)) {
        out.extend((1..=between).map(|i| a + (b - a) * i as f64 / (between + 1) as f64));
        out.push(*b);
    }
    out
}

/// The first control point that counts at each of `at` and the basis functions from it on.
fn bases(
    knots: &KnotVector,
    at: &[f64],
    meter: &mut Meter<'_>,
) -> Result<Vec<(usize, Vec<f64>)>, LoftError> {
    let last = at.len().saturating_sub(1);
    at.iter()
        .enumerate()
        .map(|(i, &u)| {
            meter.step(knots.degree() * knots.degree() + 1)?;
            let side = if i == last {
                Approach::Below
            } else {
                Approach::Above
            };
            let basis = knots
                .basis(u, side)
                .map_err(|_| LoftError::Defect(LoftDefect::Matching))?;
            Ok((basis.first(), basis.values().to_vec()))
        })
        .collect()
}

/// `points` from `first` on, mixed by `basis`.
fn mixed(points: &[[f64; 4]], (first, basis): &(usize, Vec<f64>)) -> [f64; 4] {
    let near = points.get(*first..).unwrap_or_default();
    near.iter().zip(basis).fold([0.0; 4], |mut sum, (p, b)| {
        for (s, x) in sum.iter_mut().zip(p) {
            *s += x * b;
        }
        sum
    })
}

/// The two ways along the planes that [`Flat`] is read by.
fn ways(stack: &Stack<'_>) -> Option<[Vec3; 2]> {
    let axis = if stack.unit.x.abs() < 0.6 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x: Vec3 = (axis - stack.unit * stack.unit.dot(axis))
        .normalized()?
        .into();
    Some([x, stack.unit.cross(x)])
}

/// The wall read on `grid`, column by column.
/// Every span along the sections has a column at both ends: a contour without one of a section's
/// corners can cross itself where the wall does not. `None` where that takes more than
/// [`MOST_POINTS`].
fn columns_of(
    skin: &NurbsSurface<3>,
    stack: &Stack<'_>,
    [x, y]: [Vec3; 2],
    grid: Grid,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<Column>>, LoftError> {
    let (along, across) = (
        skin.knot_vector(ParamAxis::U),
        skin.knot_vector(ParamAxis::V),
    );
    let rows_at = places(across, grid.rows.saturating_sub(1));
    let spans = places(along, 0).len().saturating_sub(1).max(1);
    // (straight between two of them where the sections are polygons)
    let between = if skin.degree(ParamAxis::U) == 1 {
        0
    } else {
        (COLUMNS / spans).saturating_sub(1).min(7).max(grid.between)
    };
    let count = spans.saturating_mul(between.saturating_add(1));
    if count.saturating_mul(rows_at.len()) > MOST_POINTS {
        return Ok(None);
    }
    let mut round = bases(along, &places(along, between), meter)?;
    // (the wall is closed: its last column is its first)
    round.pop();

    let net = skin.weighted_points().unwrap_or_else(|| skin.points());
    let lines: Vec<Vec<[f64; 4]>> = net
        .rows()
        .enumerate()
        .map(|(i, line)| {
            let weights = skin.weights().and_then(|w| w.rows().nth(i));
            let weight = |j: usize| weights.and_then(|w| w.get(j)).copied().unwrap_or(1.0);
            let of = |(j, &[x, y, z]): (usize, &[f64; 3])| [x, y, z, weight(j)];
            meter.step(line.len())?;
            Ok(line.iter().enumerate().map(of).collect())
        })
        .collect::<Result<_, LoftError>>()?;
    let mut columns: Vec<Column> = vec![Vec::with_capacity(rows_at.len()); round.len()];
    for basis in bases(across, &rows_at, meter)? {
        let mut row: Vec<[f64; 4]> = Vec::with_capacity(lines.len());
        for line in &lines {
            meter.step(basis.1.len())?;
            row.push(mixed(line, &basis));
        }
        for (column, basis) in columns.iter_mut().zip(&round) {
            meter.step(basis.1.len())?;
            let [px, py, pz, w] = mixed(&row, basis);
            let d = Point3::new(px / w, py / w, pz / w) - stack.origin;
            column.push(([x.dot(d), y.dot(d)], stack.unit.dot(d) / stack.last));
        }
    }
    Ok(Some(columns))
}

/// The middle, and its height, of the row at which the wall has shrunk to a point and opened on the
/// far side of it: its points lie opposite those of the row before, each about its own middle.
fn pinched(columns: &[Column], meter: &mut Meter<'_>) -> Result<Option<(Flat, f64)>, LoftError> {
    let rows = columns.first().map_or(0, Vec::len);
    let mut centred = |i: usize| -> Result<(Flat, Vec<Flat>), LoftError> {
        meter.step(3 * columns.len())?;
        let row = || columns.iter().filter_map(|c| c.get(i)).map(|p| p.0);
        let n = row().count() as f64;
        let [x, y] = row().fold([0.0, 0.0], |s, p| [s[0] + p[0], s[1] + p[1]]);
        let middle = [x / n, y / n];
        let off = row().map(|p| [p[0] - x / n, p[1] - y / n]).collect();
        Ok((middle, off))
    };
    let mut before = centred(0)?.1;
    for i in 1..rows {
        let (middle, row) = centred(i)?;
        let both = row.iter().zip(&before);
        let along: f64 = both.map(|(p, q)| p[0] * q[0] + p[1] * q[1]).sum();
        if along < 0.0 {
            let height = columns.first().and_then(|c| c.get(i)).map(|p| p.1);
            return Ok(height.map(|h| (middle, h)));
        }
        before = row;
    }
    Ok(None)
}

/// The wall's contours at each of `heights`.
fn contours_at(
    columns: &[Column],
    heights: &[f64],
    meter: &mut Meter<'_>,
) -> Result<Vec<Contours>, LoftError> {
    let mut found: Vec<Contours> = vec![Some(Vec::new()); heights.len()];
    // The heights in order, each with its place in `heights`.
    let mut order: Vec<(f64, usize)> = heights.iter().copied().zip(0..).collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0));
    for (i, column) in columns.iter().enumerate() {
        let mut counts = vec![0_usize; heights.len()];
        for (&(p, a), &(q, b)) in column.iter().zip(column.iter().skip(1)) {
            meter.step(1)?;
            // (from the lower end, not itself crossed, to the upper, crossed)
            let first = order.partition_point(|(h, _)| *h < a.min(b));
            let passed = order.iter().skip(first);
            for &(height, at) in passed.take_while(|(h, _)| *h < a.max(b)) {
                meter.step(1)?;
                let (Some(slot), Some(count)) = (found.get_mut(at), counts.get_mut(at)) else {
                    continue;
                };
                let t = (height - a) / (b - a);
                let point = [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])];
                if let Some(contours) = slot {
                    if i == 0 {
                        contours.push((vec![point], b > a));
                    } else if let Some((contour, _)) = contours.get_mut(*count) {
                        contour.push(point);
                    } else {
                        *slot = None;
                    }
                }
                *count += 1;
            }
        }
        for (slot, count) in found.iter_mut().zip(counts) {
            if slot.as_ref().is_some_and(|c| c.len() != count) {
                *slot = None;
            }
        }
    }
    Ok(found)
}

/// Whether the closed wall `skin` through the sections of `stack` is seen to be no wall of a solid
/// through them ([module](self)).
fn read(
    skin: &NurbsSurface<3>,
    stack: &Stack<'_>,
    meter: &mut Meter<'_>,
) -> Result<Reading, LoftError> {
    let [coarse, fine] = GRIDS;
    let doubt = match seen_on(skin, stack, coarse, meter)? {
        Seen::Clear => return Ok(Reading::Clear),
        Seen::Unread => return Ok(Reading::Unread),
        Seen::Wrong(doubt) => doubt,
    };
    Ok(match seen_on(skin, stack, fine, meter)? {
        Seen::Clear => Reading::Clear,
        Seen::Unread => Reading::Unconfirmed(doubt),
        Seen::Wrong(doubt) => Reading::Wrong(doubt),
    })
}

/// [`read`] on one grid.
fn seen_on(
    skin: &NurbsSurface<3>,
    stack: &Stack<'_>,
    grid: Grid,
    meter: &mut Meter<'_>,
) -> Result<Seen, LoftError> {
    let lost = || LoftError::Defect(LoftDefect::Matching);
    let ways = ways(stack).ok_or_else(lost)?;
    let wrong = |seen: LoftFault, [x, y]: Flat, height: f64| {
        let [along, aside] = ways;
        let place = stack.origin + along * x + aside * y + stack.unit * (height * stack.last);
        Ok(Seen::Wrong(Doubt { seen, place }))
    };
    let Some(columns) = columns_of(skin, stack, ways, grid, meter)? else {
        return Ok(Seen::Unread);
    };
    let Some(line) = columns.first().filter(|_| columns.len() >= 3) else {
        return Ok(Seen::Unread);
    };
    for column in &columns {
        meter.step(column.len())?;
        if !column.iter().all(|(_, h)| h.is_finite()) {
            return Ok(Seen::Unread);
        }
    }
    if let Some((middle, height)) = pinched(&columns, meter)? {
        return wrong(LoftFault::ThroughPoint, middle, height);
    }
    let pairs = stack.heights.iter().zip(stack.heights.iter().skip(1));
    let gaps: Vec<f64> = pairs.map(|(a, b)| b - a).collect();
    let (Some(first), Some(last)) = (gaps.first(), gaps.last()) else {
        return Ok(Seen::Unread);
    };
    let (low, high) = (-PAST * first, 1.0 + PAST * last);
    for column in &columns {
        meter.step(column.len())?;
        if let Some(&(p, h)) = column.iter().find(|(_, h)| *h < low || *h > high) {
            return wrong(LoftFault::PastEnd, p, h);
        }
    }
    // Just under and just over each inner section.
    let beside = gaps.iter().zip(gaps.iter().skip(1));
    let about: Vec<f64> = beside
        .zip(stack.heights.iter().skip(1))
        .flat_map(|((below, above), at)| {
            let margin = FOLD * below.min(*above);
            [at - margin, at + margin]
        })
        .collect();
    for some in about.chunks(TOGETHER) {
        let found = contours_at(&columns, some, meter)?;
        for (pair, heights) in found.chunks(2).zip(some.chunks(2)) {
            let ([Some(under), Some(over)], [height, _]) = (pair, heights) else {
                continue;
            };
            // (its second passage is on the way back)
            if let (Some((back, _)), true) = (under.get(1), over.len() > 1)
                && let Some(&p) = back.first()
            {
                return wrong(LoftFault::RunsBack, p, *height);
            }
        }
    }
    let end = |i: usize| -> f64 {
        let row: Vec<Flat> = columns
            .iter()
            .filter_map(|c| c.get(i))
            .map(|p| p.0)
            .collect();
        area(&row)
    };
    meter.step(4 * columns.len())?;
    let ends = [end(0), end(line.len().saturating_sub(1))];
    let outward = ends[0].signum();
    if ends.iter().any(|a| a * outward <= 0.0) {
        return Ok(Seen::Unread);
    }
    let middles: Vec<f64> = line
        .iter()
        .zip(line.iter().skip(1))
        .map(|(a, b)| f64::midpoint(a.1, b.1))
        .collect();
    for some in middles.chunks(TOGETHER) {
        for (contours, &height) in contours_at(&columns, some, meter)?.iter().zip(some) {
            let Some(contours) = contours else {
                continue;
            };
            if let Some((seen, at)) = no_solid(contours, outward, meter)? {
                return wrong(seen, at, height);
            }
        }
    }
    Ok(Seen::Clear)
}

/// A control point's move, or derivative, across the sections and its weight's.
type Step = (Vec3, f64);

/// How far a whole section moves within its plane: its farthest control point.
fn sideways(unit: Vec3, steps: &[Step]) -> f64 {
    let of = |(d, _): &Step| (*d - unit * unit.dot(*d)).length();
    steps.iter().map(of).fold(0.0, f64::max)
}

/// The harmonic mean of two steps of one sign, 0 where they differ in sign.
fn eased(a: f64, b: f64) -> f64 {
    if a * b > 0.0 {
        2.0 * a * b / (a + b)
    } else {
        0.0
    }
}

/// What an end of a wall is held to: its control points' derivatives across the sections, over the
/// stack's heights. `None` for a free end.
pub(super) type HeldEnd = Option<Vec<Vec3>>;

/// The wall through `wires` made of cubics at the heights of `stack` ([module](self)), its lean at
/// the sections scaled by `ease`: 1, or 0 for one square to every section's plane. An end `held`
/// leaves as it is held, whatever `ease`.
fn cubics(
    wires: &CompatibleCurves<3>,
    stack: &Stack<'_>,
    ease: f64,
    held: &[HeldEnd; 2],
) -> Result<Skinned<3>, LoftError> {
    let width = wires.knot_vector().point_count().max(1);
    let points: Vec<Point3> = wires
        .points()
        .iter()
        .copied()
        .map(Point3::from_array)
        .collect();
    let weights: Vec<f64> = match wires.weights() {
        Some(w) => w.to_vec(),
        None => vec![1.0; points.len()],
    };
    let rows: Vec<Vec<(Point3, f64)>> = points
        .chunks(width)
        .zip(weights.chunks(width))
        .map(|(p, w)| p.iter().copied().zip(w.iter().copied()).collect())
        .collect();
    let gaps = || stack.heights.iter().zip(stack.heights.iter().skip(1));
    // The steps between sections over their gaps.
    let steps: Vec<Vec<Step>> = rows
        .iter()
        .zip(rows.iter().skip(1))
        .zip(gaps())
        .map(|((a, b), (from, to))| {
            let gap = to - from;
            let step = |(&(p, v), &(q, w)): (&(Point3, f64), &(Point3, f64))| {
                ((q - p) * (1.0 / gap), (w - v) / gap)
            };
            a.iter().zip(b).map(step).collect()
        })
        .collect();
    let moves: Vec<f64> = steps.iter().map(|s| sideways(stack.unit, s)).collect();
    // The lean at each inner section.
    let inner: Vec<Vec<Step>> = steps
        .iter()
        .zip(steps.iter().skip(1))
        .zip(moves.iter().zip(moves.iter().skip(1)))
        .map(|((before, after), (g, h))| {
            let share = if g + h > 0.0 { h / (g + h) } else { 0.5 };
            let mean =
                |(&(d, v), &(e, w)): (&Step, &Step)| (d * share + e * (1.0 - share), eased(v, w));
            before.iter().zip(after).map(mean).collect()
        })
        .collect();
    let up = stack.unit * stack.last;
    let leaning = |slope: &[Step], by: f64| -> Vec<Step> {
        let of = |&(d, v): &Step| ((up + (d - up) * ease) * by, v);
        slope.iter().map(of).collect()
    };
    // An end's piece bends one way, from the inner section's lean on.
    let end = |step: Option<&Vec<Step>>, next: Option<&Vec<Step>>| -> Vec<Step> {
        let step = step.map_or(&[][..], Vec::as_slice);
        let next = next.map_or(step, Vec::as_slice);
        let of = |(&(d, v), &(e, w)): (&Step, &Step)| (d * 1.5 - e * 0.5, v * 1.5 - w * 0.5);
        step.iter().zip(next).map(of).collect()
    };
    // Where the wall runs far sideways in a small gap and turns back at the section, it turns on a
    // radius of the derivative squared over that run: a longer one rounds the rim. Up to 3 times
    // a step's own, a cubic between two values stays between them.
    let longer = |slope: &[Step], (g, h): (f64, f64)| {
        let steep = (g.max(h) / stack.last.abs()).sqrt();
        // Two alike sections stand still but for rounding, which is no lean.
        let still = g.min(h) <= STILL * g.max(h);
        let lean = ease * sideways(stack.unit, slope) / g.min(h);
        let most = if lean > 0.0 && !still {
            3.0 / lean
        } else {
            3.0
        };
        steep.min(most).clamp(1.0, MOST_ROUNDING)
    };
    let beside = moves.iter().copied().zip(moves.iter().copied().skip(1));
    let [first, last] = held;
    // (the weights stand still at a held end: where they change, each at its own rate, the wall leaves
    // along its plane too)
    let at_end = |held: &HeldEnd, free: Vec<Step>| match held {
        Some(d) => d.iter().map(|&d| (d, 0.0)).collect(),
        None => leaning(&free, 1.0),
    };
    let slopes = iter::once(at_end(first, end(steps.first(), inner.first())))
        .chain(
            inner
                .iter()
                .zip(beside)
                .map(|(s, m)| leaning(s, longer(s, m))),
        )
        .chain(iter::once(at_end(last, end(steps.last(), inner.last()))));
    let across: Vec<[Across<3>; 2]> = rows
        .iter()
        .zip(slopes)
        .map(|(row, slope)| {
            // (w p)' = w' p + w p'
            let weighted = |(&(p, w), &(d, v)): (&(Point3, f64), &Step)| {
                ((p - Point3::ORIGIN) * v + d * w).to_array()
            };
            let points = row.iter().zip(&slope).map(weighted).collect();
            let weights = wires
                .weights()
                .map(|_| slope.iter().map(|(_, v)| *v).collect());
            let one: Across<3> = (points, weights);
            [one.clone(), one]
        })
        .collect();
    Ok(skin_hermite(wires, stack.heights, &across)?)
}

/// What is seen ([module](self)) of `skin`, a closed wall on the planes of `stack` with its sections
/// at `stations`. [`Reading::Clear`] also where it is proved to go through a point only as often as
/// its sections ask, which is built as lobes.
// perf: every free loft through three sections or more is read on the coarse grid, some thousands
// of points; the finer grid only where that shows it wrong. solidcore does the same.
pub(super) fn fault(
    skin: &NurbsSurface<3>,
    stations: &[f64],
    stack: &Stack<'_>,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Reading, LoftError> {
    let reading = read(skin, stack, meter)?;
    if let Reading::Wrong(_) | Reading::Unconfirmed(_) = reading {
        meter.step(skin.points().points().len())?;
        let asked = scale(skin, stations, [false; 2], zone);
        if matches!(asked, Some(Scale::Points { .. })) {
            return Ok(Reading::Clear);
        }
    }
    meter.settle()?;
    Ok(reading)
}

/// Where the wall turns at a section on a radius the check of a body refuses an edge for
/// ([`bounded_radius_tol`]), read where the walls' edges run: a wide section a hair from its
/// neighbour.
// perf: only of a wall made again.
fn sharp(skin: &NurbsSurface<3>, meter: &mut Meter<'_>) -> Result<Option<Point3>, LoftError> {
    let lost = |_| LoftError::Defect(LoftDefect::Matching);
    let rows = places(skin.knot_vector(ParamAxis::V), RIM - 1);
    meter.step(rows.len())?;
    for u in places(skin.knot_vector(ParamAxis::U), 0) {
        meter.step(skin.points().points().len())?;
        let edge = skin
            .iso(ParamAxis::U, u)
            .map_err(|_| LoftError::Defect(LoftDefect::Matching))?;
        let size = Extent3d::hull(edge.points().iter().copied().map(Point3::from_array))
            .map_or(0.0, |b| b.size().length());
        let tight = bounded_radius_tol(size, edge.domain().length());
        // Either side of every place: the second derivative jumps at a section.
        let after = rows.iter().rev().skip(1).map(|&v| (v, Approach::Above));
        let before = rows.iter().skip(1).map(|&v| (v, Approach::Below));
        for (v, side) in after.chain(before) {
            meter.step(A_DERIVATIVE)?;
            let [at, d1, d2] = edge.derivs::<3>(v, side).map_err(lost)?;
            let (d1, d2) = (Vec3::from_array(d1), Vec3::from_array(d2));
            let speed = d1.length();
            if speed * speed * speed < tight * d1.cross(d2).length() {
                return Ok(Some(Point3::from_array(at)));
            }
        }
    }
    Ok(None)
}

/// Where an edge of the wall `skin`, one at each of `us`, turns on a radius the check refuses it for, as
/// [`sharp`] but between the places read too: where a place turns tighter than the one on either side,
/// the tightest between those two is looked for. The parameter across the sections, and the point.
///
/// What is found is so; that nothing is found is no proof.
// perf: two derivatives of each edge at 64 places a span, and at some 50 for each place tighter than
// its neighbours; only of a wall with conditioned ends spaced by its curves.
pub(super) fn tight(
    skin: &NurbsSurface<3>,
    us: &[f64],
    meter: &mut Meter<'_>,
) -> Result<Option<(f64, Point3)>, LoftError> {
    let lost = || LoftError::Defect(LoftDefect::Matching);
    let knots = skin.knot_vector(ParamAxis::V);
    meter.step(knots.knots().len() * RIM)?;
    let rows = places(knots, RIM - 1);
    for &u in us {
        meter.step(skin.points().points().len())?;
        let edge = skin.iso(ParamAxis::U, u).map_err(|_| lost())?;
        let least = curve_radius_tol(&edge);
        let radius = |v: f64, side: Approach, meter: &mut Meter<'_>| -> Result<f64, LoftError> {
            meter.step(A_DERIVATIVE)?;
            let [_, d1, d2] = edge.derivs::<3>(v, side).map_err(|_| lost())?;
            let (d1, d2) = (Vec3::from_array(d1), Vec3::from_array(d2));
            let (speed, turn) = (d1.length(), d1.cross(d2).length());
            // (straight, or standing still: another test of the check's)
            Ok(if turn == 0.0 {
                f64::INFINITY
            } else {
                speed * speed * speed / turn
            })
        };
        let found = |v: f64| {
            let at = edge.point(v, Approach::Above).map_err(|_| lost())?;
            Ok(Some((v, Point3::from_array(at))))
        };
        // Span by span, as the second derivative jumps at a knot.
        for span in rows.windows(RIM + 1).step_by(RIM) {
            let mut read = Vec::with_capacity(span.len());
            for (i, &v) in span.iter().enumerate() {
                let side = if i == RIM {
                    Approach::Below
                } else {
                    Approach::Above
                };
                let r = radius(v, side, meter)?;
                if r < least {
                    return found(v);
                }
                read.push((v, r));
            }
            for (i, &(v, r)) in read.iter().enumerate() {
                let before = i.checked_sub(1).and_then(|i| read.get(i));
                let after = read.get(i + 1);
                if [before, after].into_iter().flatten().any(|n| n.1 < r) {
                    continue;
                }
                let [mut lo, mut hi] = [before, after].map(|n| n.map_or(v, |n| n.0));
                for _ in 0..NARROWED {
                    let third = (hi - lo) / 3.0;
                    let [p, q] = [lo + third, hi - third];
                    let [at_p, at_q] = [
                        radius(p, Approach::Above, meter)?,
                        radius(q, Approach::Above, meter)?,
                    ];
                    if at_p.min(at_q) < least {
                        return found(if at_p < at_q { p } else { q });
                    }
                    if at_p < at_q {
                        hi = q;
                    } else {
                        lo = p;
                    }
                }
            }
        }
    }
    Ok(None)
}

/// The skin to take in place of `skin`, a wall through `wires` on the planes of `stack` seen wrong as
/// `doubt` says ([`fault`]), and what it owes. `None` where one that might do was not read: nothing
/// is known to be better.
///
/// # Errors
///
/// [`LoftRefusal::NoSoundWall`] where every other wall is seen wrong too, or turns too sharply
/// ([`sharp`]), with what was seen of the last one; [`LoftError::Exhausted`] and
/// [`LoftError::Stopped`] by `meter`.
pub(super) fn remade(
    wires: &CompatibleCurves<3>,
    doubt: Doubt,
    stack: &Stack<'_>,
    meter: &mut Meter<'_>,
) -> Result<Option<(Skinned<3>, Option<Owed>)>, LoftError> {
    let (mut last, mut unread) = (doubt, false);
    for ease in [1.0, 0.0] {
        meter.step(A_POINT * wires.points().len())?;
        // One that cannot be made, its weights running out between two sections, is no wall either.
        let Ok(again) = cubics(wires, stack, ease, &[None, None]) else {
            continue;
        };
        match read(&again.surface, stack, meter)? {
            Reading::Wrong(doubt) | Reading::Unconfirmed(doubt) => last = doubt,
            Reading::Unread => unread = true,
            Reading::Clear => {
                if let Some(place) = sharp(&again.surface, meter)? {
                    let seen = LoftFault::TooSharp;
                    last = Doubt { seen, place };
                    continue;
                }
                meter.step(A_POINT * again.surface.points().points().len())?;
                meter.settle()?;
                let owed = (!apart(&again.surface, stack.unit * stack.last.signum()))
                    .then_some(Owed::HeightSlices);
                return Ok(Some((again, owed)));
            }
        }
    }
    meter.settle()?;
    if unread {
        return Ok(None);
    }
    let Doubt { seen, place } = last;
    Err(LoftError::Refused(LoftRefusal::NoSoundWall { place, seen }))
}

/// [`remade`]'s first wall for ends `held`, and what it owes. `None` where it cannot be made, is not
/// proved to rise from the first section to the last ([`rises`]), is seen wrong too or was not read: a held
/// end that goes farther than some three times the gap beside it runs past the next section and back,
/// and no free end does.
///
/// # Errors
///
/// [`LoftError::Exhausted`] and [`LoftError::Stopped`] by `meter`.
pub(super) fn remade_held(
    wires: &CompatibleCurves<3>,
    stack: &Stack<'_>,
    held: &[HeldEnd; 2],
    meter: &mut Meter<'_>,
) -> Result<Option<(Skinned<3>, Option<Owed>)>, LoftError> {
    meter.step(A_POINT * wires.points().len())?;
    let Ok(made) = cubics(wires, stack, 1.0, held) else {
        return Ok(None);
    };
    let up = stack.unit * stack.last.signum();
    if !rises(&made.surface, up, meter)?
        || !matches!(read(&made.surface, stack, meter)?, Reading::Clear)
    {
        meter.settle()?;
        return Ok(None);
    }
    meter.step(A_POINT * made.surface.points().points().len())?;
    meter.settle()?;
    let level = apart(&made.surface, up);
    Ok(Some((made, (!level).then_some(Owed::HeightSlices))))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use core::f64::consts::TAU;

    use scx_nurbs_surface::Net;

    use super::*;

    const STACK: Stack<'_> = Stack {
        origin: Point3::ORIGIN,
        unit: Vec3::Z,
        last: 10.0,
        heights: &[0.0, 0.5, 1.0],
    };

    /// A flat-sided tube of `sides` sides, 10 about the z axis at each of `rows`' heights, straight
    /// between them.
    fn tube(sides: usize, rows: &[f64]) -> NurbsSurface<3> {
        let knots = |n: usize| {
            let inner = (0..n).map(|i| i as f64);
            let all = iter::once(0.0)
                .chain(inner)
                .chain(iter::once((n - 1) as f64));
            KnotVector::new(1, all.collect()).unwrap()
        };
        let mut points = Vec::new();
        for i in 0..=sides {
            let (y, x) = fmath::sin_cos(TAU * (i % sides) as f64 / sides as f64);
            points.extend(rows.iter().map(|&z| [10.0 * x, 10.0 * y, z]));
        }
        let net = Net::new(sides + 1, rows.len(), points).unwrap();
        NurbsSurface::new(knots(sides + 1), knots(rows.len()), net, None).unwrap()
    }

    fn reading(sides: usize, rows: &[f64]) -> Reading {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        read(
            &tube(sides, rows),
            &STACK,
            &mut Meter::new(&mut budget, &stop),
        )
        .unwrap()
    }

    /// Up through the middle plane to 6, back to 4 and up to 10. A wall not read on the finer grid is
    /// another answer than one it clears, and one not read at all than one with nothing wrong.
    #[test]
    fn a_wall_not_read_is_told_from_one_read() {
        let (back, up) = ([0.0, 6.0, 4.0, 10.0], [0.0, 4.0, 6.0, 10.0]);
        let Reading::Wrong(Doubt { seen, place }) = reading(40, &back) else {
            panic!("not seen");
        };
        assert_eq!(seen, LoftFault::RunsBack);
        // On the first column, just under the middle plane.
        assert!(
            place.distance(Point3::new(10.0, 0.0, 5.0)) < 1e-2,
            "{place:?}"
        );
        assert!(matches!(reading(40, &up), Reading::Clear));
        // 73 rows of 8,000 are few enough, 289 are not; 73 of 30,000 are not either.
        assert!(matches!(reading(8000, &back), Reading::Unconfirmed(_)));
        assert!(matches!(reading(30_000, &back), Reading::Unread));
    }

    /// Teeth from x = 1 to 10, one above the other on a back along y: no side crosses another, and
    /// each is compared with all those beside it.
    fn comb(teeth: usize) -> Vec<Flat> {
        let pitch = 1.0 / teeth as f64;
        let mut out = vec![[0.0, 1.0], [0.0, 0.0]];
        for i in 0..teeth {
            let (y, top) = (i as f64 * pitch, (i as f64 + 0.5) * pitch);
            out.extend([[1.0, y], [10.0, y], [10.0, top], [1.0, top]]);
        }
        out
    }

    #[test]
    fn the_walk_of_a_comb_is_paid_for_and_ends_with_the_grant_or_the_stop() {
        let walk = |comb: &[Flat], limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let mut meter = Meter::new(&mut budget, stop);
            let got = crosses_itself(comb, &mut meter);
            let got = got.and_then(|at| meter.settle().map(|()| at));
            (got, budget.used())
        };
        let clear = Stop::new();
        let (got, some) = walk(&comb(128), u64::MAX, &clear);
        assert!(matches!(got, Ok(None)), "{got:?}");
        let (got, more) = walk(&comb(256), u64::MAX, &clear);
        assert!(matches!(got, Ok(None)), "{got:?}");
        // Twice the teeth are four times the pairs.
        assert!(more > 3 * some, "{some} {more}");
        let (short, spent) = walk(&comb(256), more / 2, &clear);
        assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
        // No more than one block past what was granted.
        assert!(spent <= more / 2 + UNITS_AT_ONCE + 64, "{spent} {more}");
        let set = Stop::new();
        set.set();
        let (stopped, spent) = walk(&comb(256), u64::MAX, &set);
        assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
        assert_eq!(spent, 0);
    }

    /// Out of a hole's grant is out of budget, never an answer about the wall.
    #[test]
    fn a_wall_is_read_and_made_again_within_the_grant() {
        let ring = |r: f64, z: f64| {
            let p = [
                [r, 0.0, z],
                [0.0, r, z],
                [-r, 0.0, z],
                [0.0, -r, z],
                [r, 0.0, z],
            ];
            p.to_vec()
        };
        // Through its own axis and back at the heights 0, 2 and 40.
        let points = [ring(20.0, 0.0), ring(4.0, 2.0), ring(18.0, 40.0)].concat();
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let wires = CompatibleCurves::new(knots, 3, points, None).unwrap();
        let stack = Stack {
            last: 40.0,
            heights: &[0.0, 0.05, 1.0],
            ..STACK
        };
        let doubt = Doubt {
            seen: LoftFault::ThroughPoint,
            place: Point3::ORIGIN,
        };
        let again = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = remade(&wires, doubt, &stack, &mut Meter::new(&mut budget, stop));
            (got, budget.used())
        };
        let clear = Stop::new();
        let (got, whole) = again(u64::MAX, &clear);
        assert!(matches!(got, Ok(Some(_))), "{got:?}");
        assert!(matches!(again(whole, &clear).0, Ok(Some(_))));
        for limit in 0..whole {
            let (short, _) = again(limit, &clear);
            assert!(matches!(short, Err(LoftError::Exhausted(_))), "{limit}");
        }
        let set = Stop::new();
        set.set();
        assert!(matches!(
            again(u64::MAX, &set).0,
            Err(LoftError::Stopped(_))
        ));
    }
}
