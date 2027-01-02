// Written for solidcorex. Apache-2.0.
//! The dome over a planar loop: one smooth height field that is zero along the loop, keeps the
//! loop's plane there to a chosen order, and rises to one height inside. Port of the pin's
//! `solidcore-nurbs::loop_dome` (solidcore #37444), the crown of a one-face sheet
//! (`crown_loop_sheet`).
//!
//! The shape is the loop's own, not the grid's: `h = H (phi / max phi)^(k + 1)`, where `phi`
//! solves `lap phi = -1` inside the loop and is zero on it, and `k` is the order of contact with
//! the plane. `phi` is positive inside and leaves the loop at a finite slope, so `h` has the
//! contact asked for and no waves of its own. Over a circle of radius `R`,
//! `phi = (R^2 - r^2) / 4`, and the dome is the surface of revolution `H (1 - r^2 / R^2)^(k + 1)`,
//! a polynomial the spline holds exactly.
//!
//! A corner of the loop that opens past 180 degrees inside, to an angle `w`, needs a higher power.
//! There `phi` leaves the corner only as `r^(pi / w)`, so `phi^(k + 1)` bends without bound beside
//! it, and a spline held to that ripples. A surface whose derivatives up to order `k + 1` are
//! continuous, and which touches the plane to order `k` along two lines that cross, has all of
//! them zero at the crossing, so it leaves it as `r^(k + 2)` at least. The power that does is
//! `(k + 2) w / pi`, and the next whole number is taken ([`corner_power`]).
//!
//! Beside such a corner `phi` has no square-integrable second derivatives, so the least squares
//! below don't come to the solution itself, as they do over other loops: the dome is smooth and
//! keeps its loop, but it is fuller than `phi`'s power (over an L of two arms 20 wide and 40 long
//! its mean height is 1.43 times that), and how much depends on the grid, so on the crown and on
//! how the box lies. The pin's dome is the same.
//!
//! Both steps are linear least squares on one biquintic B-spline grid over the loop's box: first
//! `phi` (its Poisson residual at points inside the loop, its value along it), then `h` (the
//! power of `phi` inside, zero derivatives up to order `k` along the loop). Where the loop leaves
//! a control point without data, a small penalty on the jumps of the fifth derivative across the
//! knots continues the neighbouring polynomial (Eilers and Marx, *Flexible smoothing with
//! B-splines and penalties*, 1996); it is zero for every biquintic polynomial. In the box's
//! corners past the loop, which the trimmed face has none of but an offset of the whole surface
//! reads, `phi` is asked, lightly, to bend little, and the dome to lie flat on the plane too.
//!
//! **Sampled** (`Owed::MatchedFill`): the closeness to the loop and to `phi`'s power is read at
//! points, twice as dense along the loop as those fitted. The caller proves the edges' gaps.

use core::f64::consts::PI;
use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::ordered_solve::Band;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::matched::{LoopFrame, MAX_LOOP_POINTS, check_projectable, sided_frame};
use super::{PatchError, PatchRefusal, PatchUnsupported, defect};

/// The highest order of contact with the loop's plane a dome is made for.
pub const MAX_CONTACT: usize = 3;

const DEGREE: usize = 5;
/// Basis functions alive in one cell, each way.
const ALIVE: usize = DEGREE + 1;
/// Rows of a basis table: the value and the derivatives up to the degree.
const ROWS: usize = DEGREE + 1;
/// Points inside the loop taken per cell, each way.
const PER_CELL: usize = 4;
/// Loop points per side the frame and the loop's size are read from.
const FRAME_POINTS: usize = 32;

/// A grid to try.
#[derive(Clone, Copy)]
struct Level {
    /// Spans across the box's shorter side.
    spans: usize,
    /// The weight that holds the dome to the loop's plane along the loop.
    hold: f64,
    /// The weight of the second derivatives past the loop, in cells, against the height inside.
    bend: f64,
    /// The power of `phi` where it isn't the contact's own, for a loop with an inward corner.
    power: Option<usize>,
}

impl Level {
    const fn new(spans: usize, hold: f64) -> Self {
        Self {
            spans,
            hold,
            bend: 1e-3,
            power: None,
        }
    }

    /// The level asking less past the loop, so closer to what is asked on it and inside.
    const fn lighter(self) -> Self {
        Self { bend: 1e-4, ..self }
    }

    /// Its work, in units of the budget: 1 up to 48 spans, past that in step with the solution of
    /// its equations, which grows as the fourth power of the spans.
    const fn work(self) -> u64 {
        let spans = self.spans as u64;
        let (whole, unit) = (spans * spans * spans * spans, 48 * 48 * 48 * 48);
        whole.div_ceil(unit)
    }
}

/// The grids tried, coarse to fine; the last gives up some closeness to `phi`'s power inside for
/// a loop held ten times closer. Beside an inward corner that shows, as ripples all over the dome,
/// so a loop with one takes [`CORNER_SPANS`] instead.
const LEVELS: [Level; 5] = [
    Level::new(8, 1e3),
    Level::new(16, 1e3),
    Level::new(32, 1e3),
    Level::new(48, 1e3),
    Level::new(48, 1e5),
];
/// [`Level::lighter`] is tried too where one of the finest grids does not keep the loop, or misses
/// [`CLOSE`] by no more than this many times.
const NEARLY: f64 = 3.0;
/// The spans of the grids tried with the power an inward corner needs. The last takes most of the
/// work, and is for a loop the others leave without a dome.
const CORNER_SPANS: [usize; 4] = [48, 64, 96, MAX_SPANS];
/// How far a corner has to open past 180 degrees to count as an inward one: 1 degree. Under it
/// `phi^2` still leaves the corner as `r^1.98`, which the grids hold as they hold a smooth side.
const INWARD: f64 = PI / 180.0;
/// How far from a corner, in parts of its sides, their directions there are read.
const CORNER_STEP: f64 = 1.0 / 1024.0;
/// [`SAME`] for a corner's angle, which is read from chords a [`CORNER_STEP`] long.
const SAME_ANGLE: f64 = 1e-6;
/// Most spans along the box's longer side.
const MAX_SPANS: usize = 128;
/// The weight of `phi = 0` along the loop against its Poisson residual inside.
const EDGE_WEIGHT: f64 = 30.0;
/// The weight of `phi`'s second derivatives past the loop against its Poisson residual inside (the
/// pin's `PAST`). A loop can leave much of its box empty, half of it for a triangle, and the penalty
/// on the jumps alone leaves `phi` so loose there that rounding decides whether its equations have an
/// answer: the finest grid was then lost from some of the loop's lines and not from others.
const PAST: f64 = 1e-4;
/// The second derivatives, a row each.
const SECOND: [&[[usize; 2]]; 3] = [&[[2, 0]], &[[1, 1]], &[[0, 2]]];
/// The weights of the fifth derivative's jumps for `phi` and for the dome.
const JUMPS: [f64; 2] = [1e-6, 1e-10];
/// The weight of the points past the loop against those inside.
const OUTSIDE: f64 = 1e-5;
/// How far the dome may be from `phi`'s power inside the loop, in parts of its height, before a
/// finer grid is tried.
const CLOSE: f64 = 1e-4;
/// How far a dome may be from `phi`'s power inside the loop, in parts of its height, to be this
/// loop's dome at all. Over a strip 200 times as long as it is wide the finest grid, its cells far
/// longer than wide, keeps to the loop and yet rises and falls along the strip, by three tenths.
const ASTRAY: f64 = 0.1;
/// The cosine of the sharpest turn between two steps along the control net (160 degrees) before
/// a finer grid is tried: an offset adds to a turn.
const SHARPEST: f64 = -0.94;

/// Counts of cells and of points that come out at a limit but for this much go one way: rounding,
/// which follows the line the loop starts with, must not choose between two grids. In the box's unit
/// it is how near a point of the grid is to the loop to count as on it, too.
const SAME: f64 = 1e-9;

/// A dome over a loop ([`dome_loop`]).
#[derive(Clone, Debug)]
pub struct LoopDome {
    /// `S(u, v) = origin + u axes[0] + v axes[1] + h(u, v) normal`.
    pub surface: NurbsSurface<3>,
    /// The plane's origin.
    pub origin: Point3,
    /// The surface's parameter directions, unit and square to each other.
    pub axes: [Vec3; 2],
    /// The plane's normal, its largest component positive. Components within a billionth of the
    /// largest, relative, count as equal to it, and the first of them in the order x, y, z
    /// decides: a plane tilted past that from 45 degrees can have its dome on the other side.
    pub normal: Vec3,
    /// Whether the loop runs counter-clockwise about the normal.
    pub counter_clockwise: bool,
    /// The largest distance along the normal from a loop point read to the surface.
    pub deviation: f64,
    /// The dome's highest point above the plane, with the crown's sign.
    pub height: f64,
    /// Spans each way.
    pub spans: [usize; 2],
    /// Loop points read.
    pub stations: usize,
}

/// The loop's points along side `k` at `t` in `[0, 1]`, `t = 0` its start; `None` for one that
/// cannot be read.
pub type LoopPointFn<'a> = dyn Fn(usize, f64) -> Option<Point3> + 'a;

/// The dome over the closed planar loop of `sides` curves. Its highest point is `crown` times the
/// loop's size above the plane, the size the diagonal [`fill_matched`](super::fill_matched)'s
/// crown is measured by; it touches the plane along the loop to order `contact` (1 tangent, 2 with
/// its curvature; clamped to 1 to [`MAX_CONTACT`]).
///
/// The box is the smallest one with a side along the loop, so a rectangle's sides run along the
/// grid; of several as small, the one turned least from the direction of the loop's farthest
/// point. Grids are tried from coarse to fine until every loop point read is within `tol` of the
/// surface and the inside is close to the dome's own shape; each is one unit of `budget`, and more
/// past 48 spans, in step with its work.
///
/// A loop with a corner that opens past 180 degrees inside, by more than 1 degree, takes the
/// power of the dome's shape that corner needs, on finer grids (module docs): that dome leaves the
/// plane more slowly along the whole loop.
///
/// # Errors
///
/// [`PatchRefusal::Count`] for no side or too many; [`PatchRefusal::MatchSpec`] for a crown out of
/// range or a tolerance not positive; [`PatchRefusal::Neighbour`] for a side with a point not
/// finite; [`PatchUnsupported::NotHeightField`] for a loop that encloses no area or crosses
/// itself; [`PatchUnsupported::MatchShort`] for a loop no grid follows within `tol`, or
/// whose every dome that does is more than a tenth of its height off the shape inside;
/// [`PatchUnsupported::InwardCorner`] instead where that loop has a corner that opens past 180
/// degrees;
/// [`PatchError::Exhausted`], [`PatchError::Stopped`].
pub fn dome_loop(
    sides: usize,
    point: &LoopPointFn<'_>,
    tol: f64,
    crown: f64,
    contact: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<LoopDome, PatchError> {
    if sides == 0 || sides.saturating_mul(FRAME_POINTS) > MAX_LOOP_POINTS / 2 {
        return Err(PatchError::Refused(PatchRefusal::Count { given: sides }));
    }
    // Range tests also throw out NaN.
    if !(tol.is_finite() && tol > 0.0 && (super::MIN_CROWN..=super::MAX_CROWN).contains(&crown)) {
        return Err(PatchError::Refused(PatchRefusal::MatchSpec));
    }
    let contact = contact.clamp(1, MAX_CONTACT);
    let seats = sample(&vec![FRAME_POINTS; sides], point)?;
    let plan = Plan::new(&seats)?;
    let height = crown * plan.size;
    let corner = inward_corner(&plan, sides, point)?;
    // What the levels of one grid share is made once, `phi` above all.
    let mut grounds: BTreeMap<usize, Option<Ground>> = BTreeMap::new();
    let mut fit = |level: Level| {
        stop.check().map_err(|_| PatchError::Stopped)?;
        budget.charge(level.work()).map_err(PatchError::Exhausted)?;
        let ground = match grounds.entry(level.spans) {
            Entry::Occupied(known) => known.into_mut(),
            Entry::Vacant(new) => new.insert(Ground::new(&plan, &seats, point, level.spans, stop)?),
        };
        match ground {
            Some(ground) => fit(&plan, ground, height, contact, level, stop),
            None => Ok(None),
        }
    };
    let mut off = f64::INFINITY;
    // The finest dome so far that keeps the loop without folding, or the closest inside of those
    // made for an inward corner: what is left where no grid is as close as asked inside.
    let mut kept = None;
    let coarse = LEVELS.len() - 2;
    // The pin tries the coarse grids with the contact's own power on a loop with an inward corner
    // too. None was seen to take one, and where one did, the crown would choose between two shapes.
    let levels = if corner.is_some() {
        &[][..]
    } else {
        &LEVELS[..]
    };
    for (index, &level) in levels.iter().enumerate() {
        let Some(made) = fit(level)? else { continue };
        off = off.min(made.short());
        let keeps = made.stands(tol);
        if index < coarse {
            if keeps && !made.folds {
                if made.miss <= CLOSE {
                    return Ok(made.dome);
                }
                kept = Some(made.dome);
            }
            continue;
        }
        if (!keeps || (made.miss > CLOSE && made.miss <= NEARLY * CLOSE))
            && let Some(lighter) = fit(level.lighter())?
        {
            off = off.min(lighter.short());
            if lighter.stands(tol) && (!keeps || lighter.miss <= CLOSE) {
                return Ok(lighter.dome);
            }
        }
        if keeps {
            return Ok(made.dome);
        }
    }
    if let Some(angle) = corner {
        let power = Some(corner_power(contact, angle));
        let mut least = f64::INFINITY;
        for spans in CORNER_SPANS {
            if spans == MAX_SPANS && kept.is_some() {
                break;
            }
            let level = Level {
                power,
                ..Level::new(spans, 1e3)
            };
            let Some(made) = fit(level)? else { continue };
            off = off.min(made.short());
            if made.stands(tol) && !made.folds {
                if made.miss <= CLOSE {
                    return Ok(made.dome);
                }
                if made.miss < least {
                    least = made.miss;
                    kept = Some(made.dome);
                }
            }
        }
    }
    if kept.is_none()
        && corner.is_none()
        && let Some(made) = fit(Level::new(32, 1e3).lighter())?
    {
        off = off.min(made.short());
        if made.stands(tol) && !made.folds {
            kept = Some(made.dome);
        }
    }
    kept.ok_or(PatchError::Unsupported(match corner {
        Some(angle) => PatchUnsupported::InwardCorner {
            angle,
            deviation: off,
        },
        None => PatchUnsupported::MatchShort {
            deviation: off,
            angle: 0.0,
            curvature: 0.0,
        },
    }))
}

impl Fit {
    /// Whether it is this loop's dome: on the loop within `tol`, and not [`ASTRAY`] inside.
    fn stands(&self, tol: f64) -> bool {
        self.dome.deviation <= tol && self.astray <= ASTRAY
    }

    /// How far it falls short, for a refusal: off the loop, or off its own shape where that is
    /// what turns it away.
    fn short(&self) -> f64 {
        if self.astray <= ASTRAY {
            self.dome.deviation
        } else {
            self.dome
                .deviation
                .max(self.astray * self.dome.height.abs())
        }
    }
}

/// The widest angle the loop opens to inside at a corner between two of its sides, where that is
/// past 180 degrees by [`INWARD`]; `None` for a loop with no such corner.
///
/// Each side's direction there is a chord of its own, from its own end to a point a [`CORNER_STEP`]
/// in, and the angle between two of them is read in space. So the loop run the other way reads the
/// same numbers, to the last bit: an angle at a limit counts the same both ways round. The plane,
/// which is made from the points in their order, only says which way the loop turns.
///
/// On a convex loop such chords never turn away from the inside, however long, so it has no such
/// corner, whatever its sides.
fn inward_corner(
    plan: &Plan,
    sides: usize,
    point: &LoopPointFn<'_>,
) -> Result<Option<f64>, PatchError> {
    let at = |k: usize, t: f64| {
        let p = point(k, t).filter(|p| p.is_finite());
        p.ok_or(PatchError::Refused(PatchRefusal::Neighbour(k)))
    };
    let mut widest = PI + INWARD + SAME_ANGLE;
    let mut found = None;
    for k in 0..sides {
        let last = (k + sides - 1) % sides;
        let a = at(last, 1.0)? - at(last, 1.0 - CORNER_STEP)?;
        let b = at(k, CORNER_STEP)? - at(k, 0.0)?;
        let across = a.cross(b);
        let turn = fmath::atan2(across.length(), a.dot(b));
        let inwards = (across.dot(plan.normal) > 0.0) == plan.counter_clockwise;
        let angle = if inwards { PI - turn } else { PI + turn };
        if angle > widest {
            widest = angle;
            found = Some(angle);
        }
    }
    Ok(found)
}

/// The power of `phi` that leaves every corner of a loop as a surface smooth enough does, `corner`
/// being its widest inward one's angle `w`: at least `(contact + 2) w / pi`, which is a whole
/// number at a square corner for contact 2 ([`SAME_ANGLE`]).
fn corner_power(contact: usize, corner: f64) -> usize {
    let least = contact + 2;
    // An angle is under a full turn, so the power is at most twice that.
    (least..2 * least)
        .find(|power| *power as f64 * PI >= least as f64 * (corner - SAME_ANGLE))
        .unwrap_or(2 * least)
}

/// A dome one grid makes.
struct Fit {
    dome: LoopDome,
    /// How far it is from `phi`'s power inside, in parts of its height.
    miss: f64,
    /// The same for the dome as it is handed out, its net brought to a height of 1.
    astray: f64,
    /// Whether its control net turns back on itself ([`SHARPEST`]).
    folds: bool,
}

/// The dome `level` makes on the grid of `ground`; `None` where its equations have no finite
/// answer.
fn fit(
    plan: &Plan,
    ground: &Ground,
    height: f64,
    contact: usize,
    level: Level,
    stop: &Stop,
) -> Result<Option<Fit>, PatchError> {
    let Some(Raised {
        heights: net,
        miss,
        astray,
    }) = ground.dome(contact, level, stop)?
    else {
        return Ok(None);
    };
    let grid = &ground.grid;
    let deviation = ground
        .checked
        .iter()
        .map(|(q, z)| {
            grid.value(&net, *q)
                .map_or(f64::INFINITY, |h| (height * h - z).abs())
        })
        .fold(0.0, f64::max);
    if !deviation.is_finite() {
        return Ok(None);
    }
    Ok(Some(Fit {
        folds: grid.folds(&net, height / plan.unit),
        dome: LoopDome {
            surface: grid.surface(plan, &net, height)?,
            origin: plan.origin,
            axes: plan.axes,
            normal: plan.normal,
            counter_clockwise: plan.counter_clockwise,
            deviation,
            height,
            spans: [grid.u.spans, grid.v.spans],
            stations: ground.checked.len(),
        },
        miss,
        astray,
    }))
}

/// The loop's points, `counts[k]` along side `k` from its start, side by side.
fn sample(counts: &[usize], point: &LoopPointFn<'_>) -> Result<Vec<Point3>, PatchError> {
    let mut out = Vec::with_capacity(counts.iter().sum());
    for (k, &count) in counts.iter().enumerate() {
        for i in 0..count {
            let p = point(k, i as f64 / count as f64).filter(|p| p.is_finite());
            out.push(p.ok_or(PatchError::Refused(PatchRefusal::Neighbour(k)))?);
        }
    }
    Ok(out)
}

/// The least and greatest coordinates of `points`.
fn extent(points: impl Iterator<Item = [f64; 2]>) -> [[f64; 2]; 2] {
    Extent2d::hull(points.map(Point2::from))
        .map_or([[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]], |b| {
            [b.min().to_array(), b.max().to_array()]
        })
}

/// The plane the dome stands on, its axes along the loop's smallest box, and that box.
struct Plan {
    origin: Point3,
    axes: [Vec3; 2],
    normal: Vec3,
    counter_clockwise: bool,
    lo: [f64; 2],
    hi: [f64; 2],
    /// The longer side of the box: the unit lengths are fitted in.
    unit: f64,
    size: f64,
}

impl Plan {
    fn new(points: &[Point3]) -> Result<Self, PatchError> {
        let every_other: Vec<Point3> = points.iter().step_by(2).copied().collect();
        let between: Vec<Point3> = points.iter().skip(1).step_by(2).copied().collect();
        let LoopFrame {
            o,
            x,
            y,
            n,
            counter_clockwise,
        } = sided_frame(&every_other, &between)?;
        let flat: Vec<[f64; 2]> = points
            .iter()
            .map(|p| [(*p - o).dot(x), (*p - o).dot(y)])
            .collect();
        check_projectable(points, &flat)?;
        let turned = |[c, s]: [f64; 2]| {
            extent(
                flat.iter()
                    .map(|q| [q[0] * c + q[1] * s, q[1] * c - q[0] * s]),
            )
        };
        let area = |[lo, hi]: [[f64; 2]; 2]| (hi[0] - lo[0]) * (hi[1] - lo[1]);
        // A triangle with no obtuse angle has three boxes of one size. The one turned least from
        // the frame's first axis is taken, and of two turned as far the one turned towards its
        // second: not the first along the loop.
        let lies = |[c, s]: [f64; 2]| (c.abs(), c * s);
        let nearer = |a: [f64; 2], b: [f64; 2]| {
            let ((ca, sa), (cb, sb)) = (lies(a), lies(b));
            ca > cb + 1e-9 || (ca > cb - 1e-9 && sa > sb + 1e-9)
        };
        let mut along = [1.0, 0.0];
        let [lo, hi] = turned(along);
        let size = 1.02 * fmath::hypot(hi[0] - lo[0], hi[1] - lo[1]);
        let mut least = area([lo, hi]);
        for (a, b) in flat.iter().zip(flat.iter().cycle().skip(1)) {
            let step = [b[0] - a[0], b[1] - a[1]];
            let length = fmath::hypot(step[0], step[1]);
            if length > 0.0 {
                let turn = step.map(|s| s / length);
                let this = area(turned(turn));
                if this < least * (1.0 - 1e-6)
                    || (this < least * (1.0 + 1e-6) && nearer(turn, along))
                {
                    (along, least) = (turn, this);
                }
            }
        }
        let [lo, hi] = turned(along);
        if hi[0] - lo[0] > hi[1] - lo[1] {
            along = [along[1], -along[0]];
        }
        let [lo, hi] = turned(along);
        let pad = [0.01 * (hi[0] - lo[0]), 0.01 * (hi[1] - lo[1])];
        let lo = [lo[0] - pad[0], lo[1] - pad[1]];
        let hi = [hi[0] + pad[0], hi[1] + pad[1]];
        let unit = hi[1] - lo[1];
        if !(hi[0] - lo[0] > 0.0 && unit.is_finite() && size.is_finite()) {
            return Err(PatchError::Unsupported(PatchUnsupported::NotHeightField));
        }
        Ok(Self {
            origin: o,
            axes: [x * along[0] + y * along[1], y * along[0] - x * along[1]],
            normal: n,
            counter_clockwise,
            lo,
            hi,
            unit,
            size,
        })
    }

    /// A point's place in the box, in the box's unit, and its height above the plane.
    fn project(&self, p: Point3) -> ([f64; 2], f64) {
        let d = p - self.origin;
        let [x, y] = self.axes;
        let at = [
            (d.dot(x) - self.lo[0]) / self.unit,
            (d.dot(y) - self.lo[1]) / self.unit,
        ];
        (at, d.dot(self.normal))
    }
}

/// One direction's basis at a parameter: the first function alive there, and the derivatives of
/// the ones alive, `rows[order][function]`.
#[derive(Clone, Copy)]
struct Basis {
    first: usize,
    rows: [[f64; ALIVE]; ROWS],
}

/// The products of two directions' basis derivatives at a point, `u`'s function fastest.
struct Row {
    first: [usize; 2],
    values: [f64; ALIVE * ALIVE],
}

impl Row {
    /// The sum of the derivatives `orders` (along `u`, along `v`).
    fn new(u: &Basis, v: &Basis, orders: &[[usize; 2]]) -> Self {
        let mut values = [0.0; ALIVE * ALIVE];
        for &[du, dv] in orders {
            let (Some(a), Some(b)) = (u.rows.get(du), v.rows.get(dv)) else {
                continue;
            };
            for (chunk, wv) in values.as_chunks_mut::<ALIVE>().0.iter_mut().zip(b) {
                for (slot, wu) in chunk.iter_mut().zip(a) {
                    *slot += wu * wv;
                }
            }
        }
        Self {
            first: [u.first, v.first],
            values,
        }
    }

    /// The row's entries as `(control point, factor)`, control points ascending.
    fn terms(&self, across: usize) -> [(usize, f64); ALIVE * ALIVE] {
        let mut out = [(0, 0.0); ALIVE * ALIVE];
        for (t, (slot, value)) in out.iter_mut().zip(self.values).enumerate() {
            let at = (self.first[1] + t / ALIVE) * across + self.first[0] + t % ALIVE;
            *slot = (at, value);
        }
        out
    }
}

/// The sums, over the lattice points of one span of an axis, of the products of the basis's
/// derivatives there up to the second: `of[a][b][i][j]` is that of the `a`-th of the `i`-th
/// function alive with the `b`-th of the `j`-th.
struct Sums {
    first: usize,
    of: [[[[f64; ALIVE]; ALIVE]; 3]; 3],
}

impl Sums {
    /// Of each span of the points `lattice`.
    fn of(lattice: &[(f64, Basis)]) -> Vec<Self> {
        let spans = lattice.chunks(PER_CELL).map(|points| {
            let mut of = [[[[0.0; ALIVE]; ALIVE]; 3]; 3];
            for (_, basis) in points {
                for (by_b, a) in of.iter_mut().zip(&basis.rows) {
                    for (sums, b) in by_b.iter_mut().zip(&basis.rows) {
                        for (row, x) in sums.iter_mut().zip(a) {
                            for (slot, y) in row.iter_mut().zip(b) {
                                *slot += x * y;
                            }
                        }
                    }
                }
            }
            let first = points.first().map_or(0, |(_, basis)| basis.first);
            Self { first, of }
        });
        spans.collect()
    }
}

/// Rows a lattice point is held to, each a sum of derivatives with its weight.
type Asked<'a> = [(&'a [[usize; 2]], f64)];

/// A least-squares problem on the grid's control heights, as banded normal equations.
struct Equations {
    band: Band,
    right: Vec<f64>,
    across: usize,
}

impl Equations {
    /// Adds `weight (row . c)^2`.
    fn hold(&mut self, row: &Row, weight: f64) {
        let terms = row.terms(self.across);
        for (t, &(r, a)) in terms.iter().enumerate() {
            let scaled = weight * a;
            for &(s, b) in terms.iter().skip(t) {
                self.band.add(r, s, scaled * b);
            }
        }
    }

    /// With [`Equations::hold`], adds `weight (row . c - target)^2`, but for a constant.
    fn aim(&mut self, row: &Row, target: f64, weight: f64) {
        for (r, a) in row.terms(self.across) {
            if let Some(slot) = self.right.get_mut(r) {
                *slot += weight * a * target;
            }
        }
    }

    /// [`Equations::hold`] at every lattice point of the cell of the spans `u` and `v`.
    // perf: the products of a row's entries split into a factor along `u` and one along `v`, so a
    // cell takes its sums along each, not its points one by one.
    fn hold_cell(&mut self, [u, v]: [&Sums; 2], asked: &Asked<'_>) {
        let at = |sums: &Sums, a: usize, b: usize| sums.of.get(a)?.get(b).copied();
        let mut parts = Vec::with_capacity(4);
        for (orders, weight) in asked {
            for [au, av] in *orders {
                for [bu, bv] in *orders {
                    if let (Some(along_u), Some(along_v)) = (at(u, *au, *bu), at(v, *av, *bv)) {
                        parts.push((*weight, along_u, along_v));
                    }
                }
            }
        }
        for j in 0..ALIVE {
            for l in j..ALIVE {
                let mut block = [[0.0; ALIVE]; ALIVE];
                for (weight, along_u, along_v) in &parts {
                    let Some(y) = along_v.get(j).and_then(|row| row.get(l)) else {
                        continue;
                    };
                    let scaled = weight * y;
                    for (to, from) in block.iter_mut().flatten().zip(along_u.iter().flatten()) {
                        *to += scaled * from;
                    }
                }
                let r = (v.first + j) * self.across + u.first;
                let s = (v.first + l) * self.across + u.first;
                for (i, row) in block.iter().enumerate() {
                    // The band holds the upper half.
                    for (k, value) in row.iter().enumerate().skip(if j == l { i } else { 0 }) {
                        self.band.add(r + i, s + k, *value);
                    }
                }
            }
        }
    }

    /// `None` where they have no finite answer.
    fn solve(self, stop: &Stop) -> Result<Option<Vec<f64>>, PatchError> {
        let factor = self.band.factor_rows_while(|| stop.check().is_ok());
        stop.check().map_err(|_| PatchError::Stopped)?;
        Ok(factor.and_then(|f| f.substitute(self.right)).ok())
    }
}

/// One direction of the grid: clamped uniform knots over `[0, side]`.
struct Axis {
    spans: usize,
    side: f64,
    knots: KnotVector,
}

/// Clamped uniform knots of [`DEGREE`] over `[lo, hi]`.
fn knots(spans: usize, lo: f64, hi: f64) -> Result<KnotVector, PatchError> {
    let mut out = vec![lo; DEGREE + 1];
    out.extend((1..spans).map(|i| lo + (hi - lo) * i as f64 / spans as f64));
    out.extend([hi; DEGREE + 1]);
    KnotVector::new(DEGREE, out).map_err(|_| defect("a dome grid's knots"))
}

/// The mean of each control point's inner knots.
fn averages(knots: &KnotVector) -> Vec<f64> {
    let ks = knots.knots();
    let inner = ks.get(1..ks.len().saturating_sub(1)).unwrap_or_default();
    inner
        .windows(DEGREE)
        .map(|w| w.iter().sum::<f64>() / DEGREE as f64)
        .collect()
}

impl Axis {
    fn new(spans: usize, side: f64) -> Result<Self, PatchError> {
        Ok(Self {
            spans,
            side,
            knots: knots(spans, 0.0, side)?,
        })
    }

    /// The length of a span.
    fn step(&self) -> f64 {
        self.side / self.spans as f64
    }

    /// Its control points.
    const fn count(&self) -> usize {
        self.spans + DEGREE
    }

    /// The basis at `x` and its derivatives below `K`.
    fn basis<const K: usize>(&self, x: f64) -> Option<Basis> {
        let x = x.clamp(0.0, self.side);
        let near = if x < self.side {
            Approach::Above
        } else {
            Approach::Below
        };
        let table = self.knots.basis_derivs::<K>(x, near).ok()?;
        let mut rows = [[0.0; ALIVE]; ROWS];
        for (k, row) in rows.iter_mut().enumerate().take(K) {
            row.copy_from_slice(table.row(k)?);
        }
        Some(Basis {
            first: table.first(),
            rows,
        })
    }

    /// An even lattice of [`PER_CELL`] points a span, with the basis up to the second derivative.
    fn lattice(&self) -> Option<Vec<(f64, Basis)>> {
        (0..self.spans * PER_CELL)
            .map(|i| {
                let x = (i as f64 + 0.5) * self.step() / PER_CELL as f64;
                Some((x, self.basis::<3>(x)?))
            })
            .collect()
    }

    /// At each inner knot, the first control point beside it and the jump of the fifth derivative
    /// across it, taken in spans, as factors on that control point and the ones after it.
    fn jumps(&self) -> Option<Vec<(usize, [f64; ALIVE + 1])>> {
        let scale = power(self.step(), DEGREE);
        let fifth = |s: usize| self.basis::<ROWS>((s as f64 + 0.5) * self.step());
        (1..self.spans)
            .map(|s| {
                let (before, after) = (fifth(s - 1)?, fifth(s)?);
                let ([.., old], [.., new]) = (before.rows, after.rows);
                let mut jump = [0.0; ALIVE + 1];
                for (slot, value) in jump.iter_mut().zip(old) {
                    *slot -= value * scale;
                }
                for (slot, value) in jump.iter_mut().skip(1).zip(new) {
                    *slot += value * scale;
                }
                Some((before.first, jump))
            })
            .collect()
    }
}

/// `x` to the `n`-th power by products, the same on every machine.
fn power(x: f64, n: usize) -> f64 {
    (0..n).fold(1.0, |p, _| p * x)
}

/// What one grid's equations give.
struct Raised {
    /// The control heights, the dome's own height brought to 1.
    heights: Vec<f64>,
    /// How far the dome was from `phi`'s power inside before that, as the pin chooses its grid.
    miss: f64,
    /// How far it is now.
    astray: f64,
}

/// The grid over the plan's box, in the box's unit.
struct Grid {
    u: Axis,
    v: Axis,
}

impl Grid {
    /// `level` spans across the box's shorter side, and as many along the longer as keep the
    /// cells about square.
    fn new(plan: &Plan, level: usize) -> Result<Self, PatchError> {
        let side = (plan.hi[0] - plan.lo[0]) / plan.unit;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let along = (level as f64 / side - SAME).round().min(MAX_SPANS as f64) as usize;
        Ok(Self {
            u: Axis::new(level, side)?,
            v: Axis::new(along.max(level), 1.0)?,
        })
    }

    /// How many points to fit along each side: about four a cell where the side runs fastest.
    fn loop_counts(&self, plan: &Plan, seats: &[Point3]) -> Vec<usize> {
        let (du, dv) = (self.u.step(), self.v.step());
        let at: Vec<[f64; 2]> = seats.iter().map(|&p| plan.project(p).0).collect();
        let steps: Vec<f64> = at
            .iter()
            .zip(at.iter().cycle().skip(1))
            .map(|(a, b)| ((b[0] - a[0]).abs() / du).max((b[1] - a[1]).abs() / dv))
            .collect();
        steps
            .chunks(FRAME_POINTS)
            .map(|side| {
                let fastest = side.iter().copied().fold(0.0, f64::max) * FRAME_POINTS as f64;
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let count = (4.0 * fastest - SAME)
                    .ceil()
                    .clamp(16.0, MAX_LOOP_POINTS as f64) as usize;
                count
            })
            .collect()
    }

    /// Each loop point's basis, up to the highest contact's derivative, and the length of loop it
    /// stands for.
    fn edge(&self, rim: &[[f64; 2]]) -> Option<Vec<([Basis; 2], f64)>> {
        let gap = |a: &[f64; 2], b: &[f64; 2]| fmath::hypot(b[0] - a[0], b[1] - a[1]);
        let m = rim.len();
        rim.iter()
            .enumerate()
            .map(|(k, q)| {
                let (before, after) = (rim.get((k + m - 1) % m)?, rim.get((k + 1) % m)?);
                let at = [
                    self.u.basis::<{ MAX_CONTACT + 1 }>(q[0])?,
                    self.v.basis::<{ MAX_CONTACT + 1 }>(q[1])?,
                ];
                Some((at, 0.5 * (gap(before, q) + gap(q, after))))
            })
            .collect()
    }

    /// The derivatives `orders` (summed) of the net's height at a point with those bases.
    fn read(&self, net: &[f64], u: &Basis, v: &Basis, orders: &[[usize; 2]]) -> f64 {
        Row::new(u, v, orders)
            .terms(self.u.count())
            .iter()
            .map(|&(k, a)| a * net.get(k).copied().unwrap_or(f64::NAN))
            .sum()
    }

    fn value(&self, net: &[f64], q: [f64; 2]) -> Option<f64> {
        let (u, v) = (self.u.basis::<1>(q[0])?, self.v.basis::<1>(q[1])?);
        Some(self.read(net, &u, &v, &[[0, 0]])).filter(|h| h.is_finite())
    }

    /// Equations holding only the penalty on the fifth derivative's jumps across the knots, each
    /// squared jump weighed by `weight` times a cell's area.
    fn equations(&self, weight: f64) -> Option<Equations> {
        let (across, along) = (self.u.count(), self.v.count());
        let mut band = Band::new(across * along, (DEGREE + 1) * across).ok()?;
        let weight = weight * self.u.step() * self.v.step();
        for (axis, stride, other, lines) in
            [(&self.u, 1, across, along), (&self.v, across, 1, across)]
        {
            for (first, jump) in axis.jumps()? {
                for line in 0..lines {
                    let start = line * other + first * stride;
                    for (k, a) in jump.iter().enumerate() {
                        for (l, b) in jump.iter().enumerate().skip(k) {
                            band.add(start + k * stride, start + l * stride, weight * a * b);
                        }
                    }
                }
            }
        }
        Some(Equations {
            band,
            right: vec![0.0; across * along],
            across,
        })
    }

    /// The net's greatest height near its highest sample `(height, place)`: Newton's method on the
    /// gradient, kept only while it climbs.
    fn peak(&self, net: &[f64], (mut height, mut q): (f64, [f64; 2])) -> f64 {
        for _ in 0..12 {
            let (Some(u), Some(v)) = (self.u.basis::<3>(q[0]), self.v.basis::<3>(q[1])) else {
                break;
            };
            let read = |du: usize, dv: usize| self.read(net, &u, &v, &[[du, dv]]);
            let (gu, gv) = (read(1, 0), read(0, 1));
            let (uu, uv, vv) = (read(2, 0), read(1, 1), read(0, 2));
            let det = uu * vv - uv * uv;
            if !(det > 0.0 && uu < 0.0) {
                break;
            }
            let next = [
                q[0] - (vv * gu - uv * gv) / det,
                q[1] - (uu * gv - uv * gu) / det,
            ];
            match self.value(net, next) {
                Some(there) if there > height => (height, q) = (there, next),
                _ => break,
            }
        }
        height
    }

    /// Whether the control net, `height` box sides high, turns more sharply than [`SHARPEST`]
    /// between two steps along a row or a column.
    fn folds(&self, net: &[f64], height: f64) -> bool {
        let across = self.u.count();
        let sharp = |places: &[f64], line: &mut dyn Iterator<Item = f64>| {
            let mut before: Option<[f64; 2]> = None;
            let mut from: Option<[f64; 2]> = None;
            for (x, h) in places.iter().zip(line) {
                let here = [*x, h * height];
                if let Some([x0, h0]) = from.replace(here) {
                    let step = [here[0] - x0, here[1] - h0];
                    let length = fmath::hypot(step[0], step[1]);
                    let turn = step.map(|s| s / length);
                    if before
                        .replace(turn)
                        .is_some_and(|l| l[0] * turn[0] + l[1] * turn[1] < SHARPEST)
                    {
                        return true;
                    }
                }
            }
            false
        };
        let (us, vs) = (averages(&self.u.knots), averages(&self.v.knots));
        net.chunks(across)
            .any(|row| sharp(&us, &mut row.iter().copied()))
            || (0..across).any(|i| sharp(&vs, &mut net.iter().skip(i).step_by(across).copied()))
    }

    /// The surface of the net, `height` times as high, on the plan's plane.
    fn surface(
        &self,
        plan: &Plan,
        net: &[f64],
        height: f64,
    ) -> Result<NurbsSurface<3>, PatchError> {
        let ku = knots(self.u.spans, plan.lo[0], plan.hi[0])?;
        let kv = knots(self.v.spans, plan.lo[1], plan.hi[1])?;
        let (us, vs) = (averages(&ku), averages(&kv));
        let [x, y] = plan.axes;
        let mut points = Vec::with_capacity(net.len());
        for (i, u) in us.iter().enumerate() {
            for (j, v) in vs.iter().enumerate() {
                let h = net.get(j * us.len() + i).copied().unwrap_or(f64::NAN);
                let p = plan.origin + x * *u + y * *v + plan.normal * (height * h);
                points.push([p.x, p.y, p.z]);
            }
        }
        let net = Net::new(us.len(), vs.len(), points).map_err(PatchError::Surface)?;
        NurbsSurface::new(ku, kv, net, None).map_err(PatchError::Surface)
    }
}

/// A grid over the loop with `phi` on it: what the [`Level`]s of one number of spans share.
struct Ground {
    grid: Grid,
    /// The loop's points, their place in the box and their height above the plane: every other one
    /// is fitted, the ones between are only checked.
    checked: Vec<([f64; 2], f64)>,
    /// The lattice, [`PER_CELL`] points a span, with the basis at each point and its sums over each
    /// span, along `u` and `v`.
    lattice: [Vec<(f64, Basis)>; 2],
    sums: [Vec<Sums>; 2],
    /// The lattice points inside the loop, each with its place along `u` and `v`.
    inside: Vec<[usize; 2]>,
    /// The spans of the cells with all their points inside the loop, and with all past it.
    whole: [Vec<[usize; 2]>; 2],
    /// The points inside and past the loop in the cells it cuts.
    cut: [Vec<[usize; 2]>; 2],
    /// Each fitted loop point's basis and the length of loop it stands for.
    edge: Vec<([Basis; 2], f64)>,
    /// `phi` at the points `inside`, in parts of the greatest.
    depth: Vec<f64>,
}

impl Ground {
    /// `None` where the loop is too long for the grid, or `phi`'s equations have no finite answer.
    fn new(
        plan: &Plan,
        seats: &[Point3],
        point: &LoopPointFn<'_>,
        spans: usize,
        stop: &Stop,
    ) -> Result<Option<Self>, PatchError> {
        let grid = Grid::new(plan, spans)?;
        let counts = grid.loop_counts(plan, seats);
        if counts.iter().sum::<usize>() > MAX_LOOP_POINTS / 2 {
            return Ok(None);
        }
        let doubled: Vec<usize> = counts.iter().map(|c| 2 * c).collect();
        let all = sample(&doubled, point)?;
        let checked: Vec<([f64; 2], f64)> = all.iter().map(|&p| plan.project(p)).collect();
        let rim: Vec<[f64; 2]> = checked.iter().step_by(2).map(|(q, _)| *q).collect();
        let (Some(us), Some(vs), Some(edge)) =
            (grid.u.lattice(), grid.v.lattice(), grid.edge(&rim))
        else {
            return Ok(None);
        };
        let sums = [Sums::of(&us), Sums::of(&vs)];
        let mut ground = Self {
            grid,
            checked,
            lattice: [us, vs],
            sums,
            inside: Vec::new(),
            whole: [Vec::new(), Vec::new()],
            cut: [Vec::new(), Vec::new()],
            edge,
            depth: Vec::new(),
        };
        ground.sort(&rim, stop)?;
        let Some(depth) = ground.phi(stop)? else {
            return Ok(None);
        };
        ground.depth = depth;
        Ok(Some(ground))
    }

    /// Sorts the lattice's points into those inside the loop `rim` and those past it. A point on
    /// the loop ([`touched`]) is past it, however the crossing beside it is rounded.
    fn sort(&mut self, rim: &[[f64; 2]], stop: &Stop) -> Result<(), PatchError> {
        let [us, vs] = &self.lattice;
        for (span, rows) in vs.chunks(PER_CELL).enumerate() {
            stop.check().map_err(|_| PatchError::Stopped)?;
            // Whether each point of these rows is inside, row by row.
            let within: Vec<Vec<bool>> = rows
                .iter()
                .map(|(v, _)| {
                    let (across, touched) = (crossings(rim, *v), touched(rim, *v));
                    us.iter()
                        .map(|(u, _)| {
                            let on = touched.iter().any(|[from, to]| from <= u && u <= to);
                            !on && across.iter().filter(|x| u < x).count() % 2 == 1
                        })
                        .collect()
                })
                .collect();
            for (k, row) in within.iter().enumerate() {
                let here = row.iter().enumerate().filter(|(_, is)| **is);
                self.inside
                    .extend(here.map(|(i, _)| [i, span * PER_CELL + k]));
            }
            for cell in 0..self.grid.u.spans {
                let points = || {
                    within.iter().enumerate().flat_map(move |(k, row)| {
                        let cells = row.iter().enumerate();
                        cells
                            .skip(cell * PER_CELL)
                            .take(PER_CELL)
                            .map(move |(i, is)| ([i, span * PER_CELL + k], *is))
                    })
                };
                let (all, any) = (points().all(|(_, is)| is), points().any(|(_, is)| is));
                let ([inner, outer], [cut_in, cut_out]) = (&mut self.whole, &mut self.cut);
                if all {
                    inner.push([cell, span]);
                } else if !any {
                    outer.push([cell, span]);
                } else {
                    cut_in.extend(points().filter(|(_, is)| *is).map(|(at, _)| at));
                    cut_out.extend(points().filter(|(_, is)| !*is).map(|(at, _)| at));
                }
            }
        }
        Ok(())
    }

    /// The basis at a lattice point.
    fn basis(&self, [i, j]: [usize; 2]) -> Option<[&Basis; 2]> {
        let [us, vs] = &self.lattice;
        Some([&us.get(i)?.1, &vs.get(j)?.1])
    }

    /// Holds every lattice point on one side of the loop to `asked`: the cells `whole` and the
    /// points `cut` of that side.
    fn hold(
        &self,
        to: &mut Equations,
        whole: &[[usize; 2]],
        cut: &[[usize; 2]],
        asked: &Asked<'_>,
    ) {
        let [us, vs] = &self.sums;
        for &[i, j] in whole {
            if let (Some(u), Some(v)) = (us.get(i), vs.get(j)) {
                to.hold_cell([u, v], asked);
            }
        }
        for [u, v] in cut.iter().filter_map(|at| self.basis(*at)) {
            for (orders, weight) in asked {
                to.hold(&Row::new(u, v, orders), *weight);
            }
        }
    }

    /// The area of a cell, and the part of it a lattice point stands for.
    fn area(&self) -> [f64; 2] {
        let area = self.grid.u.step() * self.grid.v.step();
        [area, area / (PER_CELL * PER_CELL) as f64]
    }

    /// `phi` at the points `inside`, in parts of the greatest: its Poisson residual there, zero
    /// along the loop, and little bending past it.
    fn phi(&self, stop: &Stop) -> Result<Option<Vec<f64>>, PatchError> {
        let [area, share] = self.area();
        let laplacian: &[[usize; 2]] = &[[2, 0], [0, 2]];
        let Some(mut poisson) = self.grid.equations(JUMPS[0] / (area * area)) else {
            return Ok(None);
        };
        let ([whole_in, whole_out], [cut_in, cut_out]) = (&self.whole, &self.cut);
        self.hold(&mut poisson, whole_in, cut_in, &[(laplacian, share)]);
        for [u, v] in self.inside.iter().filter_map(|at| self.basis(*at)) {
            poisson.aim(&Row::new(u, v, laplacian), -1.0, share);
        }
        for ([u, v], length) in &self.edge {
            let weight = EDGE_WEIGHT * length / (area * area.sqrt());
            poisson.hold(&Row::new(u, v, &[[0, 0]]), weight);
        }
        let past = SECOND.map(|order| (order, PAST * share));
        self.hold(&mut poisson, whole_out, cut_out, &past);
        let Some(phi) = poisson.solve(stop)? else {
            return Ok(None);
        };
        let points = self.inside.iter().filter_map(|at| self.basis(*at));
        let depth: Vec<f64> = points
            .map(|[u, v]| self.grid.read(&phi, u, v, &[[0, 0]]).max(0.0))
            .collect();
        let deepest = depth.iter().copied().fold(0.0, f64::max);
        if !(deepest > 0.0 && deepest.is_finite()) {
            return Ok(None);
        }
        Ok(Some(depth.iter().map(|d| d / deepest).collect()))
    }

    /// The control heights of the dome of height 1, and how far it is from `phi`'s power inside;
    /// `None` where the equations have no finite answer. `level` weighs the contact along the loop
    /// and what is asked past it, and gives the power where it isn't `contact + 1`.
    fn dome(
        &self,
        contact: usize,
        level: Level,
        stop: &Stop,
    ) -> Result<Option<Raised>, PatchError> {
        let [area, share] = self.area();
        let step = area.sqrt();
        let exponent = level.power.unwrap_or(contact + 1);
        let shape: Vec<f64> = self.depth.iter().map(|p| power(*p, exponent)).collect();
        let Some(mut dome) = self.grid.equations(JUMPS[1]) else {
            return Ok(None);
        };
        let ([whole_in, whole_out], [cut_in, cut_out]) = (&self.whole, &self.cut);
        self.hold(&mut dome, whole_in, cut_in, &[(&[[0, 0]], share)]);
        for (at, target) in self.inside.iter().zip(&shape) {
            if let Some([u, v]) = self.basis(*at) {
                dome.aim(&Row::new(u, v, &[[0, 0]]), *target, share);
            }
        }
        let bend = level.bend * share * area * area;
        let [uu, uv, vv] = SECOND.map(|order| (order, bend));
        let flat: (&[[usize; 2]], f64) = (&[[0, 0]], OUTSIDE * share);
        self.hold(&mut dome, whole_out, cut_out, &[flat, uu, uv, vv]);
        for ([u, v], length) in &self.edge {
            for order in 0..=contact {
                let weight = level.hold * step * length * power(step, 2 * order);
                for du in 0..=order {
                    dome.hold(&Row::new(u, v, &[[du, order - du]]), weight);
                }
            }
        }
        let Some(mut net) = dome.solve(stop)? else {
            return Ok(None);
        };
        let mut miss: f64 = 0.0;
        let mut heights = Vec::with_capacity(shape.len());
        let mut top = (f64::NEG_INFINITY, [0.0; 2]);
        let [us, vs] = &self.lattice;
        for ([i, j], target) in self.inside.iter().zip(&shape) {
            let (Some((x, u)), Some((y, v))) = (us.get(*i), vs.get(*j)) else {
                continue;
            };
            let h = self.grid.read(&net, u, v, &[[0, 0]]);
            heights.push((h, *target));
            miss = miss.max((h - target).abs());
            if h > top.0 {
                top = (h, [*x, *y]);
            }
        }
        let peak = self.grid.peak(&net, top);
        if !(peak > 0.5 && peak.is_finite() && miss.is_finite()) {
            return Ok(None);
        }
        for h in &mut net {
            *h /= peak;
        }
        // The net is handed out at a height of 1, so that is the one to hold against the shape.
        let astray = heights
            .iter()
            .map(|(h, target)| (h / peak - target).abs())
            .fold(0.0, f64::max);
        Ok(Some(Raised {
            heights: net,
            miss,
            astray,
        }))
    }
}

/// The steps of the closed polyline `rim`.
fn steps(rim: &[[f64; 2]]) -> impl Iterator<Item = (&[f64; 2], &[f64; 2])> {
    rim.iter().zip(rim.iter().cycle().skip(1))
}

/// Where the closed polyline `rim` crosses the line `v = y`: a point of the line with an odd
/// number of these past it is inside, as [`inside`](super::matched::inside) has it.
fn crossings(rim: &[[f64; 2]], y: f64) -> Vec<f64> {
    steps(rim)
        .filter(|(a, b)| (a[1] > y) != (b[1] > y))
        .map(|(a, b)| a[0] + (y - a[1]) / (b[1] - a[1]) * (b[0] - a[0]))
        .collect()
}

/// The stretches of the line `v = y` that lie on the closed polyline `rim`, within [`SAME`].
fn touched(rim: &[[f64; 2]], y: f64) -> Vec<[f64; 2]> {
    steps(rim)
        .map(|(a, b)| if a[1] <= b[1] { (a, b) } else { (b, a) })
        .filter(|(low, high)| low[1] <= y + SAME && high[1] >= y - SAME)
        .map(|(low, high)| {
            let rise = high[1] - low[1];
            let at = |v: f64| low[0] + ((v - low[1]) / rise).clamp(0.0, 1.0) * (high[0] - low[0]);
            let [from, to] = if rise > SAME {
                [at(y - SAME), at(y + SAME)]
            } else {
                [low[0], high[0]]
            };
            [from.min(to) - SAME, from.max(to) + SAME]
        })
        .collect()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// A corner whose angle lies on one of the limits that choose the power, to the last bit, is
    /// read as the same angle both ways round, in any of 200 positions: 1 degree past 180, where a
    /// corner begins to count (rounding puts it on either side of that), and where the power goes
    /// up by one for contact 1 (240 degrees) and for contact 2 (225).
    #[test]
    fn a_corner_at_a_limit_is_the_same_both_ways_round() {
        for (limit, contact) in [(PI + INWARD, 1), (PI * 4.0 / 3.0, 1), (PI * 1.25, 2)] {
            let half = 0.5 * (limit + SAME_ANGLE - PI);
            let dip = -20.0 * fmath::sin(half) / fmath::cos(half);
            let flat = [
                [-20.0, -25.0],
                [20.0, -25.0],
                [20.0, 0.0],
                [0.0, dip],
                [-20.0, 0.0],
            ];
            let (mut counted, mut powers) = (0, Vec::new());
            for turn in 0..200 {
                let turned = 0.37 * f64::from(turn);
                let (c, s) = (fmath::cos(turned), fmath::sin(turned));
                let corners = flat.map(|[x, y]| {
                    let across = x * s + y * c;
                    Point3::new(x * c - y * s, 0.6 * across, 0.8 * across)
                });
                let on = |k: usize, t: f64| {
                    let (a, b) = (corners[k], corners[(k + 1) % 5]);
                    Some(a + (b - a) * t)
                };
                let back = |k: usize, t: f64| on(4 - k, 1.0 - t);
                let read = |point: &LoopPointFn<'_>| {
                    let plan = Plan::new(&sample(&[FRAME_POINTS; 5], point).unwrap()).unwrap();
                    inward_corner(&plan, 5, point).unwrap()
                };
                let (there, other) = (read(&on), read(&back));
                assert_eq!(
                    there.map(f64::to_bits),
                    other.map(f64::to_bits),
                    "{limit}, turn {turn}"
                );
                if let Some(angle) = there {
                    assert!((angle - limit - SAME_ANGLE).abs() < 1e-9, "{angle}");
                    counted += 1;
                    powers.push(corner_power(contact, angle));
                }
            }
            powers.sort_unstable();
            powers.dedup();
            // The positions do fall on both sides of the limit.
            if limit < PI + 2.0 * INWARD {
                assert!((1..200).contains(&counted), "{counted} of 200");
            } else {
                assert_eq!((counted, powers.len()), (200, 2), "{powers:?}");
            }
        }
    }
}
