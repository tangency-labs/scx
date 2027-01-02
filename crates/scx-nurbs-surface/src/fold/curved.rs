// Written for solidcorex. Apache-2.0.
//! Whether a curved net folds over itself inside a trim ([`NurbsSurface::curved_fold`], row
//! `PF7027`).
//!
//! **What counts.** A sheet folds where a connected part of it lies in a slab thinner than the
//! zone and lies over itself there: one disc wider than the zone covered by two branches of
//! opposite orientation, inside the trims ([`super::overlap`]). A tight bend with more than the
//! zone of room under it is no fold, however small its radius.
//!
//! **Where it cannot be.** Three tests, each of the cells round one another.
//!
//! - *The normals.* Let `f` and `g` be the heights of the two sheets over a disc of radius
//!   `r > zone / 2`, both in a slab thinner than the zone, that do not cross. By the divergence
//!   theorem the mean gradient of a function over a disc is at most `2 / (pi r)` of its span, so
//!   those of `f` and `g` differ by less than `4 / pi`. The normal of a mean gradient lies in
//!   every convex cone that holds the sheet's normals, and one sheet's are turned over: a cone
//!   that holds both holds two directions `180 - 2 atan(2 / pi) = 115` degrees apart or more. A
//!   part whose normals lie in one cone of less than half that ([`NARROW`]) holds no fold.
//! - *The room.* Let `A` be the least stretch of the mean of the partials over any set of points
//!   of the part, and `B` bound the second derivatives. The two points over the disc's centre are
//!   less than the zone apart, so less than `zone / A` in the parameters, and the partials there
//!   differ by less than `B zone / A`. If that is below `A` one tangent plane is brought to the
//!   other with no singular one between, by less than a right angle: no fold. So a sheet that
//!   leans as it turns is settled at cells of `A / B`, far above the zone. Across a knot of full
//!   multiplicity the partials differ by their jump there too ([`NurbsSurface::steps_apart`]).
//!   `A` is read two ways: from the mean of the partials and how far one is from it, and the same
//!   seen along the direction the whole net is thinnest along. So waves over a plane, whose
//!   partials seen along its normal hardly change, are settled in large cells.
//! - *The width.* A part whose image is thinner than the zone across some line covers no such disc
//!   seen from anywhere.
//!
//! Sheets that cross each other are not looked for here.
//!
//! **The search.** First the net's own steps, with no patch formed ([`super::steps`]): most nets
//! end there, pipe walls and other sweeps of circles among them. Then cells of the parameters,
//! from the spans left down by halves. Each is judged with the cells of its size round it, across
//! knots and halving lines, less those proved outside the trims: the four blocks of cells round its
//! corners each by the normals and the room. A block left is halved: along the parameter the normal
//! turns the more along while the sheet bends widely, else along the one that carries it farther
//! across its slab. Once a block lies in a slab thinner than the zone, or is thin, and its normals
//! are seen to turn over, slabs are laid about the turn, the larger cells round it are cut to them
//! and they are asked [`super::overlap`] ([`Search::about_the_turn`]).
//!
//! Where a cell's normal is seen to turn over in a bend closer than an eighth of the zone, its place
//! is looked at on its own at once ([`Search::probed`]). That only finds folds: one not found there
//! is left to the search.
//!
//! **What an answer says.** [`CurvedFold::Folds`] is a proof. [`CurvedFold::NotFound`] says that
//! the search ended and that nothing was left open: it is a search of the cells it made, not a
//! proof that no slab holds a fold. [`CurvedFold::Undecided`] is a cell the search could not
//! settle: the overlap neither proved nor excluded, a normal or a weight lost in rounding, or
//! more cells than [`MAX_CELLS`] past the spans, or work than [`MOST_WORK`] and [`LOOKS`] looks at
//! each span (never more than the caller's budget has left). A fold across the two ends of a closed
//! surface is not looked for.

use core::cell::OnceCell;
use std::collections::{BTreeMap, VecDeque};
use std::rc::Rc;

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::eft::less_product;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{acos, asin, cos, hypot, sin};
use scx_num::matrix::Matrix;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::cell::{Cell, components};
use super::local::Place;
use super::overlap::{Ask, Overlap, overlap};
use super::planar::{Piece, TrimSide, Turn, charge, form_work};
use super::regular::{MAX_REGULARITY_PATCHES, reduced_normal};
use super::steps::{ALIKE, NOTHING, Ways};
use crate::collapse::ROW_BLOCK;
use crate::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// The answer of [`NurbsSurface::curved_fold`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CurvedFold {
    /// An unclamped end, or a weight not positive: not asked.
    NotAsked,
    /// The search ended and found none (module docs).
    NotFound,
    /// The surface lies over itself within the zone: a point of each of two sheets of opposite
    /// orientation that cover one disc wider than the zone, about the images of the two.
    Folds([Point2; 2]),
    /// The search left a part unsettled.
    Undecided,
}

/// The most cells judged past the spans.
const MAX_CELLS: usize = MAX_REGULARITY_PATCHES;

/// The most work of one surface's search, past [`LOOKS`] looks at each of its spans: beyond it the
/// answer is [`CurvedFold::Undecided`]. A look costs what the forms of one cell do, by the net's
/// degrees and whether it has weights. The folds of the tests take up to 66,000 but for one, and of the 234 curved nets of SolidCraft's
/// replayed calls 233 end within 4,000 units and the last at 75,000.
const MOST_WORK: u64 = 100_000;

/// The looks at each span the limit leaves out: at itself and the parts of three halvings. A sweep's
/// net has a span or more for each stretch of its path, longer than wide: a long one is no harder.
// perf: a long sweep costs what its spans do, about 11,500 instructions a unit: 2,421 M for the skin of
// 1,320 spans (210,200 units), and 6,000 M at most, its limit. Five such, built and checked, went from
// 12,990 to 21,524 M.
const LOOKS: usize = 15;

/// The most pieces one slab's search examines past those it is given, and at the last asking: an
/// open slab is asked again on halves of its cells.
const SLAB_PIECES: [usize; 2] = [250, 1_500];

/// How often an open slab's cells are halved, and how much longer than the zone the image of one
/// stays: a smallest fold is then still whole in the cells round the one it touches.
const ASKED_AGAIN: usize = 6;
const LONGER: f64 = 16.0;

/// How often longer than wide the image of a cell asked of a slab is at most: a fold shows on any
/// stretch of its line as wide as it is, and a longer one costs as many more pieces.
const SLENDER: f64 = 4.0;

/// The cosine of the angle normals are seen to turn by where two sheets may lie over each other:
/// 100 degrees, below the 115 they do (module docs).
const TURNED: f64 = -0.173;

/// How many zones wide the cells asked about a turn are together, at least: a fold is wider than
/// one.
const REACH: f64 = 8.0;

/// The cosine of the half angle of a cone of normals that holds no fold: 57.4 degrees, 2e-3 below
/// `90 - atan(2 / pi)` (module docs), for what the net is moved by ([`MOVED`]).
const NARROW: f64 = 0.538_8;

/// How often larger than its rounding a normal must be to have a direction.
pub(super) const CLEAR: f64 = 1e3;

/// How often longer than its error a direction is at least: it is then off by under an eighth, and
/// by less than twice the quotient.
const HELD: f64 = 8.0;

/// The part of the zone the stored products of an end row may stand off the one point they are of
/// ([`NurbsSurface::ends_at_one_point`]): a tenth of what any side drawn to a point is moved by
/// ([`NOTHING`]).
const ROUNDED: f64 = 1e-7;

/// The parts of the zone control points are moved by, together, to make coefficients of the normal
/// that vanish 0. With `e` for it, the surface moved covers a disc wider than the zone as often,
/// less a rim that wide, in a slab that much thicker, and it may step by `2 e` zones between two
/// cells of a block, on lines no longer in the disc than a few of its radii. Each changes the mean
/// gradient of the module docs by a few `e`, and the angle of [`NARROW`] leaves 40.
const MOVED: f64 = 5e-5;

/// How often the slab is laid again about a turn, and the halvings that cut cells to it.
const LAID: usize = 4;
const CUTS: usize = 5;

/// The parts of the zone under which a piece partly in a slab is left out of it.
const SCRAP: f64 = 0.125;

/// How far inside a cell's sides its normals are read, as a share of it: a side may be a point.
const ASIDE: f64 = 1.0 / 32.0;

/// The halvings toward the place where the normal turns over, and the most such places looked at.
const TURN_HALVINGS: usize = 30;
const PROBES: usize = 32;

/// The most halvings for one slab.
const MAX_CUT: usize = 2_000;

/// The place of a cell: how often the spans are halved along each parameter, and its number
/// among all the cells so made.
type Key = ([u32; 2], [usize; 2]);

/// The places of the halves of the cell `key`.
fn halved(([lu, lv], [iu, iv]): Key, axis: ParamAxis) -> [Key; 2] {
    match axis {
        ParamAxis::U => [0, 1].map(|h| ([lu + 1, lv], [2 * iu + h, iv])),
        ParamAxis::V => [0, 1].map(|h| ([lu, lv + 1], [iu, 2 * iv + h])),
    }
}

/// Directions within an angle of an axis.
#[derive(Clone, Copy)]
pub(super) struct Cone {
    axis: Vec3,
    half: f64,
}

impl Cone {
    /// The directions whose cosine to `axis` is `cosine` or more, computed, `off` more each way.
    pub(super) fn within(axis: Vec3, cosine: f64, off: f64) -> Self {
        let half = acos(cosine.min(1.0)) + off + 1e-7;
        Self { axis, half }
    }
}

/// The cone of the values of a form with the coefficients `c`, each within `err` of its own,
/// `None` where one may point away from the others or have no direction.
fn cone(c: &(impl Iterator<Item = Vec3> + Clone), err: f64) -> Option<Cone> {
    // so short that a square is lost, or one is 0 or not finite: a length read from it, and each
    // cosine below, could be of another direction. A square lost beside a normal sum is less than
    // the sum's own rounding
    if !c.clone().all(|v| v.length_squared().is_normal()) {
        return None;
    }
    // however short otherwise: a normal is as long as its cell is wide times how long it is, and
    // `Vec3::normalized` has no direction for one under 1e-12
    let units = || c.clone().map(|v| v / v.length());
    let mean = units()
        .fold(Vec3::ZERO, |s, v| s + v)
        .normalized()?
        .as_vec();
    let about = |axis: Vec3| {
        let (mut least, mut cosine) = (f64::INFINITY, 1.0_f64);
        for v in c.clone() {
            let along = v.dot(axis);
            least = least.min(along);
            cosine = cosine.min(along / v.length());
        }
        // a value is a mean of the coefficients, so at least `least` along the axis, and the error
        // turns it by its share of that
        (least > HELD * err && least > 0.0 && cosine > 0.0)
            .then(|| Cone::within(axis, cosine, 2.0 * err / least))
    };
    let first = about(mean);
    if narrow(&[first]) {
        return first;
    }
    // the mean leans to where most of them are: midway between two far apart
    let farthest = |from: Vec3| {
        units().fold((f64::INFINITY, from), |a, v| {
            let along = v.dot(from);
            if along < a.0 { (along, v) } else { a }
        })
    };
    let a = farthest(mean).1;
    let b = farthest(a).1;
    let middle = (a + b).normalized().and_then(|m| about(m.as_vec()));
    narrower(first, middle)
}

/// The narrower of two cones that hold the same directions.
fn narrower(a: Option<Cone>, b: Option<Cone>) -> Option<Cone> {
    match (a, b) {
        (Some(a), Some(b)) => Some(if b.half < a.half { b } else { a }),
        (a, b) => a.or(b),
    }
}

/// The cone that holds each of `cones`: about the mean of their axes, or midway between the outer
/// sides of two far apart.
fn joined(cones: &[Cone]) -> Option<Cone> {
    let angle = |a: Vec3, b: Vec3| acos(a.dot(b).clamp(-1.0, 1.0));
    let about = |axis: Vec3| Cone {
        axis,
        half: cones
            .iter()
            .map(|c| angle(c.axis, axis) + c.half + 1e-7)
            .fold(0.0, f64::max),
    };
    let sum = cones.iter().fold(Vec3::ZERO, |s, c| s + c.axis);
    let first = about(sum.normalized()?.as_vec());
    if narrow_enough(first) {
        return Some(first);
    }
    let farthest = |from: Vec3| {
        let far = |c: &&Cone| angle(c.axis, from) + c.half;
        cones.iter().max_by(|a, b| far(a).total_cmp(&far(b)))
    };
    let a = farthest(first.axis)?;
    let b = farthest(a.axis)?;
    let between = angle(a.axis, b.axis);
    // from the one axis toward the other
    let turn = 0.5 * (between + b.half - a.half);
    let across = (b.axis - a.axis * a.axis.dot(b.axis)).normalized();
    let second = across
        .filter(|_| turn > 0.0 && turn < between)
        .and_then(|t| (a.axis * cos(turn) + t.as_vec() * sin(turn)).normalized())
        .map(|m| about(m.as_vec()));
    narrower(Some(first), second)
}

/// The cone of the cross products `u x v` of two cones' directions, each turned to the axes' side.
///
/// The direction of `u x V` lies as far from that of `U x V` as `u` and `U` are apart seen along
/// `V`: for `u` within `a` of `U`, which stands at `t` to `V`, that is `asin(sin a / sin t)` at
/// most. Then `v` for `V`, with `u` at `t - a` or more to it. In either order.
pub(super) fn crossed(a: Cone, b: Cone) -> Option<Cone> {
    let c = a.axis.cross(b.axis);
    let sine = c.length();
    let axis = c.normalized()?.as_vec();
    let t = asin(sine.min(1.0)) - 1e-7;
    let seen = |a: f64, t: f64| {
        let s = sin(a) / sin(t);
        (a < t && s < 1.0).then(|| asin(s))
    };
    let turned = |a: f64, b: f64| Some(seen(a, t)? + seen(b, t - a)?);
    let half = match (turned(a.half, b.half), turned(b.half, a.half)) {
        (Some(x), Some(y)) => x.min(y),
        (x, y) => x.or(y)?,
    };
    Some(Cone {
        axis,
        half: half + 1e-7,
    })
}

pub(super) fn narrow(cones: &[Option<Cone>]) -> bool {
    let all: Option<Vec<Cone>> = cones.iter().copied().collect();
    all.as_deref().and_then(joined).is_some_and(narrow_enough)
}

fn narrow_enough(c: Cone) -> bool {
    c.half < core::f64::consts::FRAC_PI_2 && cos(c.half) > NARROW
}

/// The coefficients of a form of vectors, and their error.
fn coefficients(f: &Bounded3) -> (Vec<Vec3>, f64) {
    let [x, y, z] = components(f);
    let c = x.f.coefficients().iter().zip(y.f.coefficients());
    let c = c.zip(z.f.coefficients());
    let c = c.map(|((x, y), z)| Vec3::new(*x, *y, *z)).collect();
    (c, (x.err + y.err + z.err) * (1.0 + gamma(4)))
}

/// The cones of a cell's two partials, by the steps of its net where its weights are none or
/// change along one parameter only, but for `spread` ([`super::steps`]); `None` for others.
fn ways(cell: &Cell, zone: f64) -> Option<[Cone; 2]> {
    let (points, err) = coefficients(&cell.p);
    let (du, dv) = cell.p.x.f.degrees();
    let cols = dv + 1;
    #[allow(clippy::cast_precision_loss)] // control points
    let nothing = NOTHING * zone / (du + dv + 2) as f64;
    let size = points.iter().map(|p| p.length()).fold(0.0, f64::max);
    // the weight each point is taken by along the parameter they change along, and the error that
    // leaves
    let (along, weights, more) = match &cell.w {
        None => (None, Vec::new(), 0.0),
        Some(w) => {
            let c = w.f.coefficients();
            let (least, most) = (w.f.min_coefficient(), w.f.max_coefficient());
            if least <= w.err {
                return None;
            }
            let spread = |of: &dyn Fn(usize) -> usize| {
                let off = c.iter().enumerate().map(|(k, w)| {
                    let first = c.get(of(k)).copied().unwrap_or(f64::NAN);
                    (w - first).abs()
                });
                off.fold(0.0, f64::max)
            };
            let (by_u, by_v) = (spread(&|k| k - k % cols), spread(&|k| k % cols));
            let (along, spread) = if by_u <= by_v {
                (ParamAxis::U, by_u)
            } else {
                (ParamAxis::V, by_v)
            };
            if spread > ALIKE * least {
                return None;
            }
            let ratio = most / least;
            let more = 16.0 * (spread + w.err) * size * most.max(1.0) * ratio * ratio;
            (Some(along), c.to_vec(), more)
        }
    };
    let mut both = [Ways::default(), Ways::default()];
    for (axis, by, ways) in [(ParamAxis::U, cols), (ParamAxis::V, 1)]
        .into_iter()
        .zip(&mut both)
        .map(|((axis, by), ways)| (axis, by, ways))
    {
        let ends = (0..points.len()).filter(|k| by == cols || k % cols != dv);
        for k in ends {
            let (Some(&a), Some(&b)) = (points.get(k), points.get(k + by)) else {
                continue;
            };
            let (d, e) = if along == Some(axis) {
                let (v, w) = (*weights.get(k)?, *weights.get(k + by)?);
                let most = v.max(w);
                (
                    b * v - a * w,
                    2.0 * most * err + gamma(4) * 2.0 * most * size,
                )
            } else {
                (b - a, 2.0 * err + gamma(2) * 2.0 * size)
            };
            ways.take(d, e + more, nothing);
        }
    }
    let [u, v] = &both;
    Some([
        super::steps::joined([u].into_iter())?,
        super::steps::joined([v].into_iter())?,
    ])
}

/// The cone of a cell's normals by the coefficients of the reduced normal.
///
/// With a side drawn to a point, the forms are taken about that point and the side's own values,
/// no longer than a rounding, as 0 ([`super::steps`], steps of no length): then `N'` and its
/// rounding are 0 on that side too, its row of coefficients is left out, and the others hold
/// every normal off the side. On a side that is one point as numbers they are 0 whatever the
/// forms' rounding ([`at_one_point`]).
///
/// Others may be 0 but for a small part of the zone ([`vanishing`]). Where the cone of all is not
/// narrow, or there is none, that of the others is read too, with what the net is moved by to
/// make them 0 counted, and the narrower taken: both hold every normal.
fn normals(cell: &Cell, zone: f64) -> Option<Cone> {
    let pole = drawn_to_a_point(cell, zone)
        .map(|(side, at)| (side, at, 0.0))
        .or_else(|| at_one_point(cell));
    let moved;
    let p = match pole {
        Some((side, at, off)) => {
            moved = about(cell, side, at, off)?;
            &moved
        }
        None => &cell.p,
    };
    let side = pole.map(|(side, ..)| side);
    let of = |p: &Bounded3, zeros: &[Zeros]| {
        let n = reduced_normal(p, told_weight(cell, zone))?;
        let (c, err) = coefficients(&n);
        let (du, dv) = n.x.f.degrees();
        let on = |k: &usize| {
            side.is_none_or(|s| from_side(*k, du, dv, s) > 0)
                && !zeros.iter().any(|z| z.has(*k, du, dv))
        };
        let held = (0..c.len()).filter(on);
        cone(&held.filter_map(|k| c.get(k).copied()), err)
    };
    let all = of(p, &[]);
    if narrow(&[all]) {
        return all;
    }
    let (zeros, off) = vanishing(p, cell, side, MOVED * zone);
    if zeros.is_empty() {
        return all;
    }
    let mut less = p.clone();
    for c in [&mut less.x, &mut less.y, &mut less.z] {
        c.err = (c.err + off) * (1.0 + gamma(2));
    }
    narrower(all, of(&less, &zeros))
}

/// The weight of a cell, `None` where it is one number but for so little that the surface with it
/// constant is nowhere [`NOTHING`] zones from the one asked ([`super::steps`], steps of no
/// length): the normal of the net alone has a much lower degree, and a narrower cone.
fn told_weight(cell: &Cell, zone: f64) -> Option<&Bounded> {
    let w = cell.w.as_ref()?;
    let least = cell.least_weight();
    let spread = w.f.max_coefficient() - w.f.min_coefficient() + 2.0 * w.err;
    let (points, err) = coefficients(&cell.p);
    let size = points.iter().map(|p| p.length()).fold(0.0, f64::max) + err;
    let alike = least > 0.0 && spread / least * (size / least) < NOTHING * zone;
    (!alike).then_some(w)
}

/// A side of a cell: across which parameter, and whether at its high end.
type Side = (ParamAxis, bool);

/// How many rows the coefficient `k` of a form of degrees `du` and `dv` is from a side.
fn from_side(k: usize, du: usize, dv: usize, (axis, high): Side) -> usize {
    let (i, last) = match axis {
        ParamAxis::U => (k / (dv + 1), du),
        ParamAxis::V => (k % (dv + 1), dv),
    };
    if high { last - i } else { i }
}

fn on_side(k: usize, du: usize, dv: usize, side: Side) -> bool {
    from_side(k, du, dv, side) == 0
}

/// Coefficients of the reduced normal that are 0: those of the row numbered `row` from `side`, all
/// or the one at the side `end`.
struct Zeros {
    side: Side,
    row: usize,
    end: Option<Side>,
}

impl Zeros {
    fn has(&self, k: usize, du: usize, dv: usize) -> bool {
        from_side(k, du, dv, self.side) == self.row
            && self.end.is_none_or(|e| on_side(k, du, dv, e))
    }
}

/// The coefficients of the reduced normal of `p` that are 0 once control points are moved by the
/// length returned together, under `most`, and that length, of `w P`.
///
/// - At a corner where the two sides leave along one line (a straight angle), `S_u x S_v` is 0,
///   and it is the corner's coefficient. Where one side stands still there, its first two control
///   points one, and its third is on the line of the other side, then about the corner, for that
///   side along `s`, `S = a d s^2 + b d t + ..` with one direction `d`, and `N` begins with `s^2`
///   and `t`: the next coefficient along it is 0 too. The straight walls of a hull of two circles
///   end so.
/// - With `side` drawn to a point, 0 here, `S = t a(s) + t^2 ..` about it, and `N = t (a x a') +
///   ..`: the row next to the side holds the coefficients of `a x a'`. All are 0 where that row of
///   control points lies on one line through the point (a corner in the middle of a straight side),
///   and an end's is where its first two do.
fn vanishing(p: &Bounded3, cell: &Cell, side: Option<Side>, most: f64) -> (Vec<Zeros>, f64) {
    let (points, _) = coefficients(p);
    let (du, dv) = p.x.f.degrees();
    let weights = cell.w.as_ref().map(|w| w.f.coefficients());
    let most = most * cell.least_weight();
    let at = |i: usize, j: usize| points.get(i * (dv + 1) + j).copied().unwrap_or(Vec3::ZERO);
    let weight = |i: usize, j: usize| {
        let w = weights.and_then(|w| w.get(i * (dv + 1) + j));
        w.copied().unwrap_or(1.0)
    };
    // the rounding of what is read here
    let heaviest = weights.map_or(1.0, |w| w.iter().copied().fold(0.0, f64::max));
    let size = points.iter().map(|p| p.length()).fold(0.0, f64::max);
    let slack = gamma(16) * size * heaviest / cell.least_weight();
    // how far the shorter of two is from the line of the other
    let apart = |a: Vec3, b: Vec3| {
        let longer = a.length().max(b.length());
        if longer > 0.0 {
            a.cross(b).length() / longer
        } else {
            0.0
        }
    };
    let (mut zeros, mut off) = (Vec::new(), 0.0);
    let mut take = |zero: Zeros, by: f64| {
        let by = by + slack;
        if off + by < most {
            off += by;
            zeros.push(zero);
        }
    };
    let ends = |axis: ParamAxis| [(axis, false), (axis, true)];
    // the place `i` rows from the side `a` and `j` from the side `b` across it
    let place = |a: Side, i: usize, b: Side, j: usize| {
        let of = |(axis, high): Side, i: usize| {
            let last = if axis == ParamAxis::U { du } else { dv };
            if high { last - i } else { i }
        };
        match a.0 {
            ParamAxis::U => (of(a, i), of(b, j)),
            ParamAxis::V => (of(b, j), of(a, i)),
        }
    };
    if let Some(side) = side {
        let across = match side.0 {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let n = if across == ParamAxis::U { du } else { dv };
        let row: Vec<Vec3> = (0..=n)
            .map(|j| place(side, 1, (across, false), j))
            .map(|(i, j)| at(i, j))
            .collect();
        let longest = row.iter().fold(
            Vec3::ZERO,
            |a, &b| if b.length() > a.length() { b } else { a },
        );
        let straight = row.iter().map(|&v| apart(longest, v)).fold(0.0, f64::max);
        let whole = Zeros {
            side,
            row: 1,
            end: None,
        };
        if straight < most {
            take(whole, straight);
        } else if let ([a, b, ..], [.., d, c]) = (&row[..], &row[..]) {
            for (end, by) in ends(across).into_iter().zip([apart(*a, *b), apart(*c, *d)]) {
                let end = Some(end);
                take(Zeros { side, row: 1, end }, by);
            }
        }
    }
    for u in ends(ParamAxis::U) {
        for v in ends(ParamAxis::V) {
            if side.is_some_and(|s| s == u || s == v) {
                continue;
            }
            let (i, j) = place(u, 0, v, 0);
            let step = |(k, l): (usize, usize)| {
                (at(k, l) * weight(i, j) - at(i, j) * weight(k, l)) / weight(i, j)
            };
            let by = apart(step(place(u, 1, v, 0)), step(place(u, 0, v, 1)));
            let end = Some(v);
            take(
                Zeros {
                    side: u,
                    row: 0,
                    end,
                },
                by,
            );
            for (along, end) in [(u, v), (v, u)] {
                if (if along.0 == ParamAxis::U { du } else { dv }) < 2 {
                    continue;
                }
                let [still, next] = [1, 2].map(|k| step(place(along, k, end, 0)));
                let by = still.length() + apart(next, step(place(along, 0, end, 1)));
                let zero = Zeros {
                    side: along,
                    row: 1,
                    end: Some(end),
                };
                take(zero, by);
            }
        }
    }
    (zeros, off * (1.0 + gamma(4)))
}

/// The side of a cell drawn to a point, and that point from the cell's base.
fn drawn_to_a_point(cell: &Cell, zone: f64) -> Option<((ParamAxis, bool), Vec3)> {
    let (points, err) = coefficients(&cell.p);
    let (du, dv) = cell.p.x.f.degrees();
    let w = cell.w.as_ref().map(|w| w.f.coefficients());
    let least = cell.least_weight();
    let at = |k: usize| {
        let w = w.and_then(|w| w.get(k)).copied().unwrap_or(1.0);
        points.get(k).map(|&p| p / w)
    };
    let mut sides = [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .flat_map(|a| [(a, false), (a, true)]);
    sides.find_map(|side| {
        let mut on = (0..points.len()).filter(|&k| on_side(k, du, dv, side));
        let first = at(on.next()?)?;
        on.all(|k| at(k).is_some_and(|p| (p - first).length() + err / least < NOTHING * zone))
            .then_some((side, first))
    })
}

/// The side of a cell that lies on an end of the net whose row is one point ([`Cell::one_point`],
/// row PF10695), that point from the cell's base, and how far it may be off along an axis.
///
/// What the forms' rounding makes of that side says nothing of the surface: the row is read off
/// the net. Where it is one point `Q` as numbers nothing is moved to make the side's values 0:
/// about `Q` they are `w (Q - Q)`, and the normals are the same about any point. Where it is the
/// rounded products of one `Q` it is moved by what they stand off it, under a tenth of what any side
/// is ([`ROUNDED`]). That and the rounding `Q` is known to are counted in the values off
/// the side ([`about`]).
fn at_one_point(cell: &Cell) -> Option<(Side, Vec3, f64)> {
    let (side, stands) = [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .zip(cell.one_point)
        .flat_map(|(axis, [low, high])| [((axis, false), low), ((axis, true), high)])
        .find_map(|(side, stands)| Some((side, stands?)))?;
    let (points, err) = coefficients(&cell.p);
    let (du, dv) = cell.p.x.f.degrees();
    let k = (0..points.len()).find(|&k| on_side(k, du, dv, side))?;
    let (w, we) = match &cell.w {
        Some(w) => (*w.f.coefficients().get(k)?, w.err),
        None => (1.0, 0.0),
    };
    let least = w - we;
    let at = *points.get(k)? / w;
    // `(p + e) / (w + f)` less `p / w`, and the division's rounding
    let off =
        (stands + (err + we * at.length()) / least + f64::EPSILON * at.length()) * (1.0 + gamma(8));
    (least > 0.0 && off.is_finite()).then_some((side, at, off))
}

/// The forms of a cell about `at`, which its `side` is drawn to, that side's values 0; those off
/// the side hold them about any point within `off` of `at` along each axis.
fn about(cell: &Cell, side: Side, at: Vec3, off: f64) -> Option<Bounded3> {
    let w = cell.w.as_ref();
    let most = w.map_or(1.0, |w| w.f.max_coefficient() + w.err);
    let of = |c: &Bounded, by: f64| {
        let (du, dv) = c.f.degrees();
        let mut lost = 0.0_f64;
        let moved = c.f.coefficients().iter().enumerate().map(|(k, &x)| {
            if on_side(k, du, dv, side) {
                return Some(0.0);
            }
            let w = match w {
                Some(w) => *w.f.coefficients().get(k)?,
                None => 1.0,
            };
            let (x, e) = less_product(x, by, w);
            lost = lost.max(e);
            Some(x)
        });
        let f = Bernstein2::new(du, dv, moved.collect::<Option<Vec<f64>>>()?).ok()?;
        let err = c.err
            + lost
            + w.map_or(0.0, |w| w.err) * by.abs()
            + (f64::EPSILON * by.abs() + off) * most;
        Some(Bounded {
            f,
            err: err * (1.0 + gamma(8)),
        })
    };
    let [x, y, z] = components(&cell.p);
    Some(Poly3::new(of(x, at.x)?, of(y, at.y)?, of(z, at.z)?))
}

fn each(a: Vec3, b: Vec3, f: fn(f64, f64) -> f64) -> Vec3 {
    Vec3::new(f(a.x, b.x), f(a.y, b.y), f(a.z, b.z))
}

/// The values a partial takes: a box, by its middle and half its diagonal.
#[derive(Clone, Copy)]
struct Values {
    lo: Vec3,
    hi: Vec3,
}

impl Values {
    fn of(points: impl Iterator<Item = Vec3>, err: f64) -> Self {
        let (mut lo, mut hi) = (Vec3::splat(f64::INFINITY), Vec3::splat(f64::NEG_INFINITY));
        for p in points {
            (lo, hi) = (each(lo, p, f64::min), each(hi, p, f64::max));
        }
        let e = Vec3::splat(err);
        Self {
            lo: lo - e,
            hi: hi + e,
        }
    }

    fn with(self, other: Self) -> Self {
        Self {
            lo: each(self.lo, other.lo, f64::min),
            hi: each(self.hi, other.hi, f64::max),
        }
    }

    fn middle(self) -> Vec3 {
        self.lo * 0.5 + self.hi * 0.5
    }

    fn radius(self) -> f64 {
        0.5 * (self.hi - self.lo).length()
    }

    fn most(self) -> f64 {
        self.middle().length() + self.radius()
    }
}

/// The partials over a cell, in the surface's own parameters, along the axes of the search's frame,
/// and bounds of the second ones: along u twice, along both, along v twice.
#[derive(Clone, Copy)]
struct Bends {
    partials: [Values; 2],
    second: [f64; 3],
}

impl Bends {
    fn of(cell: &Cell, frame: &[Vec3; 3]) -> Option<Self> {
        let [du, dv] = cell.extent();
        let [x, y, z] = *frame;
        // the frame is square to its rounding
        let seen = |c: Vec3| Vec3::new(c.dot(x), c.dot(y), c.dot(z));
        let turned = |c: &[Vec3]| gamma(16) * c.iter().map(|c| c.length()).fold(0.0, f64::max);
        let (pu, pv) = (cell.p.deriv_u(), cell.p.deriv_v());
        let longest = |f: &Bounded3| {
            let (c, err) = coefficients(f);
            c.iter().map(|c| c.length()).fold(0.0, f64::max) + err
        };
        let [puu, puv, pvv] = [pu.deriv_u(), pu.deriv_v(), pv.deriv_v()].map(|f| longest(&f));
        let Some(w) = &cell.w else {
            let partials = [(pu, du), (pv, dv)].map(|(f, d)| {
                let (c, err) = coefficients(&f);
                let err = err + turned(&c);
                Values::of(c.into_iter().map(|c| seen(c) / d), err / d)
            });
            let second = [puu / (du * du), puv / (du * dv), pvv / (dv * dv)];
            return Some(Self { partials, second });
        };
        let least = cell.least_weight();
        let (wu, wv) = (w.deriv_u(), w.deriv_v());
        let square = w.mul(w).ok()?;
        let partial = |f: &Bounded3, wd: &Bounded, d: f64| -> Option<Values> {
            let of = f.mul_each(w).ok()?.sub(&cell.p.mul_each(wd).ok()?).ok()?;
            let (c, err) = coefficients(&of);
            let over = square.f.coefficients();
            let most = c.iter().map(|c| c.length()).fold(0.0, f64::max);
            let low = square.f.min_coefficient() - square.err;
            if low.is_nan() || low <= 0.0 {
                return None;
            }
            // of forms of one degree, the quotient is a mean of the coefficients' own
            let err = (err + turned(&c) + most * square.err / low) / low;
            Some(Values::of(
                c.iter().zip(over).map(|(&c, w)| seen(c) / (*w * d)),
                err / d,
            ))
        };
        let partials = [partial(&pu, &wu, du)?, partial(&pv, &wv, dv)?];
        let most = |f: &Bounded| f.f.max_abs_coefficient() + f.err;
        let (wuu, wuv, wvv) = (
            most(&wu.deriv_u()),
            most(&wu.deriv_v()),
            most(&wv.deriv_v()),
        );
        let (wu, wv) = (most(&wu), most(&wv));
        let size = longest(&cell.p) / least;
        let [su, sv] = [partials[0].most() * du, partials[1].most() * dv];
        // of `P = w S`
        let second = [
            (puu + 2.0 * wu * su + wuu * size) / (least * du * du),
            (puv + wu * sv + wv * su + wuv * size) / (least * du * dv),
            (pvv + 2.0 * wv * sv + wvv * size) / (least * dv * dv),
        ];
        Some(Self { partials, second })
    }
}

/// What the partials say of a part (module docs, the room).
enum Room {
    /// Two of its points less than the zone apart have tangent planes less than a right angle
    /// apart.
    There,
    Not,
}

/// What rounding takes from the least stretch of two columns no longer than one: a few units in the
/// last place of one, each of the sums, products and roots of [`lesser`] and of the spreads.
const LOST: f64 = 1e-12;

/// The lesser singular value of two columns no longer than one, off by less than half of [`LOST`]:
/// `[p, q, d]` the squares of their lengths and their dot product, `area` that of the parallelogram
/// they span, which is the product of both singular values.
///
/// The greater one's square is `(p + q + r) / 2` with `r^2 = (p - q)^2 + (2 d)^2`: nothing cancels in
/// it but `p - q` and `d`, whose errors stay their own size in `r`. Under the root of
/// `(p + q)^2 - 4 area^2` they would grow to their square root: columns `(1, 0)` and `(1e-8, 1)` read
/// 1, and their lesser value is `1 - 5e-9`.
fn lesser([p, q, d]: [f64; 3], area: f64) -> f64 {
    let greater = (0.5 * (p + q + hypot(p - q, 2.0 * d))).sqrt();
    if greater > 0.0 { area / greater } else { 0.0 }
}

/// `jumps` bound how far each partial jumps across the lines between the cells.
fn room(bends: &[Option<Bends>], jumps: [f64; 2], zone: f64) -> Room {
    let all = bends.iter().copied().reduce(|a, b| {
        let (a, b) = (a?, b?);
        let [(u, x), (v, y)] = [
            (a.partials[0], b.partials[0]),
            (a.partials[1], b.partials[1]),
        ];
        let [p, q, r] = a.second;
        let [l, m, n] = b.second;
        Some(Bends {
            partials: [u.with(x), v.with(y)],
            second: [p.max(l), q.max(m), r.max(n)],
        })
    });
    let Some(Some(Bends {
        partials: [u, v],
        second: [uu, uv, vv],
    })) = all
    else {
        return Room::Not;
    };
    // the parameters are measured by how fast the image goes along them
    let (ku, kv) = (u.most(), v.most());
    let (a, b) = (u.middle() / ku, v.middle() / kv);
    let off = hypot(u.radius() / ku, v.radius() / kv);
    let middle = lesser(
        [a.length_squared(), b.length_squared(), a.dot(b)],
        a.cross(b).length(),
    );
    // and seen along the frame's last axis, from where a mean is stretched no more
    let flat = |v: Values| hypot(v.hi.x - v.lo.x, v.hi.y - v.lo.y) * 0.5;
    let ([ax, ay], [bx, by]) = ([a.x, a.y], [b.x, b.y]);
    let below = lesser(
        [ax * ax + ay * ay, bx * bx + by * by, ax * bx + ay * by],
        (ax * by - ay * bx).abs(),
    );
    let least = (middle - off).max(below - hypot(flat(u) / ku, flat(v) / kv)) - LOST;
    let (uu, uv, vv) = (uu / (ku * ku), uv / (ku * kv), vv / (kv * kv));
    let bent = (uu * uu + 2.0 * uv * uv + vv * vv).sqrt() * zone * (1.0 + 1e-9);
    let [ju, jv] = jumps;
    let jump = hypot(ju / ku, jv / kv) * (1.0 + 1e-9);
    if least > 0.0 && bent + jump * least < least * least {
        return Room::There;
    }
    Room::Not
}

/// A cell the search has made, and what has been asked of it.
struct Made {
    cell: Cell,
    ways: Option<[Cone; 2]>,
    normals: OnceCell<Option<Cone>>,
    bends: OnceCell<Option<Bends>>,
    bearing: OnceCell<Option<Bearing>>,
}

impl Made {
    fn new(cell: Cell, zone: f64) -> Self {
        Self {
            ways: ways(&cell, zone),
            cell,
            normals: OnceCell::new(),
            bends: OnceCell::new(),
            bearing: OnceCell::new(),
        }
    }

    fn normals(&self, zone: f64) -> Option<Cone> {
        *self.normals.get_or_init(|| normals(&self.cell, zone))
    }

    fn bends(&self, frame: &[Vec3; 3]) -> Option<Bends> {
        *self.bends.get_or_init(|| Bends::of(&self.cell, frame))
    }

    fn bearing(&self) -> Option<Bearing> {
        *self.bearing.get_or_init(|| Bearing::of(&self.cell))
    }
}

/// Whether the normals of `cells` lie in a cone that holds no fold: by the cones of their
/// partials.
fn narrow_by_ways(cells: &[&Rc<Made>]) -> bool {
    let of = |i: usize| -> Option<Cone> {
        let all: Option<Vec<Cone>> = cells
            .iter()
            .map(|c| c.ways.and_then(|w| w.get(i).copied()))
            .collect();
        joined(&all?)
    };
    let both = of(0).zip(of(1)).and_then(|(u, v)| crossed(u, v));
    narrow(&[both])
}

/// Whether the normals of `cells` lie in a cone that holds no fold; `products` is charged for each
/// reduced normal formed.
fn holds_none(
    cells: &[&Rc<Made>],
    zone: f64,
    products: usize,
    budget: &mut Budget,
) -> Result<bool> {
    if narrow_by_ways(cells) {
        return Ok(true);
    }
    let mut cones = Vec::with_capacity(cells.len());
    for c in cells {
        if c.normals.get().is_none() && told_weight(&c.cell, zone).is_some() {
            charge(budget, products)?;
        }
        cones.push(c.normals(zone));
    }
    Ok(narrow(&cones))
}

/// The cells numbered `held` of `round`.
fn cells<'a>(held: &[usize], round: &'a [(Key, Rc<Made>)]) -> Vec<&'a Rc<Made>> {
    held.iter()
        .filter_map(|&i| round.get(i).map(|c| &c.1))
        .collect()
}

/// The work of a cell's reduced normal past that of its forms: with weights it is a product of
/// products of them, which pass the rest of a cell's work from degree 4 on.
fn product_work(s: &NurbsSurface<3>) -> usize {
    let n = form_work(s);
    match s.weights() {
        Some(_) => (n * n / 16).saturating_sub(n),
        None => 0,
    }
}

/// Of two values, one for each parameter, that of the other than the one numbered `axis` first.
fn across([u, v]: [f64; 2], axis: usize) -> [f64; 2] {
    if axis == 0 { [v, u] } else { [u, v] }
}

/// How the normal turns over a cell, read at its middle and the middles of its sides (computed:
/// it only says how to go on).
#[derive(Clone, Copy)]
struct Bearing {
    /// The angle it turns by along each parameter.
    turns: [f64; 2],
    /// The least radius the sheet bends with between two of the places side by side.
    radius: f64,
    /// The normals at the places.
    normals: [Vec3; 5],
}

impl Bearing {
    fn of(cell: &Cell) -> Option<Self> {
        let slope = Slope::new(cell);
        let size = slope.size;
        let at = |s: f64, t: f64| slope.at(s, t);
        let m = at(0.5, 0.5);
        let mut radius = f64::INFINITY;
        let mut turns = [0.0; 2];
        let mut normals = [m.0.normalized()?.as_vec(); 5];
        let mut places = normals.iter_mut();
        for (axis, (turn, step)) in turns.iter_mut().zip(size).enumerate() {
            let ends = match axis {
                0 => [at(ASIDE, 0.5), at(1.0 - ASIDE, 0.5)],
                _ => [at(0.5, ASIDE), at(0.5, 1.0 - ASIDE)],
            };
            for (n, l) in ends {
                let (a, b) = (n.normalized()?, m.0.normalized()?);
                if let Some(p) = places.next() {
                    *p = a.as_vec();
                }
                *turn += acos(a.as_vec().dot(b.as_vec()).clamp(-1.0, 1.0));
                let ([l, _], [k, _]) = (across(l, axis), across(m.1, axis));
                let r = bend(n, m.0, (0.5 - ASIDE) * step, l.max(k));
                if r < radius {
                    radius = r;
                }
            }
        }
        Some(Self {
            turns,
            radius,
            normals,
        })
    }
}

/// The normal at a place of a cell, not scaled, and the lengths of the partials (computed).
struct Slope<'a> {
    cell: &'a Cell,
    partials: [Bounded3; 2],
    weights: Option<[Bounded; 2]>,
    size: [f64; 2],
}

impl<'a> Slope<'a> {
    fn new(cell: &'a Cell) -> Self {
        Self {
            cell,
            partials: [cell.p.deriv_u(), cell.p.deriv_v()],
            weights: cell.w.as_ref().map(|w| [w.deriv_u(), w.deriv_v()]),
            size: cell.extent(),
        }
    }

    fn at(&self, s: f64, t: f64) -> (Vec3, [f64; 2]) {
        let of = |f: &Bounded3| {
            let [x, y, z] = components(f).map(|c| c.f.eval(s, t));
            Vec3::new(x, y, z)
        };
        let [du, dv] = &self.partials;
        let (mut u, mut v) = (of(du), of(dv));
        if let (Some(w), Some([wu, wv])) = (&self.cell.w, &self.weights) {
            let over = 1.0 / w.f.eval(s, t);
            let p = of(&self.cell.p) * over;
            u = (u - p * wu.f.eval(s, t)) * over;
            v = (v - p * wv.f.eval(s, t)) * over;
        }
        let [u, v] = [u / self.size[0], v / self.size[1]];
        (u.cross(v), [u.length(), v.length()])
    }
}

/// The radius a sheet bends with where its normal goes from `a` to `b` over `step` of a parameter,
/// the other partial `other` long: the least one, at the least of the line from one to the other.
fn bend(a: Vec3, b: Vec3, step: f64, other: f64) -> f64 {
    let least = scx_num::line::distance_to_segment(Point3::ORIGIN, a.to_point(), b.to_point());
    least * least * step / ((b - a).length() * other)
}

impl Made {
    /// The place, in shares of the cell, where the normal turns over between two sides of it in
    /// a bend close enough for a fold, and the parameter it turns along.
    fn cell_turn(&self, zone: f64) -> Option<([f64; 2], ParamAxis)> {
        let slope = Slope::new(&self.cell);
        let (a, b) = (ASIDE, 1.0 - ASIDE);
        let ends = [[[a, 0.5], [b, 0.5]], [[0.5, a], [0.5, b]]];
        for (axis, [a, b]) in ends.into_iter().enumerate() {
            let (first, last) = (slope.at(a[0], a[1]).0, slope.at(b[0], b[1]).0);
            let along = first.dot(last);
            if along.is_nan() || along >= 0.0 {
                continue;
            }
            let (mut lo, mut hi) = (ASIDE, 1.0 - ASIDE);
            let by = if axis == 0 {
                ParamAxis::U
            } else {
                ParamAxis::V
            };
            let place = |x: f64| if axis == 0 { [x, 0.5] } else { [0.5, x] };
            let of = |x: f64| slope.at(place(x)[0], place(x)[1]);
            for _ in 0..TURN_HALVINGS {
                let m = 0.5 * (lo + hi);
                if of(m).0.dot(first) > of(m).0.dot(last) {
                    lo = m;
                } else {
                    hi = m;
                }
                let ((a, l), (b, _)) = (of(lo), of(hi));
                let step = (hi - lo) * slope.size.get(axis)?;
                // seen to bend step by step
                if a.dot(b) > 0.0 {
                    let [l, _] = across(l, axis);
                    return (bend(a, b, step, l) < 0.125 * zone).then(|| (place(m), by));
                }
            }
            return Some((place(lo), by));
        }
        None
    }
}

/// The unit vector midway between the mean normal of the `cells` that face along `n` and the
/// reverse of that of the others (computed).
fn between(cells: &[Cell], n: Vec3) -> Option<Vec3> {
    let mut sheets = [Vec3::ZERO; 2];
    for c in cells {
        let at = |s: f64, t: f64| c.image(s, t, c.base).0;
        let area = (at(1.0, 0.5) - at(0.0, 0.5)).cross(at(0.5, 1.0) - at(0.5, 0.0));
        let [along, others] = &mut sheets;
        let sheet = if area.dot(n) > 0.0 { along } else { others };
        *sheet += area;
    }
    let [a, b] = sheets.map(Vec3::normalized);
    Some((a?.as_vec() - b?.as_vec()).normalized()?.as_vec())
}

/// The unit vector midway between the normal and the reverse of another, the two of `cells` that
/// look the most against each other.
fn against(cells: &[Rc<Made>]) -> Option<Vec3> {
    let (_, n) = opposed(cells.iter().map(|c| &**c))?;
    Some(n.normalized()?.as_vec())
}

/// The least cosine between two normals of `cells`, and the difference of the two.
fn opposed<'a>(cells: impl Iterator<Item = &'a Made>) -> Option<(f64, Vec3)> {
    let all: Vec<Vec3> = cells
        .filter_map(Made::bearing)
        .flat_map(|b| b.normals)
        .collect();
    let mut found = (f64::INFINITY, Vec3::ZERO);
    for (i, a) in all.iter().enumerate() {
        for b in all.iter().skip(i + 1) {
            let along = a.dot(*b);
            if along < found.0 {
                found = (along, *a - *b);
            }
        }
    }
    found.0.is_finite().then_some(found)
}

/// The parameter to halve the cells of `round` along, whose image is thinnest across `n`. Two
/// sides of a bend of radius `r` are the zone apart `zone^2 / 8 r` beside it, so nothing of them
/// lies over the other within the zone as wide as that where `r` is past an eighth of it.
/// There the cells are to resolve the bend: the parameter the normal turns the more along. In a
/// closer one they are to lie in the slab: the one that carries them the farther across it.
fn halving(round: &[(Key, Rc<Made>)], n: Vec3, zone: f64) -> ParamAxis {
    let longer = |[u, v]: [f64; 2]| if u >= v { ParamAxis::U } else { ParamAxis::V };
    let most = |of: &mut dyn Iterator<Item = [f64; 2]>| {
        longer(of.fold([0.0_f64; 2], |a, b| [a[0].max(b[0]), a[1].max(b[1])]))
    };
    let bearings: Option<Vec<Bearing>> = round.iter().map(|c| c.1.bearing()).collect();
    match bearings {
        Some(all) if all.iter().all(|b| b.radius > 0.25 * zone) => {
            most(&mut all.iter().map(|b| b.turns))
        }
        _ => most(&mut round.iter().map(|c| climbs(&c.1.cell, n))),
    }
}

/// The images of some cells' control points from one point, with the error of each.
struct Cloud {
    points: Vec<Vec3>,
    err: f64,
}

impl Cloud {
    fn of<'a>(cells: impl Iterator<Item = &'a Cell>, from: Point3) -> Self {
        let (mut points, mut err) = (Vec::new(), 0.0_f64);
        for cell in cells {
            let (c, _) = coefficients(&cell.p);
            let w = cell.w.as_ref().map(|w| w.f.coefficients());
            for (i, &p) in c.iter().enumerate() {
                let w = w.and_then(|w| w.get(i)).copied().unwrap_or(1.0);
                points.push(cell.base - from + p / w);
            }
            let (_, e) = cell.placed(Vec3::ZERO, 8, from);
            let far = (cell.base - from).length();
            err = err.max(e + gamma(4) * far);
        }
        Self { points, err }
    }

    /// The directions the points spread along, the least first (computed).
    fn axes(&self) -> Option<[Vec3; 3]> {
        #[allow(clippy::cast_precision_loss)] // points
        let mean = self.points.iter().fold(Vec3::ZERO, |s, &p| s + p) / self.points.len() as f64;
        let mut m = Matrix::try_new(3, 3).ok()?;
        for (i, a) in [Vec3::X, Vec3::Y, Vec3::Z].into_iter().enumerate() {
            for (j, b) in [Vec3::X, Vec3::Y, Vec3::Z].into_iter().enumerate() {
                let sum = self
                    .points
                    .iter()
                    .map(|&p| (p - mean).dot(a) * (p - mean).dot(b))
                    .sum();
                m.set_at(i, j, sum).ok()?;
            }
        }
        let (_, axes) = m.compute_3x3_eigen_vectors().ok()?;
        let [x, y, z] = axes.map(|a| a.normalized().map(UnitVec3::as_vec));
        Some([x?, y?, z?])
    }

    /// The least and the greatest along `n`, unit, rounding counted.
    fn along(&self, n: Vec3) -> (f64, f64) {
        let of = self.points.iter().map(|p| p.dot(n));
        let (lo, hi) = of.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            (lo.min(x), hi.max(x))
        });
        let size = self.points.iter().map(|p| p.length()).fold(0.0, f64::max);
        let slack = self.err + gamma(8) * size;
        (lo - slack, hi + slack)
    }

    /// Whether the points lie within half `zone` of a line along `t`: seen from anywhere the
    /// image is narrower than the zone across it.
    fn thin(&self, t: Vec3, zone: f64) -> bool {
        let Some(&first) = self.points.first() else {
            return true;
        };
        let across = |p: Vec3| p - t * p.dot(t);
        let (mut lo, mut hi) = (across(first), across(first));
        for &p in &self.points {
            let p = across(p);
            lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        let middle = lo * 0.5 + hi * 0.5;
        let size = self.points.iter().map(|p| p.length()).fold(0.0, f64::max);
        let far = self
            .points
            .iter()
            .map(|&p| (across(p) - middle).length())
            .fold(0.0, f64::max);
        2.0 * (far + self.err + gamma(16) * size) < zone
    }
}

/// How far a cell's image goes along `n` with each parameter, about: the longest line of its
/// control points.
fn climbs(cell: &Cell, n: Vec3) -> [f64; 2] {
    let (c, _) = coefficients(&cell.p);
    let w = cell.w.as_ref().map(|w| w.f.coefficients());
    let (du, dv) = cell.p.x.f.degrees();
    let at = |i: usize, j: usize| {
        let k = i * (dv + 1) + j;
        let w = w.and_then(|w| w.get(k)).copied().unwrap_or(1.0);
        c.get(k).map_or(0.0, |p| p.dot(n) / w)
    };
    let span = |of: &dyn Fn(usize) -> f64, degree: usize| {
        let (lo, hi) = (0..=degree)
            .map(of)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            });
        hi - lo
    };
    [
        (0..=dv)
            .map(|j| span(&|i| at(i, j), du))
            .fold(0.0, f64::max),
        (0..=du)
            .map(|i| span(&|j| at(i, j), dv))
            .fold(0.0, f64::max),
    ]
}

/// What a cell's slab says.
enum Said {
    Folds([Point2; 2]),
    /// One orientation is shallow in the slab, and both are there or not.
    Shallow {
        both: bool,
    },
    Open,
}

struct Search<'a> {
    surface: &'a NurbsSurface<3>,
    places: Vec<Place>,
    /// The spans along each parameter.
    spans: [usize; 2],
    zone: f64,
    stop: &'a Stop,
    /// The spans that start at a knot of full multiplicity, along each parameter, and how far the
    /// partial along it jumps there at most.
    creases: [Vec<(usize, f64)>; 2],
    /// Three directions square to one another, the last the one the net is thinnest along.
    frame: [Vec3; 3],
    /// [`NurbsSurface::ends_at_one_point`], read as the search starts.
    one_point: [[Option<f64>; 2]; 2],
    made: BTreeMap<Key, Option<Rc<Made>>>,
    sides: BTreeMap<Key, TrimSide>,
    /// The turns looked at on their own.
    probed: Vec<Vec3>,
}

impl Search<'_> {
    /// The cell `key`, made from the one it is half of; `None` where rounding leaves none.
    fn cell(&mut self, key: Key, budget: &mut Budget) -> Result<Option<Rc<Made>>> {
        if let Some(c) = self.made.get(&key) {
            return Ok(c.clone());
        }
        charge(budget, form_work(self.surface))?;
        let ([lu, lv], [iu, iv]) = key;
        let made = if lu == 0 && lv == 0 {
            let [_, nv] = self.spans;
            match self.places.get(iu * nv + iv) {
                Some(&place) => {
                    let mut cell = Cell::new(self.surface.local_patch_at(place)?);
                    let [[u0, u1], [v0, v1]] = self.one_point;
                    cell.one_point = [
                        [
                            u0.filter(|_| iu == 0),
                            u1.filter(|_| iu + 1 == self.spans[0]),
                        ],
                        [v0.filter(|_| iv == 0), v1.filter(|_| iv + 1 == nv)],
                    ];
                    Some(cell)
                }
                None => None,
            }
        } else {
            let along_u = (lu > 0).then(|| ([lu - 1, lv], [iu / 2, iv]));
            let along_v = (lv > 0).then(|| ([lu, lv - 1], [iu, iv / 2]));
            let known = |k: &Option<Key>| k.is_some_and(|k| self.made.contains_key(&k));
            let by_u = known(&along_u) || (!known(&along_v) && lu >= lv);
            let (whole, axis, i) = match (along_u, along_v) {
                (Some(u), v) if by_u || v.is_none() => (u, ParamAxis::U, iu),
                (_, Some(v)) => (v, ParamAxis::V, iv),
                (_, None) => return Ok(None),
            };
            self.cell(whole, budget)?.and_then(|c| {
                let [low, high] = c.cell.halves(axis)?;
                Some(if i % 2 == 0 { low } else { high })
            })
        };
        let made = made.map(|cell| Rc::new(Made::new(cell, self.zone)));
        self.made.insert(key, made.clone());
        Ok(made)
    }

    /// The cells of the size of `key` round it, itself first.
    fn round(&self, key: Key) -> Vec<Key> {
        let (level @ [lu, lv], [iu, iv]) = key;
        let [nu, nv] = self.spans;
        let near = |i: usize, n: usize| {
            [Some(i), i.checked_sub(1), Some(i + 1).filter(|&k| k < n)]
                .into_iter()
                .flatten()
        };
        near(iu, nu << lu)
            .flat_map(|u| near(iv, nv << lv).map(move |v| (level, [u, v])))
            .collect()
    }

    /// How far the partials jump at most between the cells of a block round the vertex at the
    /// lines `at`: at the end of a span whose partials need not be continuous there.
    fn jumps(&self, [lu, lv]: [u32; 2], [u, v]: [usize; 2]) -> [f64; 2] {
        let [us, vs] = &self.creases;
        [(lu, u, us), (lv, v, vs)].map(|(l, line, creases)| {
            let on = |&&(span, _): &&(usize, f64)| line % (1 << l) == 0 && span == line >> l;
            creases.iter().find(on).map_or(0.0, |&(_, jump)| jump)
        })
    }

    /// Whether the cell is proved outside the trims, or inside.
    fn side(
        &mut self,
        key: Key,
        cell: &Cell,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
    ) -> TrimSide {
        *self
            .sides
            .entry(key)
            .or_insert_with(|| cell.around(cell.at).map_or(TrimSide::Near, side))
    }

    /// The cells whose images lie in the slab, asked whether they lie over themselves.
    fn asked(
        &self,
        cells: Vec<Cell>,
        n: Vec3,
        pieces: usize,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        budget: &mut Budget,
    ) -> Result<Said> {
        charge(budget, cells.len() * form_work(self.surface))?;
        let given: Option<Vec<Piece>> = cells.into_iter().map(|c| Piece::new(c, n)).collect();
        let Some(given) = given else {
            return Ok(Said::Open);
        };
        let both = [Turn::Along, Turn::Against]
            .iter()
            .all(|&t| given.iter().any(|p| p.may_hold(t)));
        if !both {
            return Ok(Said::Shallow { both });
        }
        let ask = Ask {
            n,
            zone: self.zone,
            stop: self.stop,
            pieces,
            beside: true,
        };
        Ok(match overlap(given, &ask, side, budget)? {
            Overlap::Shallow | Overlap::Beside => Said::Shallow { both },
            Overlap::Folds(at) => Said::Folds(at),
            Overlap::Open => Said::Open,
        })
    }

    /// The parts of `cells` in the slab `half` each way from `middle` along `n` (from `from`), near
    /// the box `near`: cut by halves where one is partly in it or longer than the box, and what is
    /// partly in it and a small part of the zone left out. `None` for too many.
    fn cut(
        &self,
        cells: &[Rc<Made>],
        n: Vec3,
        from: Point3,
        [middle, half]: [f64; 2],
        near: &[(f64, f64); 3],
        budget: &mut Budget,
    ) -> Result<Option<Vec<Cell>>> {
        let wide = near.iter().map(|(lo, hi)| hi - lo).fold(0.0, f64::max);
        let mut open: Vec<Cell> = cells.iter().map(|c| c.cell.clone()).collect();
        let mut out = Vec::new();
        let mut made = 0;
        while let Some(cell) = open.pop() {
            charge(budget, 1)?;
            let mut each = cell.extents().into_iter().zip(near);
            if !each.all(|(a, b)| a.0 <= b.1 && b.0 <= a.1) {
                continue;
            }
            let (lo, hi) = Cloud::of([&cell].into_iter(), from).along(n);
            if hi < middle - half || lo > middle + half {
                continue;
            }
            let [lu, lv] = cell.lengths();
            let axis = if lo > middle - half && hi < middle + half {
                if lu.max(lv) <= wide {
                    out.push(cell);
                    continue;
                }
                if lu >= lv { ParamAxis::U } else { ParamAxis::V }
            } else {
                if lu.max(lv) < (SCRAP * self.zone).max(wide / 32.0) {
                    continue;
                }
                let [u, v] = climbs(&cell, n);
                if u >= v { ParamAxis::U } else { ParamAxis::V }
            };
            made += 1;
            if made > MAX_CUT {
                return Ok(None);
            }
            charge(budget, form_work(self.surface) / 2)?;
            open.extend(cell.halves(axis).into_iter().flatten());
        }
        Ok(Some(out))
    }

    /// The cells round `key`, of its size or longer across the turn, less those outside the trims:
    /// until their image is [`REACH`] zones wide seen from everywhere.
    fn reaching(
        &mut self,
        key: Key,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        budget: &mut Budget,
    ) -> Result<Vec<Rc<Made>>> {
        let ([mut lu, mut lv], [mut iu, mut iv]) = key;
        loop {
            let mut round = Vec::new();
            for k in self.round(([lu, lv], [iu, iv])) {
                if let Some(c) = self.cell(k, budget)?
                    && self.side(k, &c.cell, side) != TrimSide::Outside
                {
                    round.push(c);
                }
            }
            let Some(from) = round.first().map(|c| c.cell.base) else {
                return Ok(round);
            };
            charge(budget, round.len())?;
            let cloud = Cloud::of(round.iter().map(|c| &c.cell), from);
            let wide = cloud
                .axes()
                .is_none_or(|[_, _, t]| !cloud.thin(t, REACH * self.zone));
            if wide || lu == 0 && lv == 0 {
                return Ok(round);
            }
            let turns = round.iter().filter_map(|c| c.bearing());
            let [u, v] = turns.fold([0.0_f64; 2], |a, b| {
                [a[0].max(b.turns[0]), a[1].max(b.turns[1])]
            });
            if lv == 0 || lu > 0 && u >= v {
                (lu, iu) = (lu - 1, iu / 2);
            } else {
                (lv, iv) = (lv - 1, iv / 2);
            }
        }
    }

    /// Whether the sheet folds about the turn in `key`'s cells `own`: slabs are laid there and the
    /// larger cells round it cut to them, the first across the two normals that look the most
    /// against each other, the next as the parts cut lie (module docs).
    fn about_the_turn(
        &mut self,
        key: Key,
        own: &[(Key, Rc<Made>)],
        pieces: usize,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        budget: &mut Budget,
    ) -> Result<Said> {
        let round = self.reaching(key, side, budget)?;
        let near = own.iter().map(|c| c.1.cell.extents()).reduce(|a, b| {
            let mut out = a;
            for (o, b) in out.iter_mut().zip(b) {
                *o = (o.0.min(b.0), o.1.max(b.1));
            }
            out
        });
        // a fold is as wide as the zone beside its turn, so it is found within a few of it
        let more = REACH * self.zone;
        let near = near
            .unwrap_or_default()
            .map(|(lo, hi)| (lo - more, hi + more));
        let own: Vec<Cell> = own.iter().map(|c| c.1.cell.clone()).collect();
        self.laid(&round, &own, &near, pieces, side, budget)
    }

    /// The turn of the cell `key` ([`Made::cell_turn`]), and whether it is proved outside the trims.
    fn turn(
        &mut self,
        key: Key,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        budget: &mut Budget,
    ) -> Result<Option<([f64; 2], ParamAxis, bool)>> {
        let Some(c) = self.cell(key, budget)? else {
            return Ok(None);
        };
        charge(budget, 16)?;
        Ok(c.cell_turn(self.zone).map(|(at, axis)| {
            let [low, high] = [-1e-3, 1e-3].map(|by| c.cell.parameters(at[0] + by, at[1] + by));
            let out = Extent2d::from_bounds(low.x, low.y, high.x, high.y)
                .is_some_and(|b| side(b) == TrimSide::Outside);
            (at, axis, out)
        }))
    }

    /// Whether the sheet folds about the one place `at` of the cell `key` where the normal turns over
    /// between the middles of two sides of it, in a bend closer than two sides of a sheet may lie
    /// over each other in. It finds a fold in few pieces and settles nothing else.
    // perf: a look ahead, and so a place asked twice: the cells of a turn that is no fold are asked
    // by the search again in their order. At most [`PROBES`] places of a surface, charged as the
    // rest; without it five of the nine folds of the tests are not reached within [`MOST_WORK`].
    fn probed(
        &mut self,
        key: Key,
        at: [f64; 2],
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        budget: &mut Budget,
    ) -> Result<Option<[Point2; 2]>> {
        let Some(c) = self.cell(key, budget)? else {
            return Ok(None);
        };
        let turn = c.cell.image(at[0], at[1], Point3::ORIGIN).0;
        // not again where one was looked at
        if self.probed.iter().any(|p| (*p - turn).length() < self.zone) {
            return Ok(None);
        }
        self.probed.push(turn);
        let round = self.reaching(key, side, budget)?;
        let more = REACH * self.zone;
        let near = [turn.x, turn.y, turn.z].map(|x| (x - more, x + more));
        // the parts of it there are the turn's own
        let free = [0.0, f64::INFINITY];
        let Some(own) = self.cut(&round, Vec3::X, c.cell.base, free, &near, budget)? else {
            return Ok(None);
        };
        let round: Vec<Rc<Made>> = own
            .iter()
            .map(|c| Rc::new(Made::new(c.clone(), self.zone)))
            .collect();
        let small = (0.25 * self.zone, turn);
        let own = own
            .into_iter()
            .filter(|c| {
                let mut each = c
                    .extents()
                    .into_iter()
                    .zip([small.1.x, small.1.y, small.1.z]);
                each.all(|(a, x)| a.0 <= x + small.0 && x - small.0 <= a.1)
            })
            .collect::<Vec<_>>();
        let [few, _] = SLAB_PIECES;
        let said = self.laid(&round, &own, &near, few, side, budget)?;
        Ok(match said {
            Said::Folds(at) => Some(at),
            Said::Shallow { .. } | Said::Open => None,
        })
    }

    /// Whether the parts of `round` near the box `near` lie over themselves in slabs laid about the
    /// turn in `own`.
    fn laid(
        &self,
        round: &[Rc<Made>],
        own: &[Cell],
        near: &[(f64, f64); 3],
        pieces: usize,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        budget: &mut Budget,
    ) -> Result<Said> {
        let Some(from) = own.first().map(|c| c.base) else {
            return Ok(Said::Open);
        };
        let Some(mut n) = against(round) else {
            return Ok(Said::Open);
        };
        let half = 0.5 * self.zone * (1.0 - 1e-3);
        let mut both = false;
        for _ in 0..LAID {
            // the turn is where the cells of both orientations are
            let mut turn = Vec::new();
            for c in own {
                if let Some(p) = Piece::new(c.clone(), n) {
                    let mut parts = vec![p];
                    for _ in 0..2 * CUTS {
                        charge(budget, parts.len())?;
                        parts = parts
                            .into_iter()
                            .filter(|p| p.may_hold(Turn::Along) && p.may_hold(Turn::Against))
                            .flat_map(|p| {
                                let [u, v] = p.varies();
                                let axis = if u >= v { ParamAxis::U } else { ParamAxis::V };
                                p.halves(axis).into_iter().flatten()
                            })
                            .take(256)
                            .collect();
                    }
                    turn.extend(parts.into_iter().map(|p| p.cell));
                }
            }
            let (lo, hi) = if turn.is_empty() {
                Cloud::of(own.iter(), from).along(n)
            } else {
                Cloud::of(turn.iter(), from).along(n)
            };
            let slab = [0.5 * (lo + hi), half];
            let Some(cells) = self.cut(round, n, from, slab, near, budget)? else {
                return Ok(Said::Open);
            };
            let next = between(&cells, n);
            match self.asked(cells, n, pieces, side, budget)? {
                Said::Shallow { both: b } => both |= b,
                said => return Ok(said),
            }
            match next {
                Some(m) if m.cross(n).length() > 1e-6 => n = m,
                _ => break,
            }
        }
        Ok(Said::Shallow { both })
    }

    fn run(
        &mut self,
        first: Option<Vec<[usize; 2]>>,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        budget: &mut Budget,
    ) -> Result<CurvedFold> {
        self.one_point = self
            .surface
            .ends_at_one_point(self.zone, self.stop, budget)?;
        let [nu, nv] = self.spans;
        // the largest cells first: a wide fold is found in few
        let all = || (0..nu).flat_map(|u| (0..nv).map(move |v| [u, v])).collect();
        let first: Vec<[usize; 2]> = first.unwrap_or_else(all);
        let mut open: VecDeque<(Key, usize)> =
            first.into_iter().map(|at| (([0, 0], at), 0)).collect();
        let limit = open.len() + MAX_CELLS;
        let (mut judged, mut unsettled) = (0, false);
        while let Some((key, again)) = open.pop_front() {
            self.stop.check().map_err(NurbsSurfaceError::Stopped)?;
            judged += 1;
            if judged > limit {
                return Ok(CurvedFold::Undecided);
            }
            let mut round = Vec::new();
            let mut lost = false;
            for k in self.round(key) {
                match self.cell(k, budget)? {
                    Some(c) => round.push((k, c)),
                    None => lost = true,
                }
            }
            if lost {
                unsettled = true;
                continue;
            }
            // the four blocks round the cell's corners, less those that hold no fold
            let ([lu, lv], [iu, iv]) = key;
            let corners = [[iu, iv], [iu + 1, iv], [iu, iv + 1], [iu + 1, iv + 1]];
            let blocks: Vec<[usize; 2]> = corners.to_vec();
            let of = |[u, v]: [usize; 2], round: &[(Key, Rc<Made>)]| -> Vec<usize> {
                let at = |(_, (k, _)): &(usize, &(Key, Rc<Made>))| {
                    let (_, [i, j]) = *k;
                    (i == u || i + 1 == u) && (j == v || j + 1 == v)
                };
                let held = round.iter().enumerate().filter(at);
                held.map(|(i, _)| i).collect()
            };
            let zone = self.zone;
            charge(budget, round.len())?;
            let products = product_work(self.surface);
            let mut left = Vec::with_capacity(blocks.len());
            for b in blocks {
                let held = of(b, &round);
                if !holds_none(&cells(&held, &round), zone, products, budget)? {
                    left.push(b);
                }
            }
            let mut blocks = left;
            if blocks.is_empty() {
                continue;
            }
            blocks.retain(|&b| {
                let held = of(b, &round);
                let bends: Vec<Option<Bends>> = cells(&held, &round)
                    .iter()
                    .map(|c| c.bends(&self.frame))
                    .collect();
                !matches!(room(&bends, self.jumps([lu, lv], b), zone), Room::There)
            });
            if blocks.is_empty() {
                continue;
            }
            let before = round.len();
            let mut here = true;
            round.retain(|(k, c)| {
                let out = here && self.side(*k, &c.cell, side) == TrimSide::Outside;
                // the cell itself is the first: with it out, nothing of it is asked
                here &= !(out && *k == key);
                !out
            });
            if !here {
                continue;
            }
            if round.len() < before {
                let mut left = Vec::with_capacity(blocks.len());
                for b in blocks {
                    let held = of(b, &round);
                    if !holds_none(&cells(&held, &round), zone, products, budget)? {
                        left.push(b);
                    }
                }
                blocks = left;
                if blocks.is_empty() {
                    continue;
                }
            }
            // of the blocks left
            let mut held = vec![false; round.len()];
            for &b in &blocks {
                for i in of(b, &round) {
                    if let Some(h) = held.get_mut(i) {
                        *h = true;
                    }
                }
            }
            let mut held = held.into_iter();
            round.retain(|_| held.next().unwrap_or(false));
            let Some(from) = round.first().map(|c| c.1.cell.base) else {
                continue;
            };
            let cloud = Cloud::of(round.iter().map(|c| &c.1.cell), from);
            let Some([n, _, t]) = cloud.axes() else {
                unsettled = true;
                continue;
            };
            let (lo, hi) = cloud.along(n);
            let thin = cloud.thin(t, self.zone);
            let long = round.first().map_or([0.0; 2], |c| c.1.cell.lengths());
            // seen to turn by less than two sheets over each other do: smaller cells are narrow
            let turns = long[0].max(long[1]) < SCRAP * self.zone
                || round.iter().any(|c| c.1.bearing().is_none())
                || opposed(round.iter().map(|c| &*c.1)).is_none_or(|(cosine, _)| cosine < TURNED);
            if turns && (thin || (hi - lo) * (1.0 + gamma(8)) < self.zone) {
                let axis = if long[0] >= long[1] {
                    ParamAxis::U
                } else {
                    ParamAxis::V
                };
                let (most, least) = (long[0].max(long[1]), long[0].min(long[1]));
                if most > SLENDER * least && most > LONGER * self.zone {
                    open.extend(halved(key, axis).map(|k| (k, again)));
                    continue;
                }
                let last = again == ASKED_AGAIN || most < LONGER * self.zone;
                let [few, most] = SLAB_PIECES;
                let pieces = if last { most } else { few };
                let said = self.about_the_turn(key, &round, pieces, side, budget)?;
                match said {
                    Said::Folds(at) => return Ok(CurvedFold::Folds(at)),
                    Said::Shallow { .. } => {}
                    Said::Open if last => {
                        unsettled = true;
                    }
                    Said::Open => open.extend(halved(key, axis).map(|k| (k, again + 1))),
                }
                continue;
            }
            let mut axis = halving(&round, n, self.zone);
            for (k, c) in &round {
                if c.bearing().is_none_or(|b| b.radius >= 0.25 * self.zone) {
                    continue;
                }
                let Some((at, across, out)) = self.turn(*k, side, budget)? else {
                    continue;
                };
                // a turn outside the trims, as the tip of a wall that narrows past its end, is cut
                // off, from the cells beside its own too, as they are judged with it
                if out {
                    axis = across;
                    break;
                }
                if *k == key
                    && self.probed.len() < PROBES
                    && let Some(at) = self.probed(key, at, side, budget)?
                {
                    return Ok(CurvedFold::Folds(at));
                }
            }
            let [lu, lv] = key.0;
            if lu + lv > 2 * DEEPEST {
                unsettled = true;
                continue;
            }
            open.extend(halved(key, axis).map(|k| (k, again)));
        }
        Ok(if unsettled {
            CurvedFold::Undecided
        } else {
            CurvedFold::NotFound
        })
    }
}

/// The most halvings along the two parameters together, half of them.
const DEEPEST: u32 = 40;

type JumpScale = (Vec3, f64, f64, f64);

impl NurbsSurface<3> {
    /// Three directions square to one another, the last the one the control points are thinnest
    /// along (computed: any would do).
    fn frame(&self) -> [Vec3; 3] {
        let points = self.points().points();
        let at = |p: &[f64; 3]| Vec3::from_array(*p);
        let from = points.first().map_or(Vec3::ZERO, at);
        let cloud = Cloud {
            points: points.iter().map(|p| at(p) - from).collect(),
            err: 0.0,
        };
        let square = cloud.axes().and_then(|[n, x, _]| {
            let y = n.cross(x).normalized()?.as_vec();
            Some([y.cross(n).normalized()?.as_vec(), y, n])
        });
        square.unwrap_or([Vec3::X, Vec3::Y, Vec3::Z])
    }

    /// For the net's row at the low and the high end of u, and of v, how far it stands off one
    /// point ([`Self::end_row_stands`]): 0 where it is one as numbers; where it is one point's
    /// products by the weights, rounded, what they stand off it, if that is less than [`ROUNDED`]
    /// zones; `None` for any other row. `budget` is charged a unit for every [`ROW_BLOCK`] controls of
    /// the four together, about what one is elsewhere in the search, before they are read, and `stop`
    /// asked before each block.
    fn ends_at_one_point(
        &self,
        zone: f64,
        stop: &Stop,
        budget: &mut Budget,
    ) -> Result<[[Option<f64>; 2]; 2]> {
        // the controls paid for and not yet read
        let mut left = 0;
        let mut pay = |controls: usize| {
            stop.check().map_err(NurbsSurfaceError::Stopped)?;
            if left < controls {
                charge(budget, 1)?;
                left += ROW_BLOCK;
            }
            left -= controls;
            Ok(())
        };
        let mut stands = [[None; 2]; 2];
        // the row at an end of u runs along v, and the other way round
        for (along, ends) in [ParamAxis::V, ParamAxis::U].into_iter().zip(&mut stands) {
            for (high, end) in [false, true].into_iter().zip(ends) {
                *end = self.end_row_stands((along, high), ROUNDED * zone, &mut pay)?;
            }
        }
        Ok(stands)
    }

    /// Common origin, extent and weight range for both directions.
    /// A chain of Bezier spans has a crease at every join. Reading
    /// the entire net once per join would make this pass quadratic.
    fn jump_scale(&self) -> Option<JumpScale> {
        let weights = self.weights().map(Net::points);
        let base = Vec3::from_array(*self.points().points().first()?);
        let (mut size, mut least, mut most) = (0.0_f64, f64::INFINITY, 0.0_f64);
        for (i, q) in self.points().points().iter().enumerate() {
            size = size.max((Vec3::from_array(*q) - base).length());
            let w = weights.map_or(Some(1.0), |w| w.get(i).copied())?;
            (least, most) = (least.min(w), most.max(w));
        }
        Some((base, size, least, most))
    }

    /// How far the partial along `axis` jumps at most across the knot numbered `at`, the last of
    /// `p` equal ones: by the steps of the net on its two sides, rounding counted. None where
    /// that is not read, as for a surface in two parts there.
    fn steps_apart(
        &self,
        axis: ParamAxis,
        at: usize,
        scale: &OnceCell<Option<JumpScale>>,
    ) -> Option<f64> {
        let (p, k) = (self.degree(axis), self.knots(axis));
        let on = at.checked_sub(p)?;
        let (before, after) = (on.checked_sub(1)?, on + 1);
        let knot = |i: usize| k.get(i).copied();
        // the lengths of the spans on the two sides
        let (l, r) = (knot(at)? - knot(on)?, knot(at + 1)? - knot(at)?);
        if l.is_nan() || r.is_nan() || l <= 0.0 || r <= 0.0 {
            return None;
        }
        let (rows, cols) = (self.points().nrows(), self.points().ncols());
        let stored = self.weighted_points().unwrap_or_else(|| self.points());
        let weights = self.weights().map(Net::points);
        let &(base, size, least, most) = scale.get_or_init(|| self.jump_scale()).as_ref()?;
        let read = |i: usize, j: usize| -> Option<(Vec3, f64)> {
            let k = match axis {
                ParamAxis::U => i * cols + j,
                ParamAxis::V => j * cols + i,
            };
            let w = weights.map_or(Some(1.0), |w| w.get(k).copied())?;
            Some((Vec3::from_array(*stored.points().get(k)?) - base * w, w))
        };
        let across = match axis {
            ParamAxis::U => cols,
            ParamAxis::V => rows,
        };
        #[allow(clippy::cast_precision_loss)] // a degree
        let (l, r) = (p as f64 / l, p as f64 / r);
        let (mut steps, mut weight) = (0.0_f64, 0.0_f64);
        for j in 0..across {
            let ((a, u), (b, v), (c, w)) = (read(before, j)?, read(on, j)?, read(after, j)?);
            steps = steps.max(((c - b) * r - (b - a) * l).length());
            weight = weight.max(((w - v) * r - (v - u) * l).abs());
        }
        let lost = gamma(16) * most * (base.length() + size) * (l + r);
        let lost_weight = gamma(16) * most * (l + r);
        // of `S - base = Q / w`, whose steps over the other parameter's functions are means
        Some((steps + lost + size * (weight + lost_weight)) / least * (1.0 + gamma(8)))
    }

    /// Whether the surface folds over itself inside a trim, two sheets of it within `zone` over a
    /// disc wider than it (module docs). `side` answers where a box of the domain lies against the
    /// trim; for the whole surface, `Inside` for each. `budget` is charged as the search goes,
    /// before what it is charged for.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Exhausted`] once `budget` runs out; [`NurbsSurfaceError::Stopped`]
    /// once `stop` is set.
    pub fn curved_fold(
        &self,
        zone: f64,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        stop: &Stop,
        budget: &mut Budget,
    ) -> Result<CurvedFold> {
        let clamped = [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .all(|a| self.knot_vector(a).is_clamped());
        let weighted = self
            .weights()
            .is_none_or(|w| w.points().iter().all(|&w| w > 0.0));
        if !clamped || !weighted {
            return Ok(CurvedFold::NotAsked);
        }
        let first = self.unsettled(zone, budget)?;
        if first.as_ref().is_some_and(Vec::is_empty) {
            return Ok(CurvedFold::NotFound);
        }
        let places: Vec<Place> = self.places().collect();
        let scale = OnceCell::new();
        let creases = [ParamAxis::U, ParamAxis::V].map(|axis| {
            let (p, knots) = (self.degree(axis), self.knots(axis));
            let starts: std::collections::BTreeSet<(usize, usize)> = places
                .iter()
                .map(|&[u, v]| {
                    if axis == ParamAxis::U {
                        (u.0, u.1.0)
                    } else {
                        (v.0, v.1.0)
                    }
                })
                .collect();
            let crease = |&(i, at): &(usize, usize)| {
                let same = at
                    .checked_sub(p)
                    .and_then(|k| k.checked_add(1))
                    .and_then(|k| knots.get(k));
                i > 0 && same == knots.get(at)
            };
            let starts = starts.iter().filter(|s| crease(s));
            starts
                .map(|&(i, at)| {
                    (
                        i,
                        self.steps_apart(axis, at, &scale).unwrap_or(f64::INFINITY),
                    )
                })
                .collect()
        });
        let Some(&[(u, _), (v, _)]) = places.last() else {
            return Ok(CurvedFold::NotAsked);
        };
        let mut search = Search {
            surface: self,
            places,
            spans: [u + 1, v + 1],
            zone,
            stop,
            creases,
            made: BTreeMap::new(),
            sides: BTreeMap::new(),
            frame: self.frame(),
            one_point: [[None; 2]; 2],
            probed: Vec::new(),
        };
        let spans = first.as_ref().map_or(search.places.len(), Vec::len);
        let looks = LOOKS * spans * (form_work(self) + product_work(self) + 9);
        // the same limit whatever is left, so the answer is the same too; what the charge past it asked
        // for was not done
        let most = MOST_WORK + looks as u64;
        let mut own = budget.part(most);
        let got = search.run(first, side, &mut own);
        let paid = budget.charge(own.charged().min(most));
        match got {
            // its own limit, unless the caller ran out
            Err(NurbsSurfaceError::Exhausted(_)) => {
                paid.map_err(NurbsSurfaceError::Exhausted)?;
                Ok(CurvedFold::Undecided)
            }
            got => got,
        }
    }
}

#[cfg(test)]
mod tests {
    use scx_nurbs::KnotVector;

    use super::*;

    const ZONE: f64 = 1e-5;

    fn asked(s: &NurbsSurface<3>) -> CurvedFold {
        let mut budget = Budget::unlimited();
        s.curved_fold(ZONE, &mut |_| TrimSide::Inside, &Stop::new(), &mut budget)
            .unwrap()
    }

    /// A net on the unit square, one bicubic span, from its control points.
    fn bicubic(at: impl Fn(f64, f64, f64) -> [f64; 3]) -> NurbsSurface<3> {
        let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = (0..4)
            .flat_map(|i| (0..4).map(move |j| (i, j)))
            .map(|(i, j)| {
                at(
                    f64::from(i),
                    f64::from(j),
                    if (i, j) == (1, 1) { 1.0 } else { 0.0 },
                )
            })
            .collect();
        NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap()
    }

    /// `(2u - s B, 3v + B/2, 1 + h B)`, `B = B1(u) B1(v)`: it turns back over itself past
    /// `s = 1.5` and the sheet under it stands `h` times as far below as `B` says.
    fn lean(s: f64, h: f64) -> NurbsSurface<3> {
        bicubic(|i, j, b| [2.0 * i / 3.0 - s * b, j + 0.5 * b, 1.0 + h * b])
    }

    /// The same over the arch `z = 3 c v (1 - v)`, moved along the arch where it turns.
    fn bent(s: f64, c: f64) -> NurbsSurface<3> {
        bicubic(|i, j, b| {
            let z = if j == 1.0 || j == 2.0 { c } else { 0.0 };
            [2.0 * i / 3.0 - s * b, j + 0.5 * b, z + c / 6.0 * b]
        })
    }

    /// The columns `(1, 0)` and `(1e-8, 1)`: the singular values of `[[1, e], [0, 1]]` are
    /// `(hypot(2, e) +- e) / 2`. Read too large by 5e-9, the lesser one made room where the second
    /// partials leave none; the same columns turned, and turned out of the frame's plane.
    #[test]
    fn the_least_stretch_of_two_columns_is_not_read_too_large() {
        for e in [0.0, 1e-12, 1e-8, 1e-6, 1e-3, 0.5] {
            let least = 0.5 * (hypot(2.0, e) - e);
            for turn in [0.0_f64, 0.3, 2.0] {
                let (c, s) = (cos(turn), sin(turn));
                let columns = [[1.0, 0.0], [e, 1.0]].map(|[x, y]| [c * x - s * y, s * x + c * y]);
                let flat = columns.map(|[x, y]| Vec3::new(x, y, 0.0));
                let stood = columns.map(|[x, y]| Vec3::new(x, 0.0, y));
                for [a, b] in [flat, stood] {
                    // as long as the longer column at most
                    let k = a.length().max(b.length());
                    let of =
                        [a.length_squared(), b.length_squared(), a.dot(b)].map(|x| x / (k * k));
                    let got = lesser(of, a.cross(b).length() / (k * k)) * k;
                    assert!(
                        (got - least).abs() < 0.5 * LOST,
                        "{e} {turn}: {got} {least}"
                    );
                    // a bend of `1 - 2.5e-9` over the zone passes the square of the least stretch
                    let bends = Bends {
                        partials: [a, b].map(|c| Values::of(core::iter::once(c), 0.0)),
                        second: [1.0 - 2.5e-9, 0.0, 0.0],
                    };
                    let there = matches!(room(&[Some(bends)], [0.0; 2], 1.0), Room::There);
                    assert_eq!(there, e < 1e-9, "{e} {turn}");
                }
            }
        }
    }

    /// The normal of a small cell is short, and its direction as good as that of a large one.
    #[test]
    fn the_cone_of_short_normals_is_that_of_long_ones() {
        let c = [[0.0, 0.1, 1.0], [0.2, 0.0, 1.0], [-0.1, -0.1, 1.0]].map(Vec3::from_array);
        let of = |by: f64| cone(&c.iter().map(|&v| v * by), 1e-6 * by).map(|c| c.half);
        let long = of(1.0).unwrap();
        for by in [1e-6, 1e-14, 1e-30] {
            assert!((of(by).unwrap() - long).abs() < 1e-12);
        }
        // within the error of nothing there is none, at any length
        let lost = |by: f64| cone(&c.iter().map(|&v| v * by), by);
        assert!(lost(1.0).is_none() && lost(1e-14).is_none());
    }

    /// Two directions atan(1/2) each side of X, down to where their squares are lost: at `2^-537` the
    /// square of 1 is the least positive number and that of 1/2 is 0, so both lengths read 1. A cone
    /// holds both or there is none.
    #[test]
    fn a_cone_of_normals_whose_squares_are_lost_is_none_or_holds_them() {
        let c = [[1.0, 0.5, 0.0], [1.0, -0.5, 0.0]].map(Vec3::from_array);
        let half = scx_num::fmath::atan2(0.5, 1.0);
        let mut given = 0;
        for k in 480..=545 {
            let by = scx_num::fmath::powi(0.5, k);
            let Some(got) = cone(&c.iter().map(|&v| v * by), 1e-6 * by) else {
                assert!(k > 510, "2^-{k}: its squares are not lost");
                continue;
            };
            given += 1;
            assert!(got.axis.cross(Vec3::X).length() < 1e-12, "2^-{k}");
            assert!(got.half >= half, "2^-{k}: {} for {half}", got.half);
        }
        assert!(given >= 31);
        // one lost beside a long one, which the mean does not show
        let long = [Vec3::X, Vec3::new(1e-170, 1e-170, 0.0)];
        assert!(cone(&long.into_iter(), 0.0).is_none());
        assert!(cone(&[Vec3::X, Vec3::X * f64::INFINITY].into_iter(), 0.0).is_none());
    }

    fn placed(s: &NurbsSurface<3>, place: impl Fn([f64; 3]) -> [f64; 3]) -> NurbsSurface<3> {
        let net = s.points();
        let points = net.points().iter().map(|p| place(*p)).collect();
        let net = Net::new(net.nrows(), net.ncols(), points).unwrap();
        NurbsSurface::new(
            s.knot_vector(ParamAxis::U).clone(),
            s.knot_vector(ParamAxis::V).clone(),
            net,
            None,
        )
        .unwrap()
    }

    /// A turn about a skew axis and a shift.
    fn turned(p: [f64; 3], by: f64) -> [f64; 3] {
        let (x, y, z) = (p[0], 0.6 * p[1] - 0.8 * p[2], 0.8 * p[1] + 0.6 * p[2]);
        [0.28 * x - 0.96 * y + by, 0.96 * x + 0.28 * y - 3.7, z + 0.3]
    }

    /// The row's table: how far beside its turn each sheet stays within the zone of itself, by the
    /// closed form at `v = 1/3`, is 4 to 13,000 zones for the folds and under half a zone for the
    /// others. Close to the limit the search may end undecided, never clear.
    #[test]
    fn a_curved_sheet_folds_where_it_lies_over_itself_within_the_zone() {
        let folds = |got| matches!(got, CurvedFold::Folds(_));
        for (name, sheet) in [
            ("lean 1e-4 1.6", lean(1.6, 1e-4)),
            ("lean 1e-4 2", lean(2.0, 1e-4)),
            ("lean 1e-4 3", lean(3.0, 1e-4)),
            ("lean 1e-3 1.6", lean(1.6, 1e-3)),
            ("lean 1e-3 2", lean(2.0, 1e-3)),
            ("lean 1e-3 3", lean(3.0, 1e-3)),
            ("lean 5e-3 3", lean(3.0, 5e-3)),
            ("bent 0.1 1.6", bent(1.6, 0.1)),
            ("bent 0.5 2", bent(2.0, 0.5)),
        ] {
            assert!(folds(asked(&sheet)), "{name}");
            let far = placed(&sheet, |p| turned(p, 2010.1));
            assert!(folds(asked(&far)), "{name}, turned and far");
        }
        for (name, sheet) in [
            ("lean 0.02 1.6", lean(1.6, 0.02)),
            ("lean 1.1 2", lean(2.0, 1.1)),
            ("lean 1.1 3", lean(3.0, 1.1)),
            ("lean 1e-3 1.4", lean(1.4, 1e-3)),
        ] {
            assert_eq!(asked(&sheet), CurvedFold::NotFound, "{name}");
        }
        // a fold past the work's limit, and sound sheets near the zone's
        for (name, sheet, fold) in [
            ("bent 0.5 1.6", bent(1.6, 0.5), true),
            ("lean 5e-3 1.6", lean(1.6, 5e-3), false),
            ("lean 5e-3 2", lean(2.0, 5e-3), false),
            ("lean 0.02 3", lean(3.0, 0.02), false),
        ] {
            let got = asked(&sheet);
            let wrong = if fold {
                got == CurvedFold::NotFound
            } else {
                folds(got)
            };
            assert!(!wrong, "{name}: {got:?}");
        }
    }

    /// A net of degree 2 both ways, `at` its points row by row.
    fn quadratic(at: [[[f64; 3]; 3]; 3]) -> NurbsSurface<3> {
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = Net::new(3, 3, at.concat()).unwrap();
        NurbsSurface::new(k(), k(), points, None).unwrap()
    }

    #[test]
    fn both_crease_directions_share_only_the_whole_net_scale() {
        let knots = || KnotVector::new(2, vec![0., 0., 0., 1., 1., 3., 3., 3.]).unwrap();
        let points = (0..5).flat_map(|i| {
            (0..5).map(move |j| {
                let (x, y) = (f64::from(i), f64::from(j));
                [x + 1e5, y - 1e4, x * y]
            })
        });
        let net = Net::new(5, 5, points.collect()).unwrap();
        let weights = Net::new(5, 5, (1..=25).map(f64::from).collect()).unwrap();
        let s = NurbsSurface::new(knots(), knots(), net, Some(weights)).unwrap();
        let scale = OnceCell::new();
        let jump = |axis| s.steps_apart(axis, 4, &scale).unwrap();
        let u = jump(ParamAxis::U);
        let v = jump(ParamAxis::V);
        assert!(u.is_finite() && v.is_finite() && u != v);
        assert_eq!(v, s.steps_apart(ParamAxis::V, 4, &OnceCell::new()).unwrap());
        assert_eq!(u, jump(ParamAxis::U));
        assert!(s.steps_apart(ParamAxis::V, 3, &scale).is_none());
    }

    /// Steep waves over a plane, in Bezier pieces joined at knots of full multiplicity, are cleared
    /// in few and large cells: `z = 4 cos(pi x / 6) cos(pi y / 6)` in outline, the points of each
    /// piece by its ends' heights. And a crease there is no fold, whatever its angle.
    #[test]
    fn waves_over_a_plane_do_not_fold() {
        let pieces = 8_u32;
        let knots = || {
            let inner = (0..=pieces).flat_map(|i| {
                let ends = i == 0 || i == pieces;
                core::iter::repeat_n(f64::from(i), if ends { 4 } else { 3 })
            });
            KnotVector::new(3, inner.collect()).unwrap()
        };
        let n = 3 * pieces + 1;
        let sheet = |high: fn(u32) -> f64| {
            let points = (0..n).flat_map(|i| (0..n).map(move |j| (i, j)));
            let points =
                points.map(|(i, j)| [2.0 * f64::from(i), 2.0 * f64::from(j), high(i) * high(j)]);
            let net = Net::new(n as usize, n as usize, points.collect()).unwrap();
            NurbsSurface::new(knots(), knots(), net, None).unwrap()
        };
        // level at each join, up and down by turns
        let wave = |i: u32| {
            if ((i + 1) / 3).is_multiple_of(2) {
                2.0
            } else {
                -2.0
            }
        };
        assert_eq!(asked(&sheet(wave)), CurvedFold::NotFound);
        let roofs = |i: u32| {
            let t = f64::from(i % 6) / 3.0;
            2.0 * if t > 1.0 { 2.0 - t } else { t }
        };
        assert_eq!(asked(&sheet(roofs)), CurvedFold::NotFound);
        let s = sheet(wave);
        let mut few = Budget::new(20_000);
        let got = s.curved_fold(ZONE, &mut |_| TrimSide::Inside, &Stop::new(), &mut few);
        assert_eq!(got.unwrap(), CurvedFold::NotFound);
    }

    /// Sound corners where the normal vanishes, by the forms they are made of.
    #[test]
    fn a_corner_where_the_normal_vanishes_is_no_fold() {
        // (u (2 v - 1), u^2, h v (1 - v) u^2): a side drawn to a point in the middle of a straight
        // side, where the normal vanishes as u^2
        let straight = quadratic([
            [[0.0; 3]; 3],
            [[-0.5, 0.0, 0.0], [0.0; 3], [0.5, 0.0, 0.0]],
            [[-1.0, 1.0, 0.0], [0.0, 1.0, 0.3], [1.0, 1.0, 0.0]],
        ]);
        assert_eq!(asked(&straight), CurvedFold::NotFound);
        // its two sides leave the corner (0, 0) along one line
        let opposite = quadratic([
            [[0.0; 3], [-1.0, 0.0, 0.0], [-2.0, 0.5, 0.0]],
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.2], [-1.0, 2.0, 0.0]],
            [[2.0, 0.5, 0.0], [1.0, 2.0, 0.0], [0.0, 3.0, 0.0]],
        ]);
        assert_eq!(asked(&opposite), CurvedFold::NotFound);
        // (v, 0.1 u v^2, 0.3 u^2 v), and 3e-10 u v more along y: the side v = 0 drawn to a point,
        // the normal along z on the side u = 0 and along y beside the point
        let e = 3e-10;
        let turning = quadratic([
            [[0.0; 3], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]],
            [[0.0; 3], [0.5, 0.25 * e, 0.0], [1.0, 0.05, 0.0]],
            [[0.0; 3], [0.5, 0.5 * e, 0.15], [1.0, 0.1, 0.3]],
        ]);
        assert_eq!(asked(&turning), CurvedFold::NotFound);
        // (v - u^2 (1 - v) / 2, u v, 0.3 u^2 v): the side v = 0 stands still at the corner and leaves
        // it along the other, and the normal's z, -u^2 (1 - v) - v (1 + u^2 / 2), vanishes as u^2
        let still = quadratic([
            [[0.0; 3], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]],
            [[0.0; 3], [0.5, 0.25, 0.0], [1.0, 0.5, 0.0]],
            [[-0.5, 0.0, 0.0], [0.25, 0.5, 0.15], [1.0, 1.0, 0.3]],
        ]);
        // at once: with that coefficient left in, it is cut down to the zone (15,000 units)
        let mut few = Budget::new(1_000);
        let got = still.curved_fold(ZONE, &mut |_| TrimSide::Inside, &Stop::new(), &mut few);
        assert_eq!(got.unwrap(), CurvedFold::NotFound);
    }

    /// `s`, its points `at` of the ones it has, its numerators the products as numbers.
    fn moved(s: &NurbsSurface<3>, at: impl Fn([f64; 3]) -> [f64; 3]) -> NurbsSurface<3> {
        let net = s.points();
        let points = net.points().iter().map(|p| at(*p)).collect();
        NurbsSurface::new(
            s.knot_vector(ParamAxis::U).clone(),
            s.knot_vector(ParamAxis::V).clone(),
            Net::new(net.nrows(), net.ncols(), points).unwrap(),
            s.weights().cloned(),
        )
        .unwrap()
    }

    /// `s` with u and v exchanged, or v reversed: the pole on each of the four sides.
    fn four_ways(s: &NurbsSurface<3>) -> [NurbsSurface<3>; 4] {
        let r = s.reversed(ParamAxis::V);
        [s.swapped(), r.swapped(), r, s.clone()]
    }

    /// Where the ends of `s` stand, with all the work asked for.
    fn stands_at(s: &NurbsSurface<3>) -> [[Option<f64>; 2]; 2] {
        s.ends_at_one_point(ZONE, &Stop::new(), &mut Budget::unlimited())
            .unwrap()
    }

    /// A quarter of a ball's cap of radius `r` about the origin, its rim at `v = 0` and its apex
    /// at `v = 1`, a row of one point.
    fn cap(r: f64) -> NurbsSurface<3> {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (c, s, w) in [(1.0, 0.0, 1.0), (1.0, 1.0, h), (0.0, 1.0, 1.0)] {
            points.extend([[r * c, r * s, 0.0], [r * c, r * s, r], [0.0, 0.0, r]]);
            weights.extend([w, w * h, w]);
        }
        let net = |p| Net::new(3, 3, p).unwrap();
        let weights = Net::new(3, 3, weights).unwrap();
        NurbsSurface::new(k(), k(), net(points), Some(weights)).unwrap()
    }

    /// Row PF10695: a side that is one point as numbers is taken for one whatever the rounding of the
    /// forms, on each side of the net; a side as short as 1e-12 is not, nor one a halving made.
    #[test]
    fn only_a_row_of_one_point_is_taken_for_one() {
        let first = |s: &NurbsSurface<3>| {
            let mut cell = Cell::new(s.local_patches().unwrap().remove(0));
            cell.one_point = stands_at(s);
            cell
        };
        let flat = quadratic([0.0, 0.5, 1.0].map(|u| {
            [0.0, 0.5, 1.0].map(|v| [1e3 * u * v + 0.1, 1e3 * v + 0.7, 100.0 * u * v * v])
        }));
        for (i, s) in four_ways(&flat).iter().enumerate() {
            let cell = first(s);
            let (side, at, off) = at_one_point(&cell).unwrap();
            // `flat`'s point is at v = 0
            let axis = if i < 2 { ParamAxis::U } else { ParamAxis::V };
            assert_eq!(side, (axis, i == 1 || i == 2), "{i}");
            let q = cell.base + at - Point3::new(0.1, 0.7, 0.0);
            assert!(q.length() <= 2.0 * off + 1e-12, "{i}: {q:?}, {off}");
            // of two halves across the side one has it, of two along it both
            for across in [ParamAxis::U, ParamAxis::V] {
                let halves = cell.halves(across).unwrap();
                let has = halves.map(|h| at_one_point(&h).is_some());
                let want = if across == axis {
                    [!side.1, side.1]
                } else {
                    [true, true]
                };
                assert_eq!(has, want, "{i}");
            }
        }
        for long in [1e-9, 1e-12] {
            // a real edge there: one point of the row moved
            let mut net = flat.points().points().to_vec();
            net[6][0] += long;
            let net = Net::new(3, 3, net).unwrap();
            let k = |a| flat.knot_vector(a).clone();
            let edge = NurbsSurface::new(k(ParamAxis::U), k(ParamAxis::V), net, None).unwrap();
            for s in four_ways(&edge) {
                assert_eq!(stands_at(&s), [[None; 2]; 2], "{long}");
                assert!(at_one_point(&first(&s)).is_none(), "{long}");
            }
        }
    }

    /// Row PF10695: a ball's cap turned out of the axes, its apex one point in the net and up to
    /// 1e-12 off it in the stored products, does not fold however large it is.
    #[test]
    fn a_large_cap_s_pole_is_one() {
        for r in [1.0, 100.0, 1e3, 2e3, 4e3] {
            for s in four_ways(&moved(&cap(r), |p| turned(p, 3.0))) {
                let stands = stands_at(&s);
                let given: Vec<f64> = stands.iter().flatten().copied().flatten().collect();
                let mut budget = Budget::unlimited();
                let got = s.curved_fold(ZONE, &mut |_| TrimSide::Inside, &Stop::new(), &mut budget);
                assert_eq!(got.unwrap(), CurvedFold::NotFound, "{r}: {given:?}");
            }
        }
    }

    /// Row PF10695: a row is taken for the one point its stored products are of, and for no more: not
    /// with an edge of 1e-12 or longer in it, nor with one product a unit in the last place off,
    /// nor so far from the origin that the products stand 1e-12 off the point.
    #[test]
    fn a_row_off_its_point_by_more_than_its_products_rounding_is_none() {
        let near = moved(&cap(1.0), |p| turned(p, 3.0));
        let stands = |s: &NurbsSurface<3>| stands_at(s)[1][1];
        assert!(stands(&near).is_some_and(|by| by > 0.0 && by < 1e-14));
        let of = |points, stored| {
            let net = |p| Net::new(3, 3, p).unwrap();
            let k = |a| near.knot_vector(a).clone();
            let (u, v, w) = (k(ParamAxis::U), k(ParamAxis::V), near.weights().cloned());
            if stored {
                NurbsSurface::from_homogeneous(u, v, net(points), w.unwrap()).unwrap()
            } else {
                NurbsSurface::new(u, v, net(points), w).unwrap()
            }
        };
        // the row's controls are the last of each three
        for k in [2, 5, 8] {
            for long in [1e-9, 1.01e-12, 1e-12] {
                let mut points = near.points().points().to_vec();
                points[k][0] += long;
                assert_eq!(stands(&of(points, false)), None, "{k} {long}");
            }
            let mut products = near.weighted_points().unwrap().points().to_vec();
            assert!(stands(&of(products.clone(), true)).is_some());
            products[k][0] = products[k][0].next_up().next_up();
            assert_eq!(stands(&of(products, true)), None, "{k}");
        }
        for far in [1e5, 1e6] {
            let s = moved(&cap(1.0), |p| turned(p, far));
            let end = s.domain().y_max();
            let by = s.rows_rounding(ParamAxis::U, &[end]).unwrap().by;
            assert!(by > 1e-12, "{by}");
            assert_eq!(stands(&s), None);
        }
    }

    /// Row PF10695: the reading of a long row is paid a block at a time and stops where it is told to,
    /// also where the row misses late; and it finds what the readings with no budget do.
    #[test]
    fn a_long_row_s_reading_is_paid_and_stopped() {
        let long = 5_000_u32;
        let blocks = |n: u32| u64::from(n.div_ceil(64));
        let knots = {
            let inner = (0..long).map(f64::from);
            let ends = [vec![0.0], vec![f64::from(long - 1)]];
            KnotVector::new(
                1,
                [ends[0].clone(), inner.collect(), ends[1].clone()].concat(),
            )
        }
        .unwrap();
        let two = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        // the row at the low v the products of one point, the other a line; `late` changes the
        // last product
        let q = [0.1, 0.7, -1.3];
        let sheet = |weight: &dyn Fn(u32) -> f64, late: bool| {
            let (mut products, mut weights) = (Vec::new(), Vec::new());
            for i in 0..long {
                let w = weight(i);
                let mut row = q.map(|x| x * w);
                if late && i + 1 == long {
                    row[2] = row[2].next_up().next_up().next_up();
                }
                products.extend([row, [f64::from(i) * w, 5.0 * w, 0.0]]);
                weights.extend([w, w]);
            }
            let net = Net::new(long as usize, 2, products).unwrap();
            let weights = Net::new(long as usize, 2, weights).unwrap();
            NurbsSurface::from_homogeneous(knots.clone(), two(), net, weights).unwrap()
        };
        let uneven = |i: u32| 1.0 + f64::from(i % 7) / 10.0;
        for (name, s, one, least) in [
            ("as numbers", sheet(&|_| 1.0, false), true, blocks(long - 1)),
            ("rounded", sheet(&uneven, false), true, 4 * blocks(long)),
            ("a late miss", sheet(&uneven, true), false, 3 * blocks(long)),
        ] {
            for (turned, s) in [(false, s.clone()), (true, s.swapped())] {
                let what = format!("{name}, turned {turned}");
                let side = (if turned { ParamAxis::V } else { ParamAxis::U }, false);
                let read =
                    |pay: &mut dyn FnMut(usize) -> Result<()>| s.end_row_stands(side, 1e-12, pay);
                let mut paid = 0;
                let got = read(&mut |controls| {
                    assert!(controls <= ROW_BLOCK);
                    paid += 1;
                    Ok(())
                });
                let got = got.unwrap();
                assert_eq!(got.is_some(), one, "{what}");
                assert!(paid >= least && paid <= 16 * blocks(long), "{what}: {paid}");
                let exactly = s.one_point_exactly(side.0, 0.0);
                let products = s.rows_rounding(side.0, &[0.0]).map(|r| r.by);
                assert_eq!(got, if exactly { Some(0.0) } else { products }, "{what}");
                // stopped at any block, it reads no further
                for at in [1, 2, paid / 2, paid] {
                    let mut asked = 0;
                    let got = read(&mut |_| {
                        asked += 1;
                        if asked == at {
                            return Err(NurbsSurfaceError::Stopped(scx_num::budget::Stopped));
                        }
                        Ok(())
                    });
                    assert!(matches!(got, Err(NurbsSurfaceError::Stopped(_))), "{what}");
                    assert_eq!(asked, at, "{what}");
                }
                // a grant that ends in it, and a flag set before it
                let ends =
                    |stop: &Stop, budget: &mut Budget| s.ends_at_one_point(ZONE, stop, budget);
                let mut all = Budget::unlimited();
                ends(&Stop::new(), &mut all).unwrap();
                assert!(
                    all.used() >= paid - paid / 32,
                    "{what}: {}, {paid}",
                    all.used()
                );
                ends(&Stop::new(), &mut Budget::new(all.used())).unwrap();
                let short = ends(&Stop::new(), &mut Budget::new(paid / 2));
                assert!(
                    matches!(short, Err(NurbsSurfaceError::Exhausted(_))),
                    "{what}"
                );
                let stop = Stop::new();
                stop.set();
                let stopped = ends(&stop, &mut Budget::unlimited());
                assert!(
                    matches!(stopped, Err(NurbsSurfaceError::Stopped(_))),
                    "{what}"
                );
            }
        }
    }

    /// Row PF10695: the caller's grant spent on the ends' rows is an error of the caller's, not an
    /// answer; the same search with enough ends.
    #[test]
    fn a_grant_spent_on_the_ends_is_no_answer() {
        for s in four_ways(&moved(&cap(1e3), |p| turned(p, 3.0))) {
            let fold = |budget: &mut Budget| {
                s.curved_fold(ZONE, &mut |_| TrimSide::Inside, &Stop::new(), budget)
            };
            let mut all = Budget::unlimited();
            assert_eq!(fold(&mut all).unwrap(), CurvedFold::NotFound);
            let mut before = Budget::unlimited();
            let left = s.unsettled(ZONE, &mut before).unwrap();
            assert!(left.is_none_or(|l| !l.is_empty()), "settled with no search");
            let mut ends = Budget::unlimited();
            s.ends_at_one_point(ZONE, &Stop::new(), &mut ends).unwrap();
            // rows of three controls
            assert!((1..=4).contains(&ends.used()), "{}", ends.used());
            for more in 0..=ends.used() {
                let got = fold(&mut Budget::new(before.used() + more));
                assert!(
                    matches!(got, Err(NurbsSurfaceError::Exhausted(_))),
                    "{got:?}"
                );
            }
        }
    }

    /// Row PF10695: a sheet whose row is one point and that turns back over itself beside it folds, in
    /// every place and size; the same sheet with room under it does not, nor do a ball's cap and a
    /// cone.
    #[test]
    fn a_fold_beside_a_pole_is_found() {
        // `lean` over a side drawn to a point: x, y and the depth fall to it as v
        let beside = |s: f64, h: f64| {
            bicubic(|i, j, b| {
                let v = j / 3.0;
                [(2.0 * i / 3.0 - 1.0 - s * b) * v * 4.0, j, h * b]
            })
        };
        let folds = |got| matches!(got, CurvedFold::Folds(_));
        for size in [1e-3, 1.0, 1e2, 1e4] {
            let by = |s: &NurbsSurface<3>| moved(s, |p| p.map(|x| size * x));
            for s in four_ways(&by(&beside(3.0, 1e-4 / size.max(1.0)))) {
                let got = asked(&s);
                // a sheet narrower than the zone's width of a fold is none
                assert!(
                    got != CurvedFold::NotFound || size < 1.0,
                    "size {size}: {got:?}"
                );
                assert!(folds(got) || size != 1.0, "size {size}: {got:?}");
            }
            let cone = moved(&cap(1.0), |[x, y, z]| {
                // the arc's middle control on the line from the rim to the apex
                let half = if z == 1.0 { 0.5 } else { 1.0 };
                [
                    half * x,
                    half * y,
                    if x == 0.0 && y == 0.0 { z } else { 1.0 - half },
                ]
            });
            for s in four_ways(&by(&cap(1.0)))
                .iter()
                .chain(&four_ways(&by(&cone)))
            {
                assert_eq!(asked(s), CurvedFold::NotFound, "size {size}");
            }
        }
    }

    /// A wall that narrows to a point past its end is clear at once: the tip is outside the trims.
    #[test]
    fn a_wall_s_tip_outside_the_trims_is_cut_off() {
        // the cone over the arc (cos, sin), about, drawn to the origin at v = 0 and turned over beyond
        let ring = [[2.0, -1.0], [2.0, 0.0], [2.0, 1.0]];
        let at = |r: [f64; 2], v: f64| [r[0] * v, r[1] * v, 3.0 * v];
        let bow = |r: [f64; 2]| [r[0] - 0.5 * r[1] * r[1], r[1]];
        let cone = quadratic(ring.map(|r| [-1.0, 0.5, 2.0].map(|v| at(bow(r), v))));
        let mut few = Budget::new(5_000);
        let mut side = |b: Extent2d| {
            if b.y_min() >= 0.4 {
                TrimSide::Inside
            } else if b.y_max() <= 0.4 {
                TrimSide::Outside
            } else {
                TrimSide::Near
            }
        };
        let got = cone.curved_fold(ZONE, &mut side, &Stop::new(), &mut few);
        assert_eq!(got.unwrap(), CurvedFold::NotFound);
    }

    /// A ball of radius `r` rolled along the ellipse of half axes 2 and 1, round its sharp end, where
    /// the radius of curvature is 1/2: the section is a quarter circle in the plane across the
    /// ellipse, from straight below the centre to its inner side. Its points 45 degrees up turn back
    /// where `r cos 45` is more than the radius: at `r = 1`, not at `r = 0.4`.
    fn rolled(r: f64) -> NurbsSurface<3> {
        let n = 60_u32;
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let mut points = Vec::new();
        for i in 0..n {
            let t = -1.2 + 2.4 * f64::from(i) / f64::from(n - 1);
            let (x, y) = (2.0 * cos(t), sin(t));
            // inward, square to the tangent (-2 sin t, cos t)
            let long = hypot(cos(t), 2.0 * sin(t));
            let (a, b) = (-cos(t) / long, -2.0 * sin(t) / long);
            for (inward, down) in [(0.0, 1.0), (1.0, 1.0), (1.0, 0.0)] {
                points.push([x + r * inward * a, y + r * inward * b, -r * down]);
            }
        }
        let inner = (1..n - 3).map(f64::from);
        let ends = |x: f64| core::iter::repeat_n(x, 4);
        let along = ends(0.0).chain(inner).chain(ends(f64::from(n - 3)));
        let along = KnotVector::new(3, along.collect()).unwrap();
        let across = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let weights = (0..n).flat_map(|_| [1.0, half, 1.0]).collect();
        let rows = n as usize;
        let weights = Net::new(rows, 3, weights).unwrap();
        NurbsSurface::new(
            along,
            across,
            Net::new(rows, 3, points).unwrap(),
            Some(weights),
        )
        .unwrap()
    }

    /// The two sheets cross here, and lie within the zone of each other only beside the turn.
    #[test]
    fn a_ball_rolled_round_a_bend_tighter_than_itself_folds() {
        assert!(matches!(asked(&rolled(1.0)), CurvedFold::Folds(_)));
        assert_eq!(asked(&rolled(0.4)), CurvedFold::NotFound);
    }

    /// A search that ends at its own limit says so on every budget that holds its work, the one it just
    /// uses up too. On a smaller one that budget ran out, and the error names its limit.
    #[test]
    fn a_search_at_its_own_limit_answers_the_same_on_every_budget_that_holds_it() {
        // it stands still at one point, where no cut settles it
        let sheet = lean(1.5, 0.0);
        let fold = |mut budget: Budget| {
            let got = sheet.curved_fold(ZONE, &mut |_| TrimSide::Inside, &Stop::new(), &mut budget);
            (got, budget.charged())
        };
        let (got, work) = fold(Budget::unlimited());
        assert_eq!(got.unwrap(), CurvedFold::Undecided);
        assert!(work >= MOST_WORK, "{work}");
        for more in [0, 1, 2, 1_000] {
            let left = work + more;
            for budget in [Budget::new(left), Budget::within(1 << 40, left)] {
                let (got, used) = fold(budget);
                let same = matches!(got, Ok(CurvedFold::Undecided));
                assert!(same && used == work, "{left} of {work}: {got:?} {used}");
            }
        }
        for left in [work - 1, work / 2] {
            for budget in [Budget::new(left), Budget::within(1 << 40, left)] {
                let limit = budget.limit();
                let (got, _) = fold(budget);
                assert!(
                    matches!(got, Err(NurbsSurfaceError::Exhausted(e)) if e.limit == limit),
                    "{left} of {work}: {got:?}"
                );
            }
        }
    }

    /// A fold cut away by the trims does not count, and a budget that runs out is an error and no
    /// answer.
    #[test]
    fn the_trims_and_the_budget_hold() {
        let sheet = lean(2.0, 1e-3);
        let mut side = |b: Extent2d| {
            if b.x_min() >= 0.2 {
                TrimSide::Inside
            } else if b.x_max() <= 0.2 {
                TrimSide::Outside
            } else {
                TrimSide::Near
            }
        };
        let mut most = Budget::unlimited();
        let got = sheet.curved_fold(ZONE, &mut side, &Stop::new(), &mut most);
        assert_eq!(got.unwrap(), CurvedFold::NotFound);
        let mut few = Budget::new(1_000);
        let got = sheet.curved_fold(ZONE, &mut |_| TrimSide::Inside, &Stop::new(), &mut few);
        assert!(
            matches!(got, Err(NurbsSurfaceError::Exhausted(_))),
            "{got:?}"
        );
    }
}
