// Written for solidcorex. Apache-2.0.
//! Whether a planar net folds over itself inside a trim, deeper than the zone
//! ([`NurbsSurface::planar_fold`], row `PF6936`).
//!
//! **The setting.** The net lies in a slab thinner than the zone, `n` across it, so the face is
//! the image of its parameter region under the surface projected along `n`, a map `F` of the
//! plane. `F` turns one way where `J = n . N'` is positive and the other way where it is
//! negative (`N'` the reduced normal of [`super::regular`], `S_u x S_v = N' / w^3`, `w > 0`).
//!
//! **What counts.** The face folds ([`PlanarFold::Folds`]) where one disc wider than the zone is
//! proved covered by two branches of opposite orientation, inside the trims and joined there
//! ([`super::overlap`]): the face lies over itself. Points closer than the zone are one point, so
//! a sheet that turns back by less is none: the answer is [`PlanarFold::Unfolded`] when one
//! orientation is proved to be nowhere *deep*, that is to cover no disc wider than the zone by a
//! single branch, an open set `U` of the region, all of that orientation, that `F` maps one to one
//! onto the disc. Anything else is [`PlanarFold::Undecided`], a sheet drawn to a point between two
//! wide halves that lie beside each other among them: that is no fold, and no good face either.
//!
//! **Nowhere deep, proved.** The pieces left (neither shown free of the orientation nor outside
//! the trim) hold all of it. Suppose a branch over a disc of radius `r > zone / 2`, onto the open
//! set `U`. From the point over the centre follow the direction `(1, b)` in the parameters, `b`
//! fixed on each piece near the null direction of `F'` (along a line between two pieces whose
//! directions both lead into it, the mean of the two that follows the line, no faster than the
//! faster). `u` grows all along, so the path leaves `U`; and as `F` is one to one from `U` onto
//! the open disc, a path that leaves `U` has an image that comes as near the circle as one
//! likes: it is `r` long or longer. So is the path backward, and the two together, inside the
//! pieces left, are longer than the zone. But they are no longer than the sum over the columns
//! of `u` of the largest `|F_u + b F_v|` of the pieces in the column. If that is below the zone
//! there is no such branch. The same with `v` for `u`.
//!
//! So a fold is judged by how far the sheet turns back, never by its area: a needle `1e-7`
//! wide and 1 long is shallow. A zero of `J` at a point or along a line, where `J` does not
//! change sign, is no fold.
//!
//! **First test.** With no weights `S_u` is a positive sum of the net's steps along u and
//! `S_v` of those along v, so two cones of steps whose cross products along `n` all have one
//! sign prove the net unfolded, in time linear in it. Most nets end here.
//!
//! **Rounding.** A form's rounding is a bound of its values and never a sign. Each patch is taken
//! about a point of its own with the rounding of its extraction counted ([`super::local`]), a
//! piece cut from it about one of its own again, and the forms carry running bounds from there (`scx_algo::bernstein::Bounded`). A piece is free
//! of an orientation only where `J` **plus** its bound is not past zero, and has it only where
//! `J` less its bound is. A piece in between is left for the test of paths, which is a bound in
//! space: a pole's side, where `J = 0`, is a point there, and its pieces are short. Where that
//! does not settle it the answer is [`PlanarFold::Undecided`].
//!
//! A piece's place in its patch is a whole number of `2^-52` of the span ([`super::cell`]), so its
//! halves are those of its forms and a column is as wide as it is said to be, however narrow
//! the span stands beside its knots' own size. The box shown to the trims holds the piece: its
//! ends are rounded outward where they are not exact.

use std::collections::{BTreeMap, BinaryHeap};

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{atan2, cos, powi, sin};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::cell::{Cell, ONE, components, halves, halves3, other};
use super::overlap::{Ask, Overlap, overlap};
use super::regular::{MAX_REGULARITY_PATCHES, reduced_normal};
use crate::{NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// Where a box of parameters lies against a face's trims.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrimSide {
    /// All of it is proved inside.
    Inside,
    /// All of it is proved outside.
    Outside,
    /// It meets the trims, or they cannot tell.
    Near,
}

/// The answer of [`NurbsSurface::planar_fold`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PlanarFold {
    /// The net is not planar to the zone, or has an unclamped end or a weight not positive:
    /// not asked.
    NotPlanar,
    /// One orientation is nowhere wider than the zone.
    Unfolded,
    /// The surface lies over itself: two sheets of opposite orientation cover one disc wider than
    /// the zone. That is proved; the two places only show where, one about each sheet. They are
    /// rounded to parameters after the proof and are no part of it: one may fall on the fold
    /// line, on the edge of its sheet or of the domain, where its span is a few doubles wide.
    Folds([Point2; 2]),
    /// Neither is proved within the search's pieces, or both orientations are wide and are not
    /// found to lie over each other.
    Undecided,
}

/// The most pieces one orientation's search examines past the surface's own patches.
pub(super) const MAX_PIECES: usize = MAX_REGULARITY_PATCHES;

/// The most halvings of a boundary segment whose hull is too wide to show its distance.
pub(super) const MAX_SEGMENT_SPLITS: usize = 10;

/// The halvings of each piece into columns by which a path's bound is read, each finer reading
/// only where the one before came near the zone.
const COLUMN_HALVINGS: [i32; 4] = [0, 2, 4, 6];

/// An orientation of the image against `n`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Turn {
    /// `J > 0`.
    Along,
    /// `J < 0`.
    Against,
}

/// One piece of the net and what is known of it.
#[derive(Clone)]
pub(super) struct Piece {
    pub(super) cell: Cell,
    /// `J`.
    j: Bounded,
    /// `w F_u - w_u F` and the same along v: `w^2` times the partials, in the patch's
    /// parameters, each from 0 to 1.
    partials: [Bounded3; 2],
    pub(super) inside: bool,
}

/// The partial of a piece's image along one direction of its parameters, over the square of
/// the least weight: how long the image of a path in that direction is, a span of the
/// parameter.
struct Steepness {
    /// `None` for a degree the forms do not take.
    step: Option<Bounded3>,
    over: f64,
}

impl Steepness {
    /// The most over the piece.
    fn speed(&self) -> f64 {
        self.step
            .as_ref()
            .map_or(f64::INFINITY, |d| longest(d) / self.over * (1.0 + gamma(8)))
    }

    fn halves(self, along: ParamAxis) -> [Self; 2] {
        let over = self.over;
        let [a, b] = match self.step.map(|s| halves3(&s, along)) {
            None => [None, None],
            Some(parts) => parts.map(Some),
        };
        [Self { step: a, over }, Self { step: b, over }]
    }
}

/// An upper bound of `|f|` over the unit square: its coefficients' hull.
fn longest(f: &Bounded3) -> f64 {
    let [x, y, z] = components(f);
    let most =
        x.f.coefficients()
            .iter()
            .zip(y.f.coefficients())
            .zip(z.f.coefficients())
            .map(|((x, y), z)| (x * x + y * y + z * z).sqrt())
            .fold(0.0_f64, f64::max);
    (most + x.err + y.err + z.err) * (1.0 + gamma(8))
}

/// How much `f`'s coefficients change from one to the next along each parameter, at most.
fn variation(f: &Bernstein2) -> [f64; 2] {
    let (du, dv) = f.degrees();
    let c = f.coefficients();
    let cols = dv + 1;
    let step = |by: usize, i: usize| match (c.get(i), c.get(i + by)) {
        (Some(a), Some(b)) => (b - a).abs(),
        _ => 0.0,
    };
    let u = (0..du * cols).map(|i| step(cols, i)).fold(0.0, f64::max);
    let v = (0..c.len())
        .filter(|i| i % cols != dv)
        .map(|i| step(1, i))
        .fold(0.0, f64::max);
    #[allow(clippy::cast_precision_loss)] // degrees
    [u * du as f64, v * dv as f64]
}

impl Piece {
    /// The piece on `cell`, `n` across the net.
    pub(super) fn new(cell: Cell, n: Vec3) -> Option<Self> {
        let (p, w) = (&cell.p, &cell.w);
        if !matches!(cell.least_weight(), x if x > 0.0) {
            return None;
        }
        // exact: a cell is a power of 2 of its patch
        let [pu, pv] = cell.sizes().map(|x| 1.0 / x);
        let normal = reduced_normal(p, w.as_ref())?;
        let j = normal
            .x
            .scale(n.x)
            .add_scaled(&normal.y, n.y)
            .ok()?
            .add_scaled(&normal.z, n.z)
            .ok()?
            .scale(pu * pv);
        let partial = |d: Bounded3, wd: Option<Bounded>| -> Option<Bounded3> {
            match (w, wd) {
                (Some(w), Some(wd)) => d.mul_each(w).ok()?.sub(&p.mul_each(&wd).ok()?).ok(),
                _ => Some(d),
            }
        };
        let partials = [
            partial(p.deriv_u(), w.as_ref().map(Bounded::deriv_u))?.scale(pu),
            partial(p.deriv_v(), w.as_ref().map(Bounded::deriv_v))?.scale(pv),
        ];
        j.is_finite().then_some(Self {
            cell,
            j,
            partials,
            inside: false,
        })
    }

    /// Whether the orientation `turn` may lie in the piece: `J` that way, plus its bound, is past
    /// zero somewhere, or is not shown not to be.
    pub(super) fn may_hold(&self, turn: Turn) -> bool {
        let most = match turn {
            Turn::Along => self.j.f.max_coefficient(),
            Turn::Against => -self.j.f.min_coefficient(),
        };
        !matches!(most + self.j.err, x if x <= 0.0)
    }

    /// The orientation all of the piece is proved to have.
    pub(super) fn turn(&self) -> Option<Turn> {
        if self.j.f.min_coefficient() > self.j.err {
            Some(Turn::Along)
        } else if self.j.f.max_coefficient() < -self.j.err {
            Some(Turn::Against)
        } else {
            None
        }
    }

    /// How much `J`'s coefficients change along each parameter, at most.
    pub(super) fn varies(&self) -> [f64; 2] {
        variation(&self.j.f)
    }

    /// The parameter along which the piece's image is the longer.
    pub(super) fn longer(&self) -> ParamAxis {
        let [au, av] = &self.partials;
        let [pu, pv] = self.cell.sizes();
        if longest(au) * pu >= longest(av) * pv {
            ParamAxis::U
        } else {
            ParamAxis::V
        }
    }

    /// About the area of the piece's image, times its weights.
    pub(super) fn area(&self) -> f64 {
        let c = self.j.f.coefficients();
        #[allow(clippy::cast_precision_loss)] // coefficients
        let mean = c.iter().sum::<f64>() / c.len() as f64;
        let [pu, pv] = self.cell.sizes();
        (mean * pu * pv).abs()
    }

    /// The step of the piece's shares that moves its image by `d` across `n` (computed), from
    /// the shares `s` and `t`; `None` where the image has no area there.
    pub(super) fn step(&self, s: f64, t: f64, d: Vec3, n: Vec3) -> Option<[f64; 2]> {
        let w = self.cell.w.as_ref().map_or(1.0, |w| w.f.eval(s, t));
        let [pu, pv] = self.cell.sizes();
        let [au, av] = &self.partials;
        let at = |f: &Bounded3, by: f64| {
            let [x, y, z] = components(f).map(|c| c.f.eval(s, t) * by / (w * w));
            Vec3::new(x, y, z)
        };
        let (a, b) = (at(au, pu), at(av, pv));
        let det = n.dot(a.cross(b));
        let (ds, dt) = (n.dot(d.cross(b)) / det, n.dot(a.cross(d)) / det);
        (ds.is_finite() && dt.is_finite()).then_some([ds, dt])
    }

    pub(super) fn halves(&self, axis: ParamAxis) -> Option<[Self; 2]> {
        let [c0, c1] = self.cell.halves(axis)?;
        let [j0, j1] = halves(&self.j, axis);
        let [au, av] = &self.partials;
        let ([a0, a1], [b0, b1]) = (halves3(au, axis), halves3(av, axis));
        let part = |cell, j, partials| Self {
            cell,
            j,
            partials,
            inside: self.inside,
        };
        Some([part(c0, j0, [a0, b0]), part(c1, j1, [a1, b1])])
    }

    /// The most the image moves along a direction of the patch's parameters that grows
    /// `a u + b v` by 1, the one along which it moves the least in the piece's middle.
    fn speed_across(&self, [a, b]: [f64; 2]) -> f64 {
        let [au, av] = &self.partials;
        let at = |f: &Bounded3| {
            let [x, y, z] = components(f).map(|c| c.f.eval(0.5, 0.5));
            Vec3::new(x, y, z)
        };
        let (fu, fv) = (at(au), at(av));
        // from `(a, b)`, a unit vector, along the line it stands on
        let (straight, aside) = (fu * a + fv * b, fv * a - fu * b);
        let s = -straight.dot(aside) / aside.length_squared();
        let s = if s.is_finite() { s } else { 0.0 };
        let (du, dv) = (a - s * b, b + s * a);
        // how much it grows, for the rounding of these
        let grows = du * a + dv * b;
        let w = self.cell.least_weight();
        match au.scale(du).add(&av.scale(dv)) {
            Ok(step) if grows > 0.0 => longest(&step) / (w * w * grows) * (1.0 + gamma(12)),
            _ => f64::INFINITY,
        }
    }

    /// The partial of the image along `(1, b)`, `along` first, in the patch's parameters.
    fn steepness(&self, along: ParamAxis) -> Steepness {
        let [au, av] = &self.partials;
        let (a, o) = match along {
            ParamAxis::U => (au, av),
            ParamAxis::V => (av, au),
        };
        let at = |f: &Bounded3| {
            let [x, y, z] = components(f).map(|c| c.f.eval(0.5, 0.5));
            Vec3::new(x, y, z)
        };
        let (am, om) = (at(a), at(o));
        let b = -am.dot(om) / om.length_squared();
        let b = if b.is_finite() { b } else { 0.0 };
        let w = self.cell.least_weight();
        Steepness {
            step: a.add(&o.scale(b)).ok(),
            over: w * w,
        }
    }
}

/// `v` without its part along the unit vector `n`.
pub(super) fn flattened(v: Vec3, n: Vec3) -> Vec3 {
    v - n * v.dot(n)
}

/// The step across the slab from `b` to the nearest point of the segment from `p` to `q`.
fn toward(b: Vec3, p: Vec3, q: Vec3, n: Vec3) -> Vec3 {
    let (d, e) = (flattened(q - p, n), flattened(p - b, n));
    let t = (-e.dot(d) / d.length_squared()).clamp(0.0, 1.0);
    e + d * if t.is_finite() { t } else { 0.0 }
}

/// A piece of the boundary of `W` (module docs): the control points of its image, a line with
/// positive weights, and their error bound.
pub(super) struct Segment {
    pub(super) points: Vec<Vec3>,
    pub(super) err: f64,
}

impl Segment {
    /// About how far the image is from `b`, by its chord.
    pub(super) fn near(&self, b: Vec3, n: Vec3) -> f64 {
        match (self.points.first(), self.points.last()) {
            (Some(&p), Some(&q)) => toward(b, p, q, n).length(),
            _ => 0.0,
        }
    }

    /// Whether the image is proved farther than `r` from `b`, seen along `n`: past a line
    /// across the direction to the chord's nearest point.
    pub(super) fn clear(&self, b: Vec3, n: Vec3, r: f64) -> bool {
        let (Some(&p), Some(&q)) = (self.points.first(), self.points.last()) else {
            return false;
        };
        let d = toward(b, p, q, n);
        let Some(d) = flattened(d, n)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
        else {
            return false;
        };
        let size = self
            .points
            .iter()
            .map(|&p| (p - b).length())
            .fold(0.0_f64, f64::max);
        let slack = self.err + gamma(16) * size;
        self.points.iter().all(|&p| (p - b).dot(d) > r + slack)
    }
}

/// A stretch of one side of a piece of a union: the piece, the side's axis, whether it is the
/// high one, and its ends along the other parameter (`Part::ends`).
pub(super) type Stretch = (usize, ParamAxis, bool, u128, u128);

/// The stretches on each line of one parameter, by the line's place, each with its piece.
pub(super) type Lines = BTreeMap<u128, Vec<(u128, u128, usize)>>;

/// The boundary of the union `w` of pieces: every side, less what another piece lies against.
/// Charged before the work: each piece, and each stretch a side is held against. The pieces do
/// not overlap, so those that lie against a line from one side lie one after the other along
/// it, and a side reads only the ones it meets.
pub(super) fn boundary(w: &[Piece], budget: &mut Budget) -> Result<Vec<Stretch>> {
    charge(budget, w.len())?;
    // for each axis and end, the sides on each line, in order along it
    let mut sides: [[Lines; 2]; 2] = Default::default();
    let ends = |p: &Piece, axis: ParamAxis| {
        let (low, high) = p.cell.part(axis).ends();
        ([low, high], p.cell.part(other(axis)).ends())
    };
    for (i, piece) in w.iter().enumerate() {
        for (axis, lines) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&mut sides) {
            let (at, (a, b)) = ends(piece, axis);
            for (x, line) in at.into_iter().zip(lines) {
                line.entry(x).or_default().push((a, b, i));
            }
        }
    }
    for line in sides.iter_mut().flatten().flat_map(BTreeMap::values_mut) {
        line.sort_unstable();
    }
    let mut out = Vec::new();
    for (i, piece) in w.iter().enumerate() {
        for (axis, lines) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&sides) {
            let ([low, high], (a, b)) = ends(piece, axis);
            let [lows, highs] = lines;
            for (x, is_high, against) in [(low, false, highs), (high, true, lows)] {
                let mut from = a;
                for &(c, d, _) in met(against, x, a, b) {
                    charge(budget, 1)?;
                    if c > from {
                        out.push((i, axis, is_high, from, c));
                    }
                    from = from.max(d);
                }
                if from < b {
                    out.push((i, axis, is_high, from, b));
                }
            }
        }
    }
    Ok(out)
}

/// The stretches on the line `x` of `lines` that share more than a point with `[a, b]`, in
/// order.
pub(super) fn met(
    lines: &Lines,
    x: u128,
    a: u128,
    b: u128,
) -> impl Iterator<Item = &(u128, u128, usize)> {
    let line = lines.get(&x).map_or(&[][..], Vec::as_slice);
    let first = line.partition_point(|s| s.1 <= a);
    line.iter().skip(first).take_while(move |s| s.0 < b)
}

/// Charges `work` to the search's budget, before the work is done.
pub(super) fn charge(budget: &mut Budget, work: usize) -> Result<()> {
    budget
        .charge(work as u64)
        .map_err(|e: Exhausted| NurbsSurfaceError::Exhausted(e))
}

/// Whether every path of `along` through `pieces` is proved shorter than `zone` (module docs):
/// each piece one column, then parted into finer ones ([`COLUMN_HALVINGS`]).
pub(super) fn shallow(
    pieces: &[&Piece],
    along: ParamAxis,
    zone: f64,
    budget: &mut Budget,
) -> Result<bool> {
    let columns = |halvings: i32| {
        let mut spans = Vec::new();
        for p in pieces {
            let (lo, hi) = p.cell.part(along).ends();
            let mut parts = vec![(lo, hi, p.steepness(along))];
            for _ in 0..halvings {
                parts = parts
                    .into_iter()
                    .flat_map(|(lo, hi, s)| {
                        let m = lo + (hi - lo) / 2;
                        let [a, b] = s.halves(along);
                        [(lo, m, a), (m, hi, b)]
                    })
                    .collect();
            }
            spans.extend(parts.into_iter().map(|(lo, hi, s)| (lo, hi, s.speed())));
        }
        spans
    };
    for halvings in COLUMN_HALVINGS {
        charge(budget, pieces.len() << halvings)?;
        let path = longest_path(columns(halvings));
        if path < zone {
            return Ok(true);
        }
        // where the speed falls evenly to 0 across a piece, `n` columns read its path long by
        // one part in `n`; four times that is left before the finer reading is given up
        if path > zone * (1.0 + 4.0 / powi(2.0, halvings)) {
            return Ok(false);
        }
    }
    Ok(false)
}

/// [`shallow`] with the columns laid along the strip the pieces make in the parameters, for one
/// that lies askew: `l = a u + b v` in place of `u`, `(a, b)` across the strip, each path's
/// direction one with `l` growing by 1.
pub(super) fn shallow_across(pieces: &[&Piece], zone: f64, budget: &mut Budget) -> Result<bool> {
    charge(budget, pieces.len())?;
    // exact but for the sum with the span's number
    #[allow(clippy::cast_precision_loss)]
    let place = |x: u128| (x / u128::from(ONE)) as f64 + (x % u128::from(ONE)) as f64 / ONE as f64;
    let ends = |p: &Piece| [ParamAxis::U, ParamAxis::V].map(|a| p.cell.part(a).ends());
    let Some(from) = pieces.iter().map(|p| ends(p).map(|e| e.0)).reduce(|a, b| {
        let ([a, b], [c, d]) = (a, b);
        [a.min(c), b.min(d)]
    }) else {
        return Ok(true);
    };
    let boxes: Vec<[(f64, f64); 2]> = pieces
        .iter()
        .map(|p| {
            let ([u, v], [fu, fv]) = (ends(p), from);
            [
                (place(u.0 - fu), place(u.1 - fu)),
                (place(v.0 - fv), place(v.1 - fv)),
            ]
        })
        .collect();
    let mut sums = [0.0_f64; 6];
    for [u, v] in &boxes {
        let (x, y) = (0.5 * (u.0 + u.1), 0.5 * (v.0 + v.1));
        let w = (u.1 - u.0) * (v.1 - v.0);
        for (s, by) in sums.iter_mut().zip([1.0, x, y, x * x, x * y, y * y]) {
            *s += w * by;
        }
    }
    let [w, x, y, xx, xy, yy] = sums;
    let (xx, xy, yy) = (
        xx / w - x * x / (w * w),
        xy / w - x * y / (w * w),
        yy / w - y * y / (w * w),
    );
    let turn = 0.5 * atan2(2.0 * xy, xx - yy);
    let (a, b) = (-sin(turn), cos(turn));
    if !(a.is_finite() && b.is_finite()) {
        return Ok(false);
    }
    let mut spans: Vec<(f64, f64, f64)> = Vec::with_capacity(pieces.len());
    for (p, [u, v]) in pieces.iter().zip(&boxes) {
        let least = |k: f64, e: &(f64, f64)| (k * e.0).min(k * e.1);
        let most = |k: f64, e: &(f64, f64)| (k * e.0).max(k * e.1);
        let slack = gamma(8) * (u.1 + v.1);
        spans.push((
            least(a, u) + least(b, v) - slack,
            most(a, u) + most(b, v) + slack,
            p.speed_across([a, b]),
        ));
    }
    if !spans.iter().all(|s| s.2.is_finite()) {
        return Ok(false);
    }
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut ends: Vec<f64> = spans.iter().flat_map(|s| [s.0, s.1]).collect();
    ends.sort_by(f64::total_cmp);
    let mut over: BinaryHeap<(u64, u64)> = BinaryHeap::new();
    // from the least, so none is negative and the bits of each are in its order
    let Some(&first) = ends.first() else {
        return Ok(true);
    };
    let key = |x: f64| (x - first + 0.0).to_bits();
    let mut next = spans.iter().peekable();
    let mut total = 0.0_f64;
    for (&a, &b) in ends.iter().zip(ends.iter().skip(1)) {
        while let Some(&&(_, hi, speed)) = next.peek().filter(|s| s.0 <= a) {
            over.push(((speed + 0.0).to_bits(), key(hi)));
            next.next();
        }
        while over.peek().is_some_and(|&(_, hi)| hi <= key(a)) {
            over.pop();
        }
        if let Some(&(speed, _)) = over.peek() {
            total += (b - a) * f64::from_bits(speed);
        }
    }
    Ok(total * (1.0 + gamma(4 + 2 * ends.len())) < zone)
}

/// The sum over the columns of `spans` (from, to, speed) of the largest speed times the width,
/// a bound of a path through them.
fn longest_path(mut spans: Vec<(u128, u128, f64)>) -> f64 {
    if !spans.iter().all(|s| s.2.is_finite()) {
        return f64::INFINITY;
    }
    spans.sort_by_key(|s| s.0);
    let mut ends: Vec<u128> = spans.iter().flat_map(|s| [s.0, s.1]).collect();
    ends.sort_unstable();
    ends.dedup();
    // the spans over the current column, the fastest first (a speed is not negative, so its
    // bits are in its order)
    let mut over: BinaryHeap<(u64, u128)> = BinaryHeap::new();
    let mut next = spans.iter().peekable();
    let mut total = 0.0_f64;
    for (&a, &b) in ends.iter().zip(ends.iter().skip(1)) {
        while let Some(&&(_, hi, speed)) = next.peek().filter(|s| s.0 <= a) {
            over.push(((speed + 0.0).to_bits(), hi));
            next.next();
        }
        while over.peek().is_some_and(|&(_, hi)| hi <= a) {
            over.pop();
        }
        if let Some(&(speed, _)) = over.peek() {
            // within a span, so at most 53 bits
            #[allow(clippy::cast_precision_loss)]
            let width = (b - a) as f64 / ONE as f64;
            total += width * f64::from_bits(speed);
        }
    }
    total * (1.0 + gamma(4 + 2 * ends.len()))
}

/// The parameters to halve `piece` along, the better first. Inside the trims it is there because
/// `J` is not of one sign, and the one `J` varies along most is taken. At the trims, the one that
/// parts it from them; else, by turns for a piece with both signs (a fold that runs into a trim is
/// followed clear of it), and the longer for one with a single sign.
pub(super) fn axes(piece: &Piece, side: &mut dyn FnMut(Extent2d) -> TrimSide) -> [ParamAxis; 2] {
    let (uv, vu) = ([ParamAxis::U, ParamAxis::V], [ParamAxis::V, ParamAxis::U]);
    if piece.inside && piece.turn().is_none() {
        let [u, v] = variation(&piece.j.f);
        return if u >= v { uv } else { vu };
    }
    let mut parts = |axis: ParamAxis| {
        piece.cell.half_places(axis).is_some_and(|halves| {
            halves.into_iter().any(|at| {
                piece
                    .cell
                    .around(at)
                    .is_some_and(|b| side(b) != TrimSide::Near)
            })
        })
    };
    if parts(ParamAxis::U) {
        return uv;
    }
    if parts(ParamAxis::V) {
        return vu;
    }
    if piece.turn().is_none() {
        let [u, v] = piece.cell.sizes();
        return if u >= v { uv } else { vu };
    }
    match piece.longer() {
        ParamAxis::U => uv,
        ParamAxis::V => vu,
    }
}

/// The unit normal of the plane of the net's widest triangle on its first point, or `None`
/// for a net on a line.
fn across(points: &[[f64; 3]]) -> Option<Vec3> {
    let mut points = points.iter().map(|p| Point3::from_array(*p));
    let base = points.next()?;
    let rest = points;
    let widest = |of: &dyn Fn(Vec3) -> Vec3| {
        rest.clone()
            .map(|p| of(p - base))
            .fold((0.0_f64, Vec3::new(0.0, 0.0, 0.0)), |best, v| {
                let l = v.length_squared();
                if l > best.0 { (l, v) } else { best }
            })
    };
    let (_, far) = widest(&|d| d);
    let (_, n) = widest(&|d| far.cross(d));
    Some(n.normalized()?.as_vec())
}

/// The two ends, about `n`, of the cone of `steps`, all within a right angle of the first;
/// `None` where they are not. A zero step has no direction and none is needed of it.
fn cone(steps: impl Iterator<Item = Vec3>, n: Vec3) -> Option<[Vec3; 2]> {
    let mut found: Option<(Vec3, [Vec3; 2])> = None;
    for s in steps {
        let l = s.length();
        if l == 0.0 {
            continue;
        }
        let s = flattened(s / l, n);
        let Some((first, [lo, hi])) = &mut found else {
            found = Some((s, [s, s]));
            continue;
        };
        if !matches!(first.dot(s), x if x > gamma(32)) {
            return None;
        }
        if n.dot(lo.cross(s)) < 0.0 {
            *lo = s;
        }
        if n.dot(hi.cross(s)) > 0.0 {
            *hi = s;
        }
    }
    found.map(|f| f.1)
}

impl NurbsSurface<3> {
    /// Whether the net's steps alone prove one orientation (module docs).
    fn steps_unfolded(&self, n: Vec3) -> bool {
        if self.weights().is_some() {
            return false;
        }
        let net = self.points();
        let (rows, cols) = (net.nrows(), net.ncols());
        let points = net.points();
        let step = |i: usize, by: usize| match (points.get(i), points.get(i + by)) {
            (Some(a), Some(b)) => Point3::from_array(*b) - Point3::from_array(*a),
            _ => Vec3::new(f64::NAN, 0.0, 0.0),
        };
        let along_u = (0..rows.saturating_sub(1) * cols).map(|i| step(i, cols));
        let along_v = (0..rows * cols)
            .filter(|i| i % cols + 1 != cols)
            .map(|i| step(i, 1));
        let (Some(us), Some(vs)) = (cone(along_u, n), cone(along_v, n)) else {
            return false;
        };
        // each step is within a few roundings of its direction
        let mut sines = us
            .iter()
            .flat_map(|u| vs.iter().map(move |v| n.dot(u.cross(*v))));
        let margin = gamma(64);
        sines.clone().all(|s| s > margin) || sines.all(|s| s < -margin)
    }

    /// Whether the surface, planar to `zone`, folds over itself inside a trim by more than
    /// `zone` (module docs). `side` answers where a box of the domain lies against the trim; for
    /// the whole surface, `Inside` for each. `budget` is charged as the search goes, and before
    /// what it is charged for: each piece examined, each column read, each piece and side of a
    /// union.
    ///
    /// The places [`PlanarFold::Folds`] gives are rounded diagnostic locations, not a proof:
    /// nothing about the surface at them is certified.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Exhausted`] once `budget` runs out; [`NurbsSurfaceError::Stopped`]
    /// once `stop` is set.
    pub fn planar_fold(
        &self,
        zone: f64,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        stop: &Stop,
        budget: &mut Budget,
    ) -> Result<PlanarFold> {
        let Some(n) = self.plane_normal(zone) else {
            return Ok(PlanarFold::NotPlanar);
        };
        if self.steps_unfolded(n) {
            return Ok(PlanarFold::Unfolded);
        }
        self.planar_search(n, zone, side, stop, budget)
    }

    /// Whether the surface is planar to `zone` as [`planar_fold`](Self::planar_fold) reads it: where
    /// this is false, its answer is [`PlanarFold::NotPlanar`], and only there.
    #[must_use]
    pub fn is_planar(&self, zone: f64) -> bool {
        self.plane_normal(zone).is_some()
    }

    /// The normal of the plane the surface lies in to `zone`, if it lies in one.
    fn plane_normal(&self, zone: f64) -> Option<Vec3> {
        let clamped = [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .all(|a| self.knot_vector(a).is_clamped());
        let weighted = self
            .weights()
            .is_none_or(|w| w.points().iter().all(|&w| w > 0.0));
        if !clamped || !weighted {
            return None;
        }
        across(self.points().points()).filter(|n| matches!(self.thickness(*n), t if t < zone))
    }

    /// The search of [`Self::planar_fold`].
    fn planar_search(
        &self,
        n: Vec3,
        zone: f64,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        stop: &Stop,
        budget: &mut Budget,
    ) -> Result<PlanarFold> {
        let mut patches = Vec::new();
        for place in self.places() {
            // before the forms are made, not after
            stop.check().map_err(NurbsSurfaceError::Stopped)?;
            charge(budget, form_work(self))?;
            let Some(piece) = Piece::new(Cell::new(self.local_patch_at(place)?), n) else {
                return Ok(PlanarFold::Undecided);
            };
            patches.push(piece);
        }
        let ask = Ask {
            n,
            zone,
            stop,
            pieces: 2 * MAX_PIECES,
            // it would be undecided too
            beside: false,
        };
        Ok(match overlap(patches, &ask, side, budget)? {
            Overlap::Shallow => PlanarFold::Unfolded,
            Overlap::Folds(at) => PlanarFold::Folds(at),
            Overlap::Beside | Overlap::Open => PlanarFold::Undecided,
        })
    }
}

/// The work of one patch's forms: its control points.
pub(super) fn form_work(s: &NurbsSurface<3>) -> usize {
    (s.degree(ParamAxis::U) + 1) * (s.degree(ParamAxis::V) + 1)
}

#[cfg(test)]
mod tests {
    use scx_nurbs::KnotVector;

    use super::*;
    use crate::Net;

    fn bezier(p: usize) -> KnotVector {
        KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap()
    }

    fn whole(s: &NurbsSurface<3>) -> PlanarFold {
        let mut budget = Budget::unlimited();
        s.planar_fold(1e-5, &mut |_| TrimSide::Inside, &Stop::new(), &mut budget)
            .unwrap()
    }

    /// `x = (u - 1/2)^3 + a u`, `y = 3 v` by its control points: `J = 3 (3 (u - 1/2)^2 + a)`.
    fn stalled(a: f64) -> NurbsSurface<3> {
        let points = [0.0, 0.25, 0.0, 0.25]
            .into_iter()
            .zip([0.0, a / 3.0, 2.0 * a / 3.0, a])
            .flat_map(|(x, l)| [[x + l, 0.0, 1.0], [x + l, 3.0, 1.0]])
            .collect();
        NurbsSurface::new(bezier(3), bezier(1), Net::new(4, 2, points).unwrap(), None).unwrap()
    }

    /// At `a = 0` the Jacobian is zero on the whole line `u = 1/2` and changes no sign: no fold.
    /// Below 0 the sheet turns back between `u = 1/2 -+ sqrt(-a/3)`, by `4 (-a/3)^(3/2)`:
    /// 9.0e-6 at `a = -5.15e-4`, 1.1e-5 at `-5.9e-4`.
    #[test]
    fn a_line_where_the_sheet_stalls_is_no_fold() {
        for a in [1.0, 0.0, -1e-6, -5.15e-4] {
            assert_eq!(whole(&stalled(a)), PlanarFold::Unfolded, "a {a}");
        }
        for a in [-5.9e-4, -1e-2, -0.5] {
            let PlanarFold::Folds(at) = whole(&stalled(a)) else {
                panic!("a {a}: {:?}", whole(&stalled(a)));
            };
            let [p, q] = at.map(|p| 3.0 * (p.x - 0.5) * (p.x - 0.5) + a);
            assert!(p * q < 0.0, "a {a}: {at:?}");
        }
    }

    /// A net with a side drawn to a point, and one that is no plane.
    #[test]
    fn a_pole_does_not_fold_and_a_curved_net_is_not_asked() {
        let net = |points: Vec<[f64; 3]>| {
            NurbsSurface::new(bezier(1), bezier(1), Net::new(2, 2, points).unwrap(), None).unwrap()
        };
        let pole = net(vec![[0.0; 3], [0.0; 3], [2.0, 0.0, 0.0], [1.0, 3.0, 0.0]]);
        assert_eq!(whole(&pole), PlanarFold::Unfolded);
        let twisted = net(vec![
            [0.0; 3],
            [0.0, 3.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 3.0, 1.0],
        ]);
        assert_eq!(whole(&twisted), PlanarFold::NotPlanar);
    }

    /// A strip `y` from 0 to 1 through the given `x`, degree 1, over `knots`.
    fn strip(knots: Vec<f64>, xs: &[f64]) -> NurbsSurface<3> {
        let points = xs.iter().flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        let net = Net::new(xs.len(), 2, points.collect()).unwrap();
        NurbsSurface::new(KnotVector::new(1, knots).unwrap(), bezier(1), net, None).unwrap()
    }

    /// A fold on spans one double wide: it is found, though no parameter lies inside such a span,
    /// so the places given are rounded onto its ends, the fold line among them.
    #[test]
    fn a_fold_on_spans_with_no_parameter_inside_is_found() {
        let (a, b) = (1.0_f64.next_up(), 1.0_f64.next_up().next_up());
        for (knots, on_ends) in [(vec![0.0, 0.0, 1.0, a, a], 1), (vec![1.0, 1.0, a, b, b], 2)] {
            let ends = knots.clone();
            let got = whole(&strip(knots, &[0.0, 1.0, 0.0]));
            let PlanarFold::Folds(at) = got else {
                panic!("{ends:?}: {got:?}");
            };
            let on = at.iter().filter(|p| ends.contains(&p.x)).count();
            assert_eq!(on, on_ends, "{ends:?}: {at:?}");
        }
    }

    /// The last panel turns back 1.5e-5 over the one before it, which is `M` long: past the zone,
    /// however far the net reaches. Where the net's own rounding, `M / 2^52`, was read as `J = 0`
    /// the fold was called none at `M` = 2e9.
    #[test]
    fn a_fold_at_the_end_of_a_long_panel_is_found() {
        for m in [10.0, 1e6, 1e9, 2e9, 3e9] {
            let back = m - (m - 1.5e-5);
            assert!(back > 1.4e-5);
            let s = strip(
                vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0],
                &[0.0, 1.0, 2.0, 3.0, m, m - 1.5e-5],
            );
            let PlanarFold::Folds([a, b]) = whole(&s) else {
                panic!("M {m}: {:?}", whole(&s));
            };
            assert!(
                a.x.max(b.x) > 4.0 && a.x.min(b.x) < 4.0,
                "M {m}: {a:?} {b:?}"
            );
        }
        // and none where it turns back by less than the zone
        for m in [10.0, 1e6] {
            let s = strip(
                vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0],
                &[0.0, 1.0, 2.0, 3.0, m, m - 0.9e-5],
            );
            assert_eq!(whole(&s), PlanarFold::Unfolded, "M {m}");
        }
    }

    /// The same net over knots a few steps of the last place apart, far from 0: a span has two or
    /// four values of the parameter in it, and the answer is that of the net.
    #[test]
    fn a_narrow_interval_far_from_zero_is_read_exactly() {
        let at = powi(2.0, 30);
        // the spacing of doubles there is 2^-22
        for steps in [2.0, 4.0, 1024.0] {
            let h = steps * powi(2.0, -22);
            let knots = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0].map(|k| at + k * h).to_vec();
            for (back, folds) in [(1.5e-5, true), (0.5, true), (0.9e-5, false), (-1.0, false)] {
                let s = strip(knots.clone(), &[0.0, 1.0, 2.0, 2.0 - back]);
                let got = whole(&s);
                assert_eq!(
                    matches!(got, PlanarFold::Folds(_)),
                    folds,
                    "{steps} {back}: {got:?}"
                );
                assert!(
                    folds || got == PlanarFold::Unfolded,
                    "{steps} {back}: {got:?}"
                );
            }
        }
    }

    /// The budget is spent inside the search: a fold just at the zone, which takes many pieces and
    /// fine columns, stops within what was left.
    #[test]
    fn the_budget_ends_the_search() {
        let s = stalled(-5.5e-4);
        let run = |budget: &mut Budget| {
            s.planar_fold(1e-5, &mut |_| TrimSide::Inside, &Stop::new(), budget)
        };
        let mut all = Budget::unlimited();
        run(&mut all).unwrap();
        assert!(all.used() > 40, "{}", all.used());
        let mut some = Budget::new(all.used() / 2);
        assert!(matches!(
            run(&mut some),
            Err(NurbsSurfaceError::Exhausted(_))
        ));
        let mut enough = Budget::new(all.used());
        run(&mut enough).unwrap();
    }

    /// `(u, u v, e v)` over `[-1, 1]^2`: the net turns over at `u = 0`, where it is a line `2 e`
    /// long, or at `e = 0` a point. Its halves are wide and lie beside each other, `|y| <= |x|` on
    /// either side of `x = 0`: nothing is covered twice, and it is not called a fold. A bent
    /// strip as thick is one.
    #[test]
    fn halves_that_lie_beside_each_other_are_no_fold() {
        let zone = 1e-5;
        for e in [zone / 8.0, 0.0] {
            let points = [
                [-1.0, 1.0, -e],
                [-1.0, -1.0, e],
                [1.0, -1.0, -e],
                [1.0, 1.0, e],
            ];
            let net = Net::new(2, 2, points.to_vec()).unwrap();
            let s = NurbsSurface::new(bezier(1), bezier(1), net, None).unwrap();
            assert_eq!(whole(&s), PlanarFold::Undecided, "e {e}");
            // out to 1, back to 0.4, `e` lower at each step
            let points = [(0.0, e), (1.0, 0.0), (0.4, -e)];
            let points = points.map(|(x, z)| [[x, 0.0, z], [x, 1.0, z]]);
            let s = NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
                bezier(1),
                Net::new(3, 2, points.concat()).unwrap(),
                None,
            )
            .unwrap();
            let PlanarFold::Folds([a, b]) = whole(&s) else {
                panic!("e {e}: {:?}", whole(&s));
            };
            // the two stand over the same place, within the zone: `x` is `u`, then `1 - 0.6 (u - 1)`
            let (lo, hi) = (a.x.min(b.x), a.x.max(b.x));
            assert!((lo - (1.6 - 0.6 * hi)).abs() < zone, "{a:?} {b:?}");
            assert!((a.y - b.y).abs() < zone, "{a:?} {b:?}");
        }
    }

    /// The bent strip with the bend trimmed away: two sheets, one over the other, that the trims
    /// do not join, are not one that folds.
    #[test]
    fn sheets_joined_only_outside_the_trims_are_not_one() {
        let s = strip(vec![0.0, 0.0, 1.0, 2.0, 2.0], &[0.0, 1.0, 0.4]);
        assert!(matches!(whole(&s), PlanarFold::Folds(_)));
        let mut cut = |b: Extent2d| {
            if b.x_min() >= 0.75 && b.x_max() <= 1.25 {
                TrimSide::Outside
            } else if b.x_max() <= 0.75 || b.x_min() >= 1.25 {
                TrimSide::Inside
            } else {
                TrimSide::Near
            }
        };
        let got = s
            .planar_fold(1e-5, &mut cut, &Stop::new(), &mut Budget::unlimited())
            .unwrap();
        assert_eq!(got, PlanarFold::Undecided);
    }

    /// Rows at `X - 1`, `X`, `X` of weights 1, 3, 5, `X = 2^38 + 2^-14`: the stored `w P` stand for
    /// `X + 1/49152` and `X - 1/81920`, so the last panel turns back 3.26e-5 though its control
    /// points do not. Given as points and weights or as the products.
    #[test]
    fn a_fold_only_in_the_stored_products_is_found() {
        let x = powi(2.0, 38) + powi(2.0, -14);
        let rows = [(x - 1.0, 1.0), (x, 3.0), (x, 5.0)];
        let net = |of: &dyn Fn(f64, f64, f64) -> [f64; 3]| {
            let points = rows.map(|(x, w)| [of(x, 0.0, w), of(x, 1.0, w)]);
            Net::new(3, 2, points.concat()).unwrap()
        };
        let weights = || Net::new(3, 2, rows.map(|(_, w)| [w, w]).concat()).unwrap();
        let u = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let points = net(&|x, y, _| [x, y, 0.0]);
        let products = net(&|x, y, w| [x * w, y * w, 0.0]);
        for s in [
            NurbsSurface::new(u(), bezier(1), points, Some(weights())).unwrap(),
            NurbsSurface::from_homogeneous(u(), bezier(1), products, weights()).unwrap(),
        ] {
            let PlanarFold::Folds([a, b]) = whole(&s) else {
                panic!("{:?}", whole(&s));
            };
            assert!(a.x.max(b.x) > 1.0 && a.x.min(b.x) < 1.0, "{a:?} {b:?}");
        }
    }

    /// Two columns of `n` pieces along one line: the boundary is read in work that grows with `n`
    /// and not with its square, and stops where the budget does.
    #[test]
    fn a_long_shared_line_is_charged_as_it_is_read() {
        let s = strip(vec![0.0, 0.0, 1.0, 2.0, 2.0], &[0.0, 1.0, 2.0]);
        let n = Vec3::new(0.0, 0.0, 1.0);
        let mut w: Vec<Piece> = s
            .local_patches()
            .unwrap()
            .into_iter()
            .map(|p| Piece::new(Cell::new(p), n).unwrap())
            .collect();
        for _ in 0..9 {
            w = w
                .iter()
                .flat_map(|p| p.halves(ParamAxis::V).unwrap())
                .collect();
        }
        assert_eq!(w.len(), 1024);
        let mut all = Budget::unlimited();
        // the outline: 512 on each side, and the ends of the two columns
        assert_eq!(boundary(&w, &mut all).unwrap().len(), 2 * 512 + 4);
        assert!(all.used() <= 5 * 1024, "{}", all.used());
        for left in [10, 1100] {
            let mut some = Budget::new(left);
            assert!(matches!(
                boundary(&w, &mut some),
                Err(NurbsSurfaceError::Exhausted(_))
            ));
        }
    }

    /// The forms of a net's patches are charged before they are made: a net of 400 patches that
    /// its steps do not settle stops at the first with nothing left.
    #[test]
    fn the_first_forms_are_charged_too() {
        let mut xs: Vec<f64> = (0..=400).map(f64::from).collect();
        xs[400] = 398.5;
        let inner = (0..=400).map(f64::from);
        let knots = [0.0].into_iter().chain(inner).chain([400.0]).collect();
        let s = strip(knots, &xs);
        let mut none = Budget::new(3);
        let got = s.planar_fold(1e-5, &mut |_| TrimSide::Inside, &Stop::new(), &mut none);
        assert!(matches!(got, Err(NurbsSurfaceError::Exhausted(_))));
        assert!(matches!(whole(&s), PlanarFold::Folds(_)));
    }

    /// A strip `n` spans long that winds by 56 degrees either way, its last rows turned back by
    /// `back`, inside a box that stands off its sides. The trims lie along all of it and the fold
    /// at one end: the search spends its work at the fold.
    #[test]
    fn a_long_trimmed_strip_is_searched_at_its_fold() {
        let n = 200_u32;
        let rows = n + 3;
        let points = (0..rows)
            .flat_map(|i| (0..4).map(move |j| (i, j)))
            .map(|(i, j)| {
                let past = f64::from((i + 3).saturating_sub(rows));
                let x = f64::from(i.min(n)) - 0.3 * past;
                let side = sin(0.5 * f64::from(i));
                [x, 3.0 * side + f64::from(j) / 3.0, 1.0]
            })
            .collect();
        let ends = f64::from(n);
        let knots = (0..=n).map(f64::from);
        let knots = [0.0; 3].into_iter().chain(knots).chain([ends; 3]).collect();
        let net = Net::new(rows as usize, 4, points).unwrap();
        let s = NurbsSurface::new(KnotVector::new(3, knots).unwrap(), bezier(3), net, None);
        let mut side = |b: Extent2d| {
            let out = b.x_max() <= 0.5 || b.x_min() >= ends - 0.05;
            if out || b.y_max() <= 0.05 || b.y_min() >= 0.95 {
                TrimSide::Outside
            } else if b.x_min() >= 0.5
                && b.x_max() <= ends - 0.05
                && b.y_min() >= 0.05
                && b.y_max() <= 0.95
            {
                TrimSide::Inside
            } else {
                TrimSide::Near
            }
        };
        let mut budget = Budget::unlimited();
        let got = s
            .unwrap()
            .planar_fold(1e-5, &mut side, &Stop::new(), &mut budget)
            .unwrap();
        assert!(matches!(got, PlanarFold::Folds(_)), "{got:?}");
        assert!(budget.used() < 40_000, "{}", budget.used());
    }
}
