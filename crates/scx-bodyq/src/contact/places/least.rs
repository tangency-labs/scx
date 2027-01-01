// Written for solidcorex. Apache-2.0.
//! The least places of a distance over a box of parameters, all of them, proved.
//!
//! The distance is that of the points of an edge or a face from a [`Shape`] ([`Field::Off`]), or
//! that between the points of two edges or faces neither of which has a closed form
//! ([`Field::Apart`]). From a surface it is signed. From a point or a curve, and between two
//! points, half its square is read instead, which is smooth where the two meet.
//!
//! [`hunt`] halves the box. A piece is dropped where the distance is proved past the most asked
//! for, to rise or fall along one parameter all over it, or to curve towards 0 along some
//! direction. Where it is proved to curve away from 0 in every direction, the piece holds one least
//! place at most and Newton's steps find it.
//!
//! What is left are places where the distance has no bend to read, as over a line that touches the
//! circle below it: it grows with the fourth power there. The pieces left about such a place are
//! one [`Level`], a place known to its width. One too wide to be a place ends the hunt
//! ([`Halt::Fine`]): the list is complete or there is none.

use scx_algo::krawczyk::Invert;
use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::interval_box;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::super::exact;
use super::Work;
use super::cover::{Ground, Trimmed};
use super::knots::Over;
use super::shape::Shape;
use crate::error::BodyqError;

/// The size in millimetres below which a piece that settles nothing is not cut again.
const SMALL: f64 = 1e-8;

/// The share of a coincidence to which a piece is cut before it counts as level.
const LEVEL: f64 = 0.125;

/// The coincidences over which the distance may be level to rounding and still be one place. A
/// fourth power stays below the rounding of its slope for about the cube root of that, 1e-5 of the
/// size.
const LEVEL_MOST: f64 = 64.0;

/// Newton's most steps to a least place. Each converges quadratically in a piece where the distance
/// curves one way.
const STEPS: usize = 40;

/// The share of a face's size at which a piece of it that the zero line of the signed distance runs
/// through beside the edge of a face, with no crossing found, is given up: the edge's own pieces
/// decide there.
const SNUG: f64 = 1e-3;

/// The coincidences a piece of a crossing keeps at the least before it is given up ([`SNUG`]).
const SNUG_TOUCHES: f64 = 64.0;

const ZERO: Ivl = Ivl::new(0.0, 0.0);

/// The points of a vertex, an edge or a face by its parameters.
#[derive(Clone, Copy)]
pub(super) enum Param<'a> {
    Point(Point3),
    Curve(&'a Curve),
    Surface(&'a Surface),
}

impl Param<'_> {
    /// The number of its parameters.
    pub(super) const fn dims(&self) -> usize {
        match self {
            Self::Point(_) => 0,
            Self::Curve(_) => 1,
            Self::Surface(_) => 2,
        }
    }
}

/// A distance over parameters.
pub(super) enum Field<'a> {
    /// Of the points of `of` from `shape`.
    Off { shape: Shape, of: Param<'a> },
    /// Between the points of `a` and of `b`, the parameters of `a` first.
    Apart { a: Param<'a>, b: Param<'a> },
}

/// A point and its derivatives by `N` parameters over a box of them.
struct Jets<const N: usize> {
    p: Vec3<Ivl>,
    d: [Vec3<Ivl>; N],
    dd: [[Vec3<Ivl>; N]; N],
    /// The directions round a cone, which its points do not move along at the apex.
    way: [Option<Vec3<Ivl>>; N],
}

/// A distance over a box of parameters.
struct Values<const N: usize> {
    /// The signed distance, or half the square of the distance.
    value: Ivl,
    /// Its slopes and second derivatives; `None` where it is not smooth over the box.
    slope: Option<([Ivl; N], [[Ivl; N]; N])>,
    /// Millimetres per unit of each parameter, at most.
    pace: [f64; N],
    /// The points, for [`Field::Off`], and how far their feet on the shape lie apart at most, over
    /// how far they do.
    points: Vec3<Ivl>,
    stretch: f64,
    /// Whether their feet are all past the apex of a cone.
    past: bool,
    /// Whether the distance is proved to rise or to fall round the axis of a cone all over the box.
    /// It has no least place there then but the apex, where the slope is 0 whatever the distance
    /// does.
    rounds: bool,
}

/// A least place.
#[derive(Debug, Clone)]
pub(super) struct Low {
    /// Its parameters.
    pub(super) at: Vec<f64>,
    /// The distance there, signed as the field is.
    pub(super) value: Ivl,
    /// How far, in millimetres, the place may be from the true one.
    pub(super) loose: f64,
}

/// Why a hunt ended before it was through.
#[derive(Debug)]
pub(super) enum Halt {
    /// The budget, the stop, or a face that could not be read.
    Cut(BodyqError),
    /// A piece too small to cut settles nothing.
    Fine,
    /// The boundaries cross.
    Cross,
}

impl From<BodyqError> for Halt {
    fn from(e: BodyqError) -> Self {
        Self::Cut(e)
    }
}

/// What a hunt looks for.
#[derive(Clone, Copy)]
pub(super) struct Ask {
    /// The greatest distance asked for.
    pub(super) most: f64,
    /// The least distance from a surface asked for: the radius of what the field's points are the
    /// core of.
    pub(super) least_at: f64,
    /// The greatest signed distance asked for: past a surface there may be nothing to find.
    pub(super) above: f64,
    /// How deep two surfaces may cross and still count as touching.
    pub(super) touch: f64,
    /// The size of the smaller face.
    pub(super) size: f64,
    /// Whether the least places are wanted.
    pub(super) least: bool,
    /// Whether crossings are looked for.
    pub(super) cross: bool,
}

/// Where the parameters are cut to the faces.
pub(super) struct Room<'a, 'r> {
    /// The faces of the field's own points, with the first parameter of each.
    pub(super) own: Vec<(usize, &'r mut Trimmed<'a>)>,
    /// The face or edge of the shape.
    pub(super) foot: Option<&'r mut Ground<'a>>,
}

/// The entry `i` of `v`, 0 past its end.
fn at<T: Copy + Default, const N: usize>(v: &[T; N], i: usize) -> T {
    v.get(i).copied().unwrap_or_default()
}

/// The entry `(i, j)` of `m`, 0 past its end.
fn cell<T: Copy + Default, const N: usize>(m: &[[T; N]; N], i: usize, j: usize) -> T {
    m.get(i).and_then(|r| r.get(j)).copied().unwrap_or_default()
}

fn finite(v: Vec3<Ivl>) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

impl<const N: usize> Jets<N> {
    fn still() -> Self {
        let zero = Vec3::splat(ZERO);
        Self {
            p: zero,
            d: [zero; N],
            dd: [[zero; N]; N],
            way: [None; N],
        }
    }

    /// Adds `sign` times the points of `of`, its parameters those of `y` from `first`.
    fn add(&mut self, of: Param<'_>, sign: f64, y: &[Ivl; N], first: usize) -> Option<()> {
        let s = Ivl::from(sign);
        let zero = Vec3::splat(ZERO);
        let (p, d, dd) = match of {
            Param::Point(p) => (exact(p.to_vec()), [zero; 2], [[zero; 2]; 2]),
            Param::Curve(c) => {
                let j = c.enclose_derivs_over::<2>(at(y, first));
                let [d1, d2] = j.d;
                (j.point.to_vec(), [d1, zero], [[d2, zero], [zero; 2]])
            }
            Param::Surface(f) => {
                let (u, v) = (at(y, first), at(y, first + 1));
                let j = f.swept_jet_over(Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?)?;
                (j.p, [j.su, j.sv], [[j.suu, j.suv], [j.suv, j.svv]])
            }
        };
        let all = d.iter().chain(dd.iter().flatten());
        if !finite(p) || !all.copied().all(finite) {
            return None;
        }
        self.p = self.p + p * s;
        if let (Param::Surface(f @ Surface::Cone(c)), Some(way)) = (of, self.way.get_mut(first)) {
            // round the axis, as it is off the apex
            let v = if c.radius().mm() > 0.0 { 0.0 } else { 1.0 };
            let u = at(y, first);
            *way = Extent2d::from_bounds(u.lo, v, u.hi, v)
                .and_then(|b| f.swept_jet_over(b))
                .map(|j| j.su * s);
        }
        for (i, (di, row)) in d.iter().zip(&dd).enumerate().take(of.dims()) {
            if let Some(x) = self.d.get_mut(first + i) {
                *x = *di * s;
            }
            for (j, dij) in row.iter().enumerate().take(of.dims()) {
                if let Some(x) = self
                    .dd
                    .get_mut(first + i)
                    .and_then(|r| r.get_mut(first + j))
                {
                    *x = *dij * s;
                }
            }
        }
        Some(())
    }
}

impl Field<'_> {
    /// Whether the field is a signed distance, and not half a square.
    pub(super) fn is_signed(&self) -> bool {
        matches!(self, Self::Off { shape, .. } if shape.is_surface())
    }

    /// Whether the points of `y`, some of them maybe on the axis or the core of a round shape, are
    /// nowhere nearest to it. Its distance has a ridge there and no slope. `inside` says whether
    /// they are inside the surface.
    ///
    /// Within the tube of a sphere, a cylinder or a torus the distance from the core curves up, so
    /// what it takes from the surface's radius has no least value. About an axis, with `W` the
    /// vector from it and `rho` its length, the distance grows as `T - rho` for a smooth `T`: along
    /// the axis times the slope in a cone, and half the square of the distance from the centre over
    /// the radius for a circle or a torus. A least value along one parameter needs `rho' = T'`, and
    /// there `rho rho'' = |W'|^2 - T'^2 + W . W''`. None is where `|W'| < |T'|`, as
    /// `|rho'| <= |W'|`, and none where `|W'|^2 - T'^2 + W . W'' - rho T'' > 0`, as the distance
    /// curves down.
    fn is_ridge<const N: usize>(&self, y: &[Ivl; N], inside: bool) -> bool {
        let Self::Off { shape, of } = self else {
            return false;
        };
        let round = match *shape {
            Shape::Cone { o, a, cos, sin, .. } if inside => {
                Some((o, a, Ivl::from(sin) / Ivl::from(cos)))
            }
            Shape::Ring { o, a, big, .. } => Some((o, a, Ivl::from(1.0) / Ivl::from(big))),
            _ => None,
        };
        if let Some((o, a, k)) = round {
            let mut j = Jets::<N>::still();
            if j.add(*of, 1.0, y, 0).is_none() {
                return false;
            }
            let a = exact(a);
            let q = j.p - exact(o.to_vec());
            let across = |v: Vec3<Ivl>| v - a * v.dot(a);
            let w = across(q);
            let cone = matches!(shape, Shape::Cone { .. });
            let ridge = (0..N).any(|i| {
                let (Some(d), Some(row)) = (j.d.get(i), j.dd.get(i)) else {
                    return false;
                };
                let Some(dd) = row.get(i) else { return false };
                let (t1, t2) = if cone {
                    (d.dot(a) * k, dd.dot(a) * k)
                } else {
                    (q.dot(*d) * k, (d.norm_squared() + q.dot(*dd)) * k)
                };
                let (w1, w2) = (across(*d), across(*dd));
                let over = w1.norm_squared() - t1.square();
                over.hi < 0.0 || (over + w.dot(w2) - w.norm() * t2).lo > 0.0
            });
            if ridge || cone {
                return ridge;
            }
        }
        let Some(core) = shape.core().filter(|_| inside && shape.is_surface()) else {
            return false;
        };
        let from_core = Field::Off {
            shape: core,
            of: *of,
        };
        let values = from_core.over(y);
        let second = values.as_ref().and_then(|v| v.slope.as_ref());
        second.is_some_and(|(_, h)| curves_up(h, 1.0))
    }

    /// Whether the parameter `i` goes round a cone.
    fn turns(&self, i: usize) -> bool {
        let first = |p: &Param<'_>| matches!(p, Param::Surface(Surface::Cone(_)));
        match self {
            Self::Off { of, .. } => i == 0 && first(of),
            Self::Apart { a, b } => (i == 0 && first(a)) || (i == a.dims() && first(b)),
        }
    }

    /// The field over the box `y`, `None` where it cannot be enclosed.
    fn over<const N: usize>(&self, y: &[Ivl; N]) -> Option<Values<N>> {
        let mut j = Jets::still();
        let mut past = false;
        let (w, turn): (Vec3<Ivl>, Turn) = match self {
            Self::Off { shape, of } => {
                j.add(*of, 1.0, y, 0)?;
                if shape.is_surface() {
                    let near = shape.near(j.p);
                    past = near.is_past();
                    let Some(bend) = near.bend else {
                        return Some(Values {
                            value: near.s,
                            slope: None,
                            pace: j.pace(),
                            points: j.p,
                            stretch: f64::INFINITY,
                            past,
                            rounds: false,
                        });
                    };
                    (bend.n, Turn::Signed(near.s, bend))
                } else {
                    let Some(q) = shape.squared(j.p) else {
                        let half = shape.near(j.p).s.square() * Ivl::from(0.5);
                        return Some(Values {
                            value: half,
                            slope: None,
                            pace: j.pace(),
                            points: j.p,
                            stretch: f64::INFINITY,
                            past,
                            rounds: false,
                        });
                    };
                    (q.w, Turn::Squared(q))
                }
            }
            Self::Apart { a, b } => {
                j.add(*a, -1.0, y, 0)?;
                j.add(*b, 1.0, y, a.dims())?;
                let q = Shape::Ball {
                    o: Point3::ORIGIN,
                    r: 0.0,
                }
                .squared(j.p)?;
                (q.w, Turn::Squared(q))
            }
        };
        let slopes = j.d.map(|d| w.dot(d));
        let mut second = [[ZERO; N]; N];
        for (i, row) in second.iter_mut().enumerate() {
            for (k, x) in row.iter_mut().enumerate() {
                let (di, dk) = (j.d.get(i).copied()?, j.d.get(k).copied()?);
                let dik = j.dd.get(i).and_then(|r| r.get(k)).copied()?;
                let form = match &turn {
                    Turn::Signed(_, b) if i == k => b.along(di),
                    Turn::Signed(_, b) => b.form(di, dk),
                    Turn::Squared(q) if i == k => q.along(di),
                    Turn::Squared(q) => q.form(di, dk),
                };
                *x = form + w.dot(dik);
            }
        }
        // a point's foot is it less the distance along the normal, which turns by the bend
        let (value, stretch) = match &turn {
            Turn::Signed(s, b) => (*s, 1.0 + s.mag() * b.size()),
            Turn::Squared(q) => (q.half(), q.stretch()),
        };
        Some(Values {
            value,
            slope: Some((slopes, second)),
            pace: j.pace(),
            points: j.p,
            stretch,
            past,
            rounds: j.way.iter().flatten().any(|way| {
                let s = w.dot(*way);
                s.lo > 0.0 || s.hi < 0.0
            }),
        })
    }
}

/// How a distance turns with its point.
enum Turn {
    Signed(Ivl, super::shape::Bend),
    Squared(super::shape::Squared),
}

impl<const N: usize> Jets<N> {
    fn pace(&self) -> [f64; N] {
        self.d.map(|d| d.norm().hi)
    }
}

/// Whether the symmetric `h` times `sign` is proved positive definite: every pivot of its
/// elimination is above 0.
fn curves_up<const N: usize>(h: &[[Ivl; N]; N], sign: f64) -> bool {
    let mut m = h.map(|r| r.map(|x| x * Ivl::from(sign)));
    for k in 0..N {
        let row = m.get(k).copied().unwrap_or([ZERO; N]);
        let pivot = at(&row, k);
        if pivot.lo <= 0.0 || !pivot.is_finite() {
            return false;
        }
        for (i, r) in m.iter_mut().enumerate().skip(k + 1) {
            let a = at(&row, i);
            for (j, x) in r.iter_mut().enumerate().skip(k + 1) {
                let part = if i == j { a.square() } else { a * at(&row, j) };
                *x = *x - part / pivot;
            }
        }
    }
    true
}

/// Whether `h` times `sign` is proved to be below 0 along some direction.
fn curves_down<const N: usize>(h: &[[Ivl; N]; N], sign: f64, pace: &[f64; N]) -> bool {
    let s = Ivl::from(sign);
    if (0..N).any(|i| (cell(h, i, i) * s).hi < 0.0) {
        return true;
    }
    if N < 2 {
        return false;
    }
    // the lowest direction in the middle, by lengths and not by the parameters' own units
    let unit = |i: usize| 1.0 / at(pace, i).max(f64::MIN_POSITIVE);
    let mut mid = [[0.0; N]; N];
    for (i, r) in mid.iter_mut().enumerate() {
        for (j, x) in r.iter_mut().enumerate() {
            *x = sign * cell(h, i, j).mid() * unit(i) * unit(j);
        }
    }
    let (low, dir) = lowest(&mid);
    if low.is_nan() || low >= 0.0 {
        return false;
    }
    let dir: [f64; N] = core::array::from_fn(|i| at(&dir, i) * unit(i));
    let mut sum = ZERO;
    for i in 0..N {
        for j in i..N {
            let (x, y) = (Ivl::from(at(&dir, i)), Ivl::from(at(&dir, j)));
            let twice = Ivl::from(if i == j { 1.0 } else { 2.0 });
            let xy = if i == j { x.square() } else { x * y };
            sum = sum + cell(h, i, j) * xy * twice * s;
        }
    }
    sum.hi < 0.0
}

/// The sweeps of [`lowest`]: a matrix of 4 rows is diagonal to rounding after about 6.
const SWEEPS: usize = 16;

/// The lowest eigenvalue of the symmetric `m` and its unit eigenvector, by Jacobi's rotations.
pub(super) fn lowest<const N: usize>(m: &[[f64; N]; N]) -> (f64, [f64; N]) {
    let mut a = *m;
    let mut v = [[0.0; N]; N];
    for (i, r) in v.iter_mut().enumerate() {
        if let Some(x) = r.get_mut(i) {
            *x = 1.0;
        }
    }
    for _ in 0..SWEEPS {
        for p in 0..N {
            for q in (p + 1)..N {
                let apq = cell(&a, p, q);
                if apq == 0.0 || !apq.is_finite() {
                    continue;
                }
                let theta = (cell(&a, q, q) - cell(&a, p, p)) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                // rows, then columns, of `a`; the columns of `v` with them
                let rows = |a: &mut [[f64; N]; N]| {
                    for j in 0..N {
                        let (x, y) = (cell(a, p, j), cell(a, q, j));
                        put(a, p, j, c * x - s * y);
                        put(a, q, j, s * x + c * y);
                    }
                };
                let columns = |a: &mut [[f64; N]; N]| {
                    for i in 0..N {
                        let (x, y) = (cell(a, i, p), cell(a, i, q));
                        put(a, i, p, c * x - s * y);
                        put(a, i, q, s * x + c * y);
                    }
                };
                rows(&mut a);
                columns(&mut a);
                columns(&mut v);
            }
        }
    }
    let least = (0..N).min_by(|&i, &j| cell(&a, i, i).total_cmp(&cell(&a, j, j)));
    let k = least.unwrap_or(0);
    (cell(&a, k, k), core::array::from_fn(|i| cell(&v, i, k)))
}

fn put<const N: usize>(m: &mut [[f64; N]; N], i: usize, j: usize, x: f64) {
    if let Some(e) = m.get_mut(i).and_then(|r| r.get_mut(j)) {
        *e = x;
    }
}

/// The solution of `h x = g` for a symmetric `h`.
fn solve<const N: usize>(h: &[[f64; N]; N], g: &[f64; N]) -> Option<[f64; N]>
where
    [[f64; N]; N]: Invert,
{
    let inverse = h.inverse_of_columns()?;
    let x = inverse.map(|row| row.iter().zip(g).map(|(a, b)| a * b).sum());
    x.iter().all(|v: &f64| v.is_finite()).then_some(x)
}

/// Every least place of `field` over `over` that is no farther than `ask` says and in the faces of
/// `room`. With `ask.cross`, a crossing of the boundaries by more than a touch ends it.
///
/// A field of no parameters is one distance, which is its own least.
pub(super) fn hunt(
    field: &Field<'_>,
    over: &Over,
    ask: Ask,
    room: &mut Room<'_, '_>,
    work: &mut Work<'_>,
) -> Result<Vec<Low>, Halt> {
    let cuts = &over.cuts;
    match *over.whole.as_slice() {
        [] => hunt_in(field, [], cuts, ask, room, work),
        [a] => hunt_in(field, [a], cuts, ask, room, work),
        [a, b] => hunt_in(field, [a, b], cuts, ask, room, work),
        [a, b, c] => hunt_in(field, [a, b, c], cuts, ask, room, work),
        [a, b, c, d] => hunt_in(field, [a, b, c, d], cuts, ask, room, work),
        _ => Err(Halt::Fine),
    }
}

/// What a piece of the parameters comes to.
enum Piece {
    /// Nothing is in it that is asked for.
    Drop,
    /// One least place.
    Low(Low),
    /// It is to be cut; the distance is in the interval all over it.
    Cut(Ivl),
}

/// Pieces beside each other in which the distance is level to rounding.
struct Level<const N: usize> {
    over: [Ivl; N],
    value: Ivl,
    pace: [f64; N],
}

impl<const N: usize> Level<N> {
    /// How far apart its points may lie.
    fn width(&self) -> f64 {
        let side = |(y, pace): (&Ivl, &f64)| (y.hi - y.lo) * pace;
        self.over.iter().zip(&self.pace).map(side).sum()
    }

    /// Whether the two share a side or a corner.
    fn meets(&self, other: &Self) -> bool {
        interval_box::meets(&self.over, &other.over)
    }

    fn joined(&self, other: &Self) -> Self {
        let hull = |x: Ivl, y: Ivl| Ivl::new(x.lo.min(y.lo), x.hi.max(y.hi));
        Self {
            over: core::array::from_fn(|i| hull(at(&self.over, i), at(&other.over, i))),
            value: hull(self.value, other.value),
            pace: core::array::from_fn(|i| at(&self.pace, i).max(at(&other.pace, i))),
        }
    }

    /// The one place it is, in the middle; at the end of a parameter it reaches, as that is a
    /// vertex's or the next face's too.
    fn low(&self, whole: &[Ivl; N]) -> Low {
        let place = |(y, w): (&Ivl, &Ivl)| {
            if y.lo <= w.lo {
                w.lo
            } else if y.hi >= w.hi {
                w.hi
            } else {
                y.mid()
            }
        };
        Low {
            at: self.over.iter().zip(whole).map(place).collect(),
            value: self.value,
            loose: self.width(),
        }
    }
}

/// Adds `piece` to the level places, with those it meets as one. `None` where that is too wide for
/// a place.
fn add_level<const N: usize>(
    levels: &mut Vec<Level<N>>,
    mut piece: Level<N>,
    most: f64,
) -> Option<()> {
    while let Some(i) = levels.iter().position(|l| l.meets(&piece)) {
        piece = levels.swap_remove(i).joined(&piece);
    }
    (piece.width() <= most).then(|| levels.push(piece))
}

/// The boxes of a search between the cuts of its parameters, one at a time: the last parameter runs
/// fastest, and each runs from its end to its start.
///
/// There are as many as the product of the pieces of each parameter, 6.8 million for 50 cuts in each
/// of four, so none is made before it is asked for: a budget or a stop then ends the search at the
/// box it is at.
struct Boxes<const N: usize> {
    /// The ends of each parameter and its cuts between them, ascending.
    ends: [Vec<f64>; N],
    /// The place of the next box among the pieces of each parameter; `None` past the last.
    next: Option<[usize; N]>,
}

impl<const N: usize> Boxes<N> {
    /// The boxes of `over` between the `cuts` of each parameter; a cut that is not inside is none.
    fn new(over: [Ivl; N], cuts: &[Vec<f64>]) -> Self {
        let ends: [Vec<f64>; N] = core::array::from_fn(|i| {
            let whole = at(&over, i);
            let mut ends = vec![whole.lo, whole.hi];
            for &t in cuts.get(i).into_iter().flatten() {
                if whole.lo < t && t < whole.hi {
                    let k = ends.partition_point(|&e| e < t);
                    if ends.get(k).is_some_and(|&e| t < e) {
                        ends.insert(k, t);
                    }
                }
            }
            ends
        });
        let next = Some(core::array::from_fn(|i| Self::last(&ends, i)));
        Self { ends, next }
    }

    /// The place of the last piece of the parameter `i`.
    fn last(ends: &[Vec<f64>; N], i: usize) -> usize {
        ends.get(i).map_or(0, |e| e.len().saturating_sub(2))
    }
}

impl<const N: usize> Iterator for Boxes<N> {
    type Item = [Ivl; N];

    fn next(&mut self) -> Option<[Ivl; N]> {
        let place = self.next?;
        let piece = core::array::from_fn(|i| {
            let end = |k: usize| self.ends.get(i).and_then(|e| e.get(k)).copied();
            let k = at(&place, i);
            Ivl::new(end(k).unwrap_or_default(), end(k + 1).unwrap_or_default())
        });
        // one back in the last parameter that has a piece before it, and those after it start again
        self.next = (0..N).rev().find(|&i| at(&place, i) > 0).map(|back| {
            core::array::from_fn(|i| match i.cmp(&back) {
                core::cmp::Ordering::Less => at(&place, i),
                core::cmp::Ordering::Equal => at(&place, i) - 1,
                core::cmp::Ordering::Greater => Self::last(&self.ends, i),
            })
        });
        Some(piece)
    }
}

fn hunt_in<const N: usize>(
    field: &Field<'_>,
    over: [Ivl; N],
    cuts: &[Vec<f64>],
    ask: Ask,
    room: &mut Room<'_, '_>,
    work: &mut Work<'_>,
) -> Result<Vec<Low>, Halt>
where
    [[f64; N]; N]: Invert,
{
    let mut out = Vec::new();
    let mut levels: Vec<Level<N>> = Vec::new();
    let widest = LEVEL_MOST * ask.touch;
    let mut boxes = Boxes::new(over, cuts);
    // the halves of the box at hand: the next box is made where none is left
    let mut todo: Vec<[Ivl; N]> = Vec::new();
    while let Some(y) = todo.pop().or_else(|| boxes.next()) {
        work.charge(1)?;
        let values = field.over(&y);
        let step = match &values {
            None => Piece::Cut(Ivl::new(f64::NEG_INFINITY, f64::INFINITY)),
            Some(v) => weigh(field, &over, &y, v, ask, room, work)?,
        };
        let value = match step {
            Piece::Drop => continue,
            Piece::Low(l) => {
                out.push(l);
                continue;
            }
            Piece::Cut(value) => value,
        };
        let pace = values.map_or([1.0; N], |v| v.pace);
        let size = |i: usize| (at(&y, i).hi - at(&y, i).lo) * at(&pace, i);
        let Some(mut k) = (0..N).max_by(|&i, &j| size(i).total_cmp(&size(j))) else {
            return Err(Halt::Fine);
        };
        // round an apex the points stay and the slopes turn
        let is_apex = (0..N).any(|i| field.turns(i) && at(&pace, i) < widest);
        if ask.least && !is_apex && size(k) <= LEVEL * ask.touch && value.is_finite() {
            let piece = Level {
                over: y,
                value,
                pace,
            };
            add_level(&mut levels, piece, widest).ok_or(Halt::Fine)?;
            continue;
        }
        if size(k) <= SMALL {
            let wide = |i: &usize| (at(&y, *i).hi - at(&y, *i).lo) > SMALL;
            let round = (0..N).filter(|&i| field.turns(i)).find(wide);
            k = round.ok_or(Halt::Fine)?;
        }
        let whole = at(&y, k);
        let mid = whole.mid();
        if !(whole.lo < mid && mid < whole.hi) {
            return Err(Halt::Fine);
        }
        for half in [Ivl::new(mid, whole.hi), Ivl::new(whole.lo, mid)] {
            let mut part = y;
            if let Some(x) = part.get_mut(k) {
                *x = half;
            }
            todo.push(part);
        }
    }
    out.extend(levels.iter().map(|l| l.low(&over)));
    Ok(out)
}

/// What the piece `y` of `over` comes to, `v` the field over it.
#[allow(clippy::too_many_arguments)]
fn weigh<const N: usize>(
    field: &Field<'_>,
    over: &[Ivl; N],
    y: &[Ivl; N],
    v: &Values<N>,
    ask: Ask,
    room: &mut Room<'_, '_>,
    work: &mut Work<'_>,
) -> Result<Piece, Halt>
where
    [[f64; N]; N]: Invert,
{
    let signed = field.is_signed();
    let most = if signed {
        ask.most
    } else {
        0.5 * ask.most * ask.most
    };
    let floor = if signed { ask.least_at } else { 0.0 };
    let past = |x: Ivl| x.lo > most.min(ask.above) || x.hi < -most || x.mag() < floor;
    if v.past || past(v.value) || (!ask.least && v.value.mag() <= ask.touch) {
        return Ok(Piece::Drop);
    }
    let Some((slopes, second)) = &v.slope else {
        let drop = field.is_ridge(y, signed && v.value.hi < 0.0) || room.outside(y, v, work)?;
        return Ok(if drop {
            Piece::Drop
        } else {
            Piece::Cut(v.value)
        });
    };
    // the value and the slopes about the middle, by the mean value theorem and Taylor's
    let mid = y.map(Ivl::mid);
    work.charge(1)?;
    let (mut value, mut slopes) = (v.value, *slopes);
    if let Some(m) = field.over(&mid.map(Ivl::from))
        && let Some((g, _)) = &m.slope
    {
        let step: [Ivl; N] = core::array::from_fn(|i| at(y, i) - Ivl::from(at(&mid, i)));
        let sum = |f: &dyn Fn(usize) -> Ivl| (0..N).map(f).fold(ZERO, |s, x| s + x);
        value = value.narrowed(m.value + sum(&|i| at(&slopes, i) * at(&step, i)));
        let bow = sum(&|i| {
            sum(&|j| match i.cmp(&j) {
                core::cmp::Ordering::Less => cell(second, i, j) * at(&step, i) * at(&step, j),
                core::cmp::Ordering::Equal => {
                    cell(second, i, i) * at(&step, i).square() * Ivl::from(0.5)
                }
                core::cmp::Ordering::Greater => ZERO,
            })
        });
        value = value.narrowed(m.value + sum(&|i| at(g, i) * at(&step, i)) + bow);
        slopes = core::array::from_fn(|i| {
            let about = at(g, i) + sum(&|j| cell(second, i, j) * at(&step, j));
            at(&slopes, i).narrowed(about)
        });
    }
    if past(value) {
        return Ok(Piece::Drop);
    }
    let zero = signed && value.lo <= 0.0 && value.hi >= 0.0;
    let slopes_one_way = v.rounds || slopes.iter().any(|s| s.lo > 0.0 || s.hi < 0.0);
    if !zero && (slopes_one_way || !ask.least) {
        return Ok(Piece::Drop);
    }
    if zero && slopes_one_way && (!ask.cross || value.mag() <= ask.touch) {
        return Ok(Piece::Drop);
    }
    if room.outside(y, v, work)? {
        return Ok(Piece::Drop);
    }
    if zero && slopes_one_way {
        if crosses(field, over, y, ask, room, work)? {
            return Err(Halt::Cross);
        }
        let size = (0..N)
            .map(|i| (at(y, i).hi - at(y, i).lo) * at(&v.pace, i))
            .fold(0.0, f64::max);
        let snug = if N > 1 {
            (SNUG * ask.size).max(SNUG_TOUCHES * ask.touch)
        } else {
            ask.touch
        };
        let given_up = size <= snug;
        return Ok(if given_up {
            Piece::Drop
        } else {
            Piece::Cut(value)
        });
    }
    // what is asked for may be here: it is least where the size of the distance is
    let signs: &[f64] = if !signed || value.lo > 0.0 {
        &[1.0]
    } else if value.hi < 0.0 {
        &[-1.0]
    } else {
        &[1.0, -1.0]
    };
    if !zero && signs.iter().all(|&s| curves_down(second, s, &v.pace)) {
        return Ok(Piece::Drop);
    }
    for &sign in signs {
        if !curves_up(second, sign) {
            continue;
        }
        let Some(low) = newton(field, y, &v.pace, sign, ask.touch, work)? else {
            return Ok(Piece::Cut(value));
        };
        // the least of `sign` times the distance over the piece
        let least = if sign > 0.0 { low.value } else { -low.value };
        if signed && least.hi < -ask.touch {
            // it dips through the surface here, and is nearest to it where it passes
            return if !ask.cross {
                Ok(Piece::Drop)
            } else if crosses(field, over, y, ask, room, work)? {
                Err(Halt::Cross)
            } else {
                Ok(Piece::Cut(value))
            };
        }
        let kept = ask.least && least.lo <= most && least.hi >= floor;
        return Ok(if kept { Piece::Low(low) } else { Piece::Drop });
    }
    Ok(Piece::Cut(value))
}

/// The one place in `y` where the slopes are 0, `sign` times the field proved to curve up all over
/// it. `None` where Newton's steps leave `y` or do not settle to `touch`.
fn newton<const N: usize>(
    field: &Field<'_>,
    y: &[Ivl; N],
    pace: &[f64; N],
    sign: f64,
    touch: f64,
    work: &mut Work<'_>,
) -> Result<Option<Low>, Halt>
where
    [[f64; N]; N]: Invert,
{
    let mut p = y.map(Ivl::mid);
    let mut last = f64::INFINITY;
    for _ in 0..STEPS {
        work.charge(1)?;
        let Some(v) = field.over(&p.map(Ivl::from)) else {
            return Ok(None);
        };
        let Some((g, h)) = &v.slope else {
            return Ok(None);
        };
        let h = h.map(|r| r.map(Ivl::mid));
        let Some(step) = solve(&h, &g.map(Ivl::mid)) else {
            return Ok(None);
        };
        let size = (0..N)
            .map(|i| (at(&step, i) * at(pace, i)).abs())
            .fold(0.0, f64::max);
        // the steps no longer shrink: this is the place to rounding, or they jump to and fro over
        // it, as they do from about as far beside it as the distance is long
        if N == 0 || size == 0.0 || size >= 0.5 * last {
            let doubt = solve(&h, &g.map(Ivl::mag)).map_or(f64::INFINITY, |d| {
                (0..N).map(|i| (at(&d, i) * at(pace, i)).abs()).sum()
            });
            let loose = 2.0 * (doubt + size);
            if loose > touch {
                return Ok(None);
            }
            // a function that curves up is above its tangent plane
            let below = (0..N).fold(ZERO, |s, i| {
                let w = at(y, i).hi - at(y, i).lo;
                s + Ivl::from(at(g, i).mag()) * Ivl::from(w)
            });
            let value = if sign > 0.0 {
                Ivl::new((v.value - below).lo, v.value.hi)
            } else {
                Ivl::new(v.value.lo, (v.value + below).hi)
            };
            return Ok(Some(Low {
                at: p.to_vec(),
                value,
                loose,
            }));
        }
        last = size;
        let unsure = solve(&h, &g.map(|x| x.hi - x.lo)).unwrap_or([0.0; N]);
        for (((x, d), side), by) in p.iter_mut().zip(&step).zip(y).zip(unsure) {
            let next = *x - d;
            // a place on the side the piece shares with the next one belongs to both, and so does
            // one that rounding cannot tell from it
            let slack = 1e-9 * (side.hi - side.lo) + 2.0 * by.abs();
            if next < side.lo - slack || next > side.hi + slack || next.is_nan() {
                return Ok(None);
            }
            *x = next.clamp(side.lo, side.hi);
        }
    }
    Ok(None)
}

/// Whether the zero of the signed `field` in `y` is a crossing of the two boundaries: a place
/// inside both, with places inside both on either side of it that are more than a touch from the
/// surface.
fn crosses<const N: usize>(
    field: &Field<'_>,
    over: &[Ivl; N],
    y: &[Ivl; N],
    ask: Ask,
    room: &mut Room<'_, '_>,
    work: &mut Work<'_>,
) -> Result<bool, Halt> {
    let mut p = y.map(Ivl::mid);
    let mut down = [0.0; N];
    for _ in 0..8 {
        work.charge(1)?;
        let Some(v) = field.over(&p.map(Ivl::from)) else {
            return Ok(false);
        };
        let Some((g, _)) = &v.slope else {
            return Ok(false);
        };
        // the step by lengths, as the parameters have units of their own
        let by: [f64; N] = core::array::from_fn(|i| {
            let w = at(&v.pace, i).max(f64::MIN_POSITIVE);
            at(g, i).mid() / (w * w)
        });
        let rise: f64 = by.iter().zip(g).map(|(b, g)| b * g.mid()).sum();
        if rise.is_nan() || rise <= 0.0 {
            return Ok(false);
        }
        down = by.map(|b| b / rise);
        let s = v.value.mid();
        for ((x, d), side) in p.iter_mut().zip(&down).zip(y) {
            *x = (*x - s * d).clamp(side.lo, side.hi);
        }
    }
    let zero = field.over(&p.map(Ivl::from));
    if !zero.is_some_and(|v| v.value.mag() <= 0.5 * ask.touch) || !room.holds(field, &p, work)? {
        return Ok(false);
    }
    for way in [2.0 * ask.touch, -2.0 * ask.touch] {
        let q: [f64; N] = core::array::from_fn(|i| at(&p, i) + way * at(&down, i));
        let inside = q
            .iter()
            .zip(over)
            .all(|(x, side)| side.lo <= *x && *x <= side.hi);
        let Some(v) = field.over(&q.map(Ivl::from)) else {
            return Ok(false);
        };
        let past = if way > 0.0 {
            v.value.lo > ask.touch
        } else {
            v.value.hi < -ask.touch
        };
        if !(inside && past && room.holds(field, &q, work)?) {
            return Ok(false);
        }
    }
    Ok(true)
}

impl Room<'_, '_> {
    /// Whether no point of the piece `y` is a point of both faces with its foot in the other: it
    /// lies outside the face of its own points, or all its feet lie outside the face of the shape.
    fn outside<const N: usize>(
        &mut self,
        y: &[Ivl; N],
        v: &Values<N>,
        work: &mut Work<'_>,
    ) -> Result<bool, Halt> {
        for (first, face) in &mut self.own {
            let (u, w) = (at(y, *first), at(y, *first + 1));
            if face.is_clear_of(Extent2d::from_bounds(u.lo, w.lo, u.hi, w.hi)) {
                return Ok(true);
            }
        }
        let Some(foot) = &mut self.foot else {
            return Ok(false);
        };
        // the feet of the points of a ball lie in a ball about its middle's foot
        let p = Point3::new(v.points.x.mid(), v.points.y.mid(), v.points.z.mid());
        let half = (v.points - exact(p.to_vec())).norm().hi;
        let reach = half * v.stretch;
        if !reach.is_finite() {
            return Ok(false);
        }
        Ok(foot.side_within(p, reach, work)? == Some(false))
    }

    /// Whether the point at the parameters `y` is inside its own face and its foot inside the
    /// shape's.
    fn holds<const N: usize>(
        &mut self,
        field: &Field<'_>,
        y: &[f64; N],
        work: &mut Work<'_>,
    ) -> Result<bool, Halt> {
        for (first, face) in &mut self.own {
            if !face.is_inside_uv(Point2::new(at(y, *first), at(y, *first + 1))) {
                return Ok(false);
            }
        }
        let Some(foot) = &mut self.foot else {
            return Ok(true);
        };
        let Some(v) = field.over(&y.map(Ivl::from)) else {
            return Ok(false);
        };
        let p = Point3::new(v.points.x.mid(), v.points.y.mid(), v.points.z.mid());
        Ok(foot.is_inside(p, 0.0, work)?)
    }
}

#[cfg(test)]
mod tests {
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_surface::Plane;

    use super::*;

    /// All pieces of `over` between the `cuts` at once, each cut in turn through every piece: what a
    /// search held before it began, and took from the end.
    fn all_at_once<const N: usize>(over: [Ivl; N], cuts: &[Vec<f64>]) -> Vec<[Ivl; N]> {
        let mut out = vec![over];
        for (i, cuts) in cuts.iter().enumerate() {
            for &t in cuts {
                let mut next = Vec::new();
                for y in out {
                    if y[i].lo < t && t < y[i].hi {
                        let [mut low, mut high] = [y, y];
                        low[i] = Ivl::new(y[i].lo, t);
                        high[i] = Ivl::new(t, y[i].hi);
                        next.extend([low, high]);
                    } else {
                        next.push(y);
                    }
                }
                out = next;
            }
        }
        out.reverse();
        out
    }

    #[test]
    fn boxes_are_all_the_pieces_in_the_order_they_were_taken() {
        fn check<const N: usize>(over: [Ivl; N], cuts: &[Vec<f64>], count: usize) {
            let got: Vec<_> = Boxes::new(over, cuts).collect();
            assert_eq!(got, all_at_once(over, cuts));
            assert_eq!(got.len(), count);
        }
        // out of order, twice, on an end, outside and no number
        let odd = vec![0.7, 0.2, 0.2, 0.0, 1.0, -3.0, 5.0, f64::NAN, 0.5];
        let unit = Ivl::new(0.0, 1.0);
        let other = Ivl::new(-2.0, 3.0);
        check([], &[], 1);
        check([unit], &[Vec::new()], 1);
        check([unit], std::slice::from_ref(&odd), 4);
        check([other, unit], &[vec![0.5], odd.clone()], 8);
        check([unit, Ivl::new(4.0, 4.0)], &[odd.clone(), vec![4.0]], 4);
        check(
            [unit, other, unit, other],
            &[odd.clone(), vec![1.0], Vec::new(), odd],
            // the last holds 0, 0.2, 0.5, 0.7 and 1 inside
            4 * 2 * 6,
        );
    }

    /// 1000 cuts in each of four parameters are 1e12 boxes. A search with no work left, or one that
    /// is stopped, ends without them, and one with work for ten looks at ten.
    #[test]
    fn a_search_ends_before_its_boxes_are_made() {
        let flat = |z: f64| {
            let o = Point3::new(0.0, 0.0, z);
            Surface::Plane(Plane::new(Frame::new(o, Vec3::Z, Vec3::X).unwrap()))
        };
        let (low, high) = (flat(0.0), flat(1.0));
        let field = Field::Apart {
            a: Param::Surface(&low),
            b: Param::Surface(&high),
        };
        let cuts: Vec<f64> = (1..=1000).map(f64::from).collect();
        let over = Over {
            whole: vec![Ivl::new(0.0, 1001.0); 4],
            cuts: vec![cuts; 4],
        };
        let ask = Ask {
            most: 0.5,
            least_at: 0.0,
            above: f64::INFINITY,
            touch: 1e-5,
            size: 1001.0,
            least: true,
            cross: false,
        };
        let run = |limit: u64, stopped: bool| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            if stopped {
                stop.set();
            }
            let mut work = Work {
                budget: &mut budget,
                stop: &stop,
            };
            let mut room = Room {
                own: Vec::new(),
                foot: None,
            };
            match hunt(&field, &over, ask, &mut room, &mut work) {
                Err(Halt::Cut(e)) => e,
                other => panic!("{other:?}"),
            }
        };
        for limit in [0, 10] {
            assert_eq!(run(limit, false), BodyqError::Exhausted { limit });
        }
        assert_eq!(run(10, true), BodyqError::Cancelled);
    }
}
