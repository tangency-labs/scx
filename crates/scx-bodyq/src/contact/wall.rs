// Written for solidcorex. Apache-2.0.
//! Wall bounds: how near a cylinder's or a cone's face comes to a ball, a ring, a circle, a straight edge or
//! another such face, worked out once for the two whole faces, whatever the lean between their axes.
//!
//! Where two round faces nearly share an axis, a whole circle or ruling of points is almost as near as the
//! nearest, and cells part only once they are smaller than the gap asked for: a rod leaned by 1e-9 in a ring took
//! millions of them (row PF14358). Nothing here is cut for how nearly the axes agree.
//!
//! **The side.** The wall `rho = r + k h` about a line (`k = 0` a cylinder), `rho` and `h` a point's distance from
//! the line and its height along it, has the side `D(p) = (rho - r - k h) / sqrt(1 + k^2)`. Its gradient has length
//! 1 where it has one, so `D` is 1-Lipschitz, and it is 0 on the wall: every point of the wall is at least `|D(p)|`
//! from `p`. `rho` is convex and `h` linear, so `D` is convex.
//!
//! - **A tube** (a ball, a ring torus or an exact circle: points at `t` from a spine) whose spine keeps `D >= d`, or
//!   `D <= -d`, is at least `d - t` from the wall. For a point `D` is read; for a circle its least and greatest
//!   are split for, as below.
//! - **A straight edge**: `-D` is least at an end of it, and `D` at least the lesser end's less what it may sag
//!   between them, as below.
//! - **A wall inside another**: it is made of stretches between its two end circles, so `-D` of the outer is least on
//!   one of them.
//! - **A wall round another**, for an inner one that reaches out of it: `D` of the inner, along each stretch of the
//!   outer, is at least the lesser end's less `K^2 L^2 / (8 m^3 sqrt(1 + k^2))`, for its height `L`, `m` the least
//!   `rho` on it, and `K` the turning `z . (q x d)` about the inner axis of `d`, its way by the height, the same
//!   all along a line: `rho'' = K^2 / rho^3`. `m` is at least the outer's least radius times the cosine between the
//!   axes, less how far its axis lies from the inner one beside the face. Over the outer's stretches `K` is linear in the unit vector out to the
//!   stretch, which bounds it, and it is 0 for one axis.
//! - **A flat face** comes nearest at its edge: inside the wall because `-D` is concave over it, so least on what
//!   bounds it; outside it because the way from a point of the plane on the wall's axis, proved off the face and
//!   with `D` less there than on the face's edges, crosses an edge before it reaches a point of the face, and a
//!   convex `D` that has grown on a line goes on growing. (`D` is `-(r + k h) / sqrt(1 + k^2)` there, below 0 on
//!   the nappe; past the apex it is above 0, and is compared.)
//! - **Two cylinders beside each other**: their points are at the radii from stretches of their axes, which are at
//!   least `min n . (b - a)` apart over the pairs of ends, for any unit `n`. The nearest points of two stretches are
//!   an end and its foot or two points whose join is square to both, so the best of those five directions is exact.
//!
//! **A circle against a wall.** `rho^2` at the angle `u` is `a0 + a1 cos u + b1 sin u + a2 cos 2u + b2 sin 2u`, and
//! `h` is `h0 + a cos u + b sin u`. The least of `D` or of `-D` is proved by a best-first split of `u`: on an arc of
//! half width `w`, the second-order expansion at its middle less `T w^3 / 6`, `T` bounding the third derivative, and
//! the value there less the circle's radius times `w` (1-Lipschitz), which is what closes it where `rho` comes to 0.
//! With `F = rho^2`, `rho''' = F'''/2 rho - 3 F' F''/4 rho^3 + 3 F'^3/8 rho^5`, so for the least `g` of `rho` on the arc
//! `|F'''|/2g + 3 |F'| |F''|/4g^3 + 3 |F'|^3/8g^5` bounds it, each derivative of `F` by its greatest over the turn.
//! For axes that agree but for a hair, all the waves are a hair too, and the first arcs close it.

use core::f64::consts::PI;
use std::collections::BinaryHeap;

use scx_brep::{Edge, EdgeShape, Face, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;

use super::tube::{ARCS_A_UNIT, Arc, Circle, Spine, Tube};
use super::{ROUND, proved_gap};
use crate::error::{BodyqDefect, BodyqError};

/// The arcs a split starts from.
const START: usize = 16;

/// The arcs a split makes at most. Its bound closes with the cube of an arc, so it ends long before; cut off, the
/// least lower bound held is still one.
const MOST: usize = 4096;

/// What the coordinates read are rounded by, times their size.
const SLACK: f64 = 64.0 * f64::EPSILON;

/// A cylinder's or cone's face: `rho = r + k h` about the line through `o` along the unit `z`, between two heights.
#[derive(Clone, Copy)]
pub(super) struct Wall {
    o: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    r: f64,
    k: f64,
    over: [f64; 2],
}

impl Wall {
    /// The wall `face` lies on, over its heights; `None` for another kind, or a face without a finite reach.
    pub(super) fn of(face: Face<'_>) -> Option<Self> {
        let (frame, sense, r, k) = match face.surface() {
            Surface::Cylinder(c) => (c.frame(), c.sense(), c.radius(), 0.0),
            Surface::Cone(c) => (c.frame(), c.sense(), c.radius(), c.slope()),
            _ => return None,
        };
        let uv = face.uv_cover()?;
        // (heights run along the frame's z in the sense's sign)
        Self::new(frame, sense.sign(), r.mm(), k, [uv.y_min(), uv.y_max()])
    }

    fn new(frame: &Frame, sign: f64, r: f64, k: f64, over: [f64; 2]) -> Option<Self> {
        let w = Self {
            o: frame.origin(),
            x: frame.x().as_vec(),
            y: frame.y().as_vec(),
            z: frame.z().as_vec() * sign,
            r,
            k,
            over,
        };
        w.scale().is_finite().then_some(w)
    }

    /// The part of `w` square to the axis, taken off twice: from far along the axis the first leaves the rounding
    /// of all that way.
    fn across(&self, w: Vec3) -> Vec3 {
        let once = w - self.z * w.dot(self.z);
        once - self.z * once.dot(self.z)
    }

    /// `D(p)` (see the module note).
    fn side(&self, p: Point3) -> f64 {
        let w = p - self.o;
        (self.across(w).length() - self.r - self.k * w.dot(self.z)) / fmath::hypot(1.0, self.k)
    }

    /// The axis at the face's two ends.
    fn ends(&self) -> [Point3; 2] {
        self.over.map(|h| self.o + self.z * h)
    }

    /// The circles the face ends at.
    fn rims(&self) -> [Circle; 2] {
        self.over.map(|h| Circle {
            o: self.o + self.z * h,
            x: self.x,
            y: self.y,
            z: self.z,
            r: (self.r + self.k * h).max(0.0),
        })
    }

    /// The nearest point of the whole wall to `p`: one of a circle of them for `p` on the axis.
    fn foot(&self, p: Point3) -> Point3 {
        let out = self
            .across(p - self.o)
            .normalized()
            .map_or(self.x, UnitVec3::as_vec);
        p - (out - self.z * self.k) * (self.side(p) / fmath::hypot(1.0, self.k))
    }

    /// How far `D` may fall under its lesser end along the straight stretch between two points (see the module
    /// note); `None` where the stretch may reach the axis.
    fn sag_along(&self, [p, q]: [Point3; 2]) -> Option<f64> {
        let (a, b) = (self.across(p - self.o), self.across(q - self.o));
        let way = b - a;
        // the stretch's point nearest the axis, and how far all of it is along the way there
        let t = (-a.dot(way) / way.dot(way)).clamp(0.0, 1.0);
        let n = (a + way * if t.is_finite() { t } else { 0.0 }).normalized()?;
        let round = SLACK * (self.scale() + p.to_vec().max_dimension().abs() + p.distance(q));
        let m = a.dot(n.as_vec()).min(b.dot(n.as_vec())) - round;
        if m.is_nan() || m <= 0.0 {
            return None;
        }
        let turn = a.cross(way).length() + round * (a.length() + way.length());
        Some(fall(turn, m, self.k))
    }

    /// How large the numbers read of it are.
    fn scale(&self) -> f64 {
        let [a, b] = self.over;
        let far = a.abs().max(b.abs());
        self.o.to_vec().max_dimension().abs() + self.r + (1.0 + self.k.abs()) * far
    }
}

/// A lower bound on how near two faces or edges come, and a point beside which they come that near.
#[derive(Clone, Copy, Debug)]
pub(super) struct Close {
    pub(super) gap: f64,
    /// On the wall, or on the edge that comes nearest it. A place to look for the nearest pair, not one of it.
    pub(super) at: Point3,
}

impl Close {
    /// Less `by`; `None` where nothing above 0 is left.
    fn less(self, by: f64) -> Option<Self> {
        let gap = self.gap - by;
        (gap > 0.0).then_some(Self { gap, ..self })
    }
}

/// What bounds a flat face, or an edge alone.
#[derive(Clone, Copy)]
pub(super) enum Rim {
    /// The whole circle, for an arc of it too.
    Circle(Circle),
    Line([Point3; 2]),
}

impl Rim {
    fn scale(&self) -> f64 {
        match self {
            Self::Circle(k) => k.scale(),
            Self::Line(ends) => {
                let [a, b] = ends.map(|p| p.to_vec().max_dimension().abs());
                a.max(b)
            }
        }
    }

    /// A bound under `sign D` of `w` over it, by one point and its reach from there.
    fn about(&self, w: &Wall, sign: f64) -> f64 {
        match self {
            Self::Circle(k) => sign * w.side(k.o) - k.r,
            Self::Line([p, q]) => (sign * w.side(*p)).max(sign * w.side(*q)) - p.distance(*q),
        }
    }

    /// A lower bound on `sign D` of `w` over it, and a point as near to rounding.
    fn least(
        &self,
        w: &Wall,
        sign: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Close>, BodyqError> {
        match self {
            Self::Circle(k) => least_side(k, w, sign, budget, stop),
            Self::Line(ends) => {
                let sag = if sign < 0.0 {
                    Some(0.0)
                } else {
                    w.sag_along(*ends)
                };
                let [p, q] = ends.map(|at| Close {
                    gap: sign * w.side(at),
                    at,
                });
                let least = if q.gap < p.gap { q } else { p };
                Ok(sag.and_then(|s| least.less(s)))
            }
        }
    }
}

/// A flat face by what bounds it: each edge a circle's or straight, its trim no farther off than `off`.
pub(super) struct Flat<'a> {
    face: Face<'a>,
    rims: Vec<Rim>,
    off: f64,
}

impl<'a> Flat<'a> {
    /// `None` for a face with another edge, or one not proved to lie near its trim. Charged for its edges.
    ///
    /// # Errors
    /// The budget's and the stop's.
    pub(super) fn of(
        face: Face<'a>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, BodyqError> {
        let (mut rims, mut off) = (Vec::new(), 0.0_f64);
        for (i, u) in face.uses().enumerate() {
            if (i as u64).is_multiple_of(ARCS_A_UNIT) {
                stop.check()?;
                budget.charge(1)?;
            }
            let (Some(gap), Some(rim)) = (proved_gap(u), rim_of(u.edge())) else {
                return Ok(None);
            };
            off = off.max(gap);
            rims.push(rim);
        }
        Ok((!rims.is_empty()).then_some(Self { face, rims, off }))
    }

    /// `D` at the plane's point on the axis of `w`, where that is proved outside the face. The face's region and each
    /// step of the look for the side are paid for first: they grow with the face's edges.
    ///
    /// # Errors
    /// The budget's and the stop's, and the region's where it cannot be read.
    fn axis_side(
        &self,
        w: &Wall,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BodyqError> {
        let Some((over, d)) = self.axis_cell(w) else {
            return Ok(None);
        };
        let face = self.face;
        face.read_region_within(budget, stop).map_err(|e| match e {
            CurveError::Exhausted(x) => BodyqError::of_budget(x),
            CurveError::Stopped => BodyqError::Cancelled,
            _ => BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }),
        })?;
        let side = face.side_of_cell_by(over, |units| -> Result<(), BodyqError> {
            budget.charge(units)?;
            #[cfg(test)]
            tests::sets_the_stop(stop, budget.used());
            Ok(stop.check()?)
        })?;
        Ok((side == Some(UvSide::Outside)).then_some(d))
    }

    /// The cell of the plane that holds its point on the axis of `w`, and the most `D` is there; `None` where the
    /// plane runs along the axis.
    fn axis_cell(&self, w: &Wall) -> Option<(Extent2d, f64)> {
        let Surface::Plane(s) = self.face.surface() else {
            return None;
        };
        let (at, n) = (s.frame(), s.frame().z().as_vec());
        let lean = n.dot(w.z);
        if lean.abs() <= ROUND.sqrt() {
            return None;
        }
        let along = (at.origin() - w.o).dot(n) / lean;
        let p = w.o + w.z * along;
        let size = at.origin().to_vec().max_dimension().abs() + w.scale() + along.abs();
        let pad = SLACK * size / (lean * lean);
        let d = p - at.origin();
        let (u, v) = (d.dot(at.x().as_vec()), d.dot(at.y().as_vec()));
        let over = Extent2d::from_bounds(u - pad, v - pad, u + pad, v + pad)?;
        // (a point this near the face's edge is not told outside it, so the pad is all `D` may be off by)
        Some((over, w.side(p) + pad))
    }
}

/// `edge` as a [`Rim`]; `None` for another curve.
pub(super) fn rim_of(edge: Edge<'_>) -> Option<Rim> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    match curve {
        Curve::Circle(k) => Some(Rim::Circle(Circle::of(k)?)),
        Curve::Line(l) => Some(Rim::Line(
            [interval.min(), interval.max()].map(|t| l.point(t)),
        )),
        _ => None,
    }
}

/// How near `t` comes to `w`; `None` where nothing above 0 is found.
///
/// # Errors
/// The budget's and the stop's.
pub(super) fn tube_to_wall(
    t: &Tube,
    w: &Wall,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Close>, BodyqError> {
    let (near, scale) = match &t.spine {
        Spine::Point(p) => {
            let gap = w.side(*p).abs();
            let scale = p.to_vec().max_dimension().abs() + w.scale();
            (Some(Close { gap, at: *p }), scale)
        }
        Spine::Circle(k) => {
            let sign = if w.side(k.point(0.0)) < 0.0 {
                -1.0
            } else {
                1.0
            };
            (least_side(k, w, sign, budget, stop)?, k.scale() + w.scale())
        }
    };
    Ok(near
        .and_then(|c| c.less(t.r + SLACK * (scale + t.r)))
        .map(|c| Close {
            at: w.foot(c.at),
            ..c
        }))
}

/// How near an edge comes to `w`; `None` where nothing above 0 is found.
///
/// # Errors
/// The budget's and the stop's.
pub(super) fn rim_to_wall(
    rim: &Rim,
    w: &Wall,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Close>, BodyqError> {
    let slack = SLACK * (rim.scale() + w.scale());
    let at = match rim {
        Rim::Circle(k) => k.point(0.0),
        Rim::Line([p, _]) => *p,
    };
    let sign = if w.side(at) < 0.0 { -1.0 } else { 1.0 };
    Ok(rim
        .least(w, sign, budget, stop)?
        .and_then(|c| c.less(slack)))
}

/// How near a flat face comes to `w`; `None` where nothing above 0 is found.
///
/// # Errors
/// The budget's and the stop's.
pub(super) fn flat_to_wall(
    flat: &Flat<'_>,
    w: &Wall,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Close>, BodyqError> {
    let first = match flat.rims.first() {
        Some(Rim::Circle(k)) => k.point(0.0),
        Some(Rim::Line([p, _])) => *p,
        None => return Ok(None),
    };
    let sign = if w.side(first) < 0.0 { -1.0 } else { 1.0 };
    let least = least_of_rims(&flat.rims, w, sign, budget, stop)?;
    let Some(c) = least.and_then(|c| c.less(flat.off)) else {
        return Ok(None);
    };
    if sign > 0.0 && !flat.axis_side(w, budget, stop)?.is_some_and(|d| d <= c.gap) {
        return Ok(None);
    }
    Ok(Some(c))
}

/// How near two walls come; `None` where nothing above 0 is found.
///
/// # Errors
/// The budget's and the stop's.
pub(super) fn wall_to_wall(
    a: &Wall,
    b: &Wall,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Close>, BodyqError> {
    let mut best = None::<Close>;
    let mut keep = |c: Option<Close>| {
        if let Some(c) = c
            && best.is_none_or(|b| c.gap > b.gap)
        {
            best = Some(c);
        }
    };
    if a.k == 0.0 && b.k == 0.0 {
        keep(apart(a, b).less(a.r + b.r + SLACK * (a.scale() + b.scale())));
    }
    for (inner, outer) in [(a, b), (b, a)] {
        let rims = |w: &Wall| w.rims().map(Rim::Circle);
        keep(least_of_rims(&rims(inner), outer, -1.0, budget, stop)?);
        if let Some(sag) = sag(outer, inner) {
            let least = least_of_rims(&rims(outer), inner, 1.0, budget, stop)?;
            keep(least.and_then(|c| c.less(sag)));
        }
    }
    Ok(best)
}

/// The least of `sign D` of `w` over `rims`, less the rounding. One whose bound about a point of it is past the
/// least found is not split.
///
/// Gathering pays a unit for each block of [`ARCS_A_UNIT`] rims. The sort pays for its comparisons at the same rate,
/// and the walk a unit for each block after the first: a face of few rims has both in the gathering's unit.
///
/// # Errors
/// The budget's and the stop's.
fn least_of_rims(
    rims: &[Rim],
    w: &Wall,
    sign: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Close>, BodyqError> {
    let mut order = Vec::with_capacity(rims.len());
    let mut scale = 0.0_f64;
    for (i, rim) in rims.iter().enumerate() {
        if (i as u64).is_multiple_of(ARCS_A_UNIT) {
            stop.check()?;
            budget.charge(1)?;
        }
        scale = scale.max(rim.scale());
        order.push((rim.about(w, sign), rim));
    }
    let levels = u64::from(order.len().checked_ilog2().unwrap_or(0)) + 1;
    budget.charge(order.len() as u64 * levels / ARCS_A_UNIT)?;
    stop.check()?;
    order.sort_by(|(a, _), (b, _)| a.total_cmp(b));
    stop.check()?;
    let mut least = None::<Close>;
    for (i, (about, rim)) in order.into_iter().enumerate() {
        if i > 0 && (i as u64).is_multiple_of(ARCS_A_UNIT) {
            stop.check()?;
            budget.charge(1)?;
        }
        if least.is_some_and(|l| about >= l.gap) {
            break;
        }
        let Some(c) = rim.least(w, sign, budget, stop)? else {
            return Ok(None);
        };
        if least.is_none_or(|l| c.gap < l.gap) {
            least = Some(c);
        }
    }
    Ok(least.and_then(|c| c.less(SLACK * (scale + w.scale()))))
}

/// How far `D` of `inner` may fall, along a stretch of `outer` between its end circles, under its lesser end (see
/// the module note); `None` where the stretches may reach the inner axis.
fn sag(outer: &Wall, inner: &Wall) -> Option<f64> {
    let [h0, h1] = outer.over;
    let [off0, off1] = outer.ends().map(|p| inner.across(p - inner.o).length());
    let [r0, r1] = outer.rims().map(|k| k.r);
    let lean = outer.z.dot(inner.z).abs() * (1.0 - SLACK);
    let m = r0.min(r1) * lean - off0.max(off1) - SLACK * (outer.scale() + inner.scale());
    if m.is_nan() || m <= 0.0 {
        return None;
    }
    // a stretch goes from `o + r n` along `k n + z`, by the height
    let w = outer.o - inner.o;
    let turn = inner.z.dot(w.cross(outer.z)).abs()
        + (outer.z.cross(inner.z) * outer.r + inner.z.cross(w) * outer.k).length();
    let (turn, length) = (
        turn + SLACK * (1.0 + outer.k.abs()) * (outer.scale() + inner.scale()),
        h1 - h0,
    );
    Some(fall(turn * length.abs(), m, inner.k))
}

/// `K^2 L^2 / (8 m^3 sqrt(1 + k^2))` for `turn = K L` (see the module note), rounded up.
fn fall(turn: f64, m: f64, k: f64) -> f64 {
    turn * turn / (8.0 * m * m * m * fmath::hypot(1.0, k)) * (1.0 + SLACK)
}

/// A lower bound on the distance between the stretches of the axes of `a` and `b` beside their faces, and a point
/// of `a`'s as near.
fn apart(a: &Wall, b: &Wall) -> Close {
    let ([a0, a1], [b0, b1]) = (a.ends(), b.ends());
    let foot = |w: &Wall, p: Point3| {
        let [lo, hi] = w.over;
        w.o + w.z * (p - w.o).dot(w.z).max(lo).min(hi)
    };
    // (the point of `a`'s axis nearest `b`'s, where the two are not parallel)
    let cross = a.z.cross(b.z);
    let along = (b.o - a.o).cross(b.z).dot(cross) / cross.dot(cross);
    let along = if along.is_finite() { along } else { 0.0 };
    let ways = [
        (foot(b, a0) - a0, a0),
        (foot(b, a1) - a1, a1),
        (b0 - foot(a, b0), foot(a, b0)),
        (b1 - foot(a, b1), foot(a, b1)),
        (cross, foot(a, a.o + a.z * along)),
    ];
    let mut best = Close { gap: 0.0, at: a0 };
    for (way, at) in ways {
        let Some(n) = way.normalized() else { continue };
        let n = n.as_vec();
        let [p, q, r, s] = [b0 - a0, b0 - a1, b1 - a0, b1 - a1].map(|w| w.dot(n));
        let (lo, hi) = (p.min(q).min(r).min(s), p.max(q).max(r).max(s));
        let gap = lo.max(-hi);
        if gap > best.gap {
            best = Close { gap, at };
        }
    }
    best
}

/// A lower bound on the least of `sign D` of `w` over the circle `k`, less than a rounding of it under it, and a
/// point of the circle that near; `None` where it is not above 0, as soon as a point shows that.
fn least_side(
    k: &Circle,
    w: &Wall,
    sign: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Close>, BodyqError> {
    let from = k.o - w.o;
    let c = w.across(from);
    let (x, y) = (w.across(k.x * k.r), w.across(k.y * k.r));
    let (xx, yy) = (x.dot(x), y.dot(y));
    let size = c.length() + k.r;
    let scale = k.scale() + w.scale();
    // what `rho^2` is rounded by is taken off it, or put on it where `-rho` is asked
    let round = SLACK * size * (size + scale);
    let mean = c.dot(c) + 0.5 * (xx + yy) - sign * round;
    let [a1, b1, a2, b2] = [2.0 * c.dot(x), 2.0 * c.dot(y), 0.5 * (xx - yy), x.dot(y)];
    let (one, two) = (fmath::hypot(a1, b1), fmath::hypot(a2, b2));
    let [f1, f2, f3] = [2.0, 4.0, 8.0].map(|n| one + n * two);
    let slope = fmath::hypot(1.0, w.k);
    let level = w.r + w.k * from.dot(w.z);
    let (ha, hb) = (w.k * k.r * k.x.dot(w.z), w.k * k.r * k.y.dot(w.z));
    let rise = fmath::hypot(ha, hb);
    let arc = |mid: f64, h: f64| -> (f64, f64) {
        let (s, c) = fmath::sin_cos(mid);
        let (s2, c2) = (2.0 * s * c, (c - s) * (c + s));
        let (first, second) = (a1 * c + b1 * s, a2 * c2 + b2 * s2);
        let f = mean + first + second;
        let rho = f.max(0.0).sqrt();
        let up = ha * c + hb * s;
        let at = sign * (rho - level - up) / slope;
        let mut lower = at - k.r * h;
        let g = (f - f1 * h).max(0.0).sqrt();
        if g > 0.0 {
            let d1 = b1 * c - a1 * s + 2.0 * (b2 * c2 - a2 * s2);
            let d2 = -first - 4.0 * second;
            let e1 = sign * (0.5 * d1 / rho - (hb * c - ha * s)) / slope;
            let e2 = sign * (0.5 * d2 / rho - 0.25 * d1 * d1 / (rho * f) + up) / slope;
            let g2 = g * g;
            let third = (0.5 * f3 + 0.75 * f1 * f2 / g2 + 0.375 * f1 * f1 * f1 / (g2 * g2)) / g;
            let quad = |t: f64| at + e1 * t + 0.5 * e2 * t * t;
            let mut least = quad(-h).min(quad(h));
            if e2 > 0.0 {
                least = least.min(quad((-e1 / e2).clamp(-h, h)));
            }
            lower = lower.max(least - (third + rise) / slope * h * h * h / 6.0);
        }
        (lower, at)
    };
    let eps = 0.25 * SLACK * scale;
    let mut begin = |made: usize| -> Result<(), BodyqError> {
        if (made as u64).is_multiple_of(ARCS_A_UNIT) {
            stop.check()?;
            budget.charge(1)?;
        }
        Ok(())
    };
    let (mut best, mut near, mut heap) = (f64::INFINITY, 0.0, BinaryHeap::new());
    let half = PI / START as f64;
    begin(0)?;
    for i in 0..START {
        let mid = (2 * i + 1) as f64 * half;
        let (lower, at) = arc(mid, half);
        if at < best {
            (best, near) = (at, mid);
        }
        heap.push(Arc { lower, mid, half });
    }
    let mut made = START;
    while let Some(a) = heap.pop() {
        if best <= 0.0 || a.lower.is_nan() {
            return Ok(None);
        }
        if a.lower >= best - eps || made >= MOST {
            let (gap, at) = (a.lower.min(best), k.point(near));
            return Ok(Close { gap, at }.less(eps));
        }
        let h = 0.5 * a.half;
        for mid in [a.mid - h, a.mid + h] {
            begin(made)?;
            let (lower, at) = arc(mid, h);
            if at < best {
                (best, near) = (at, mid);
            }
            heap.push(Arc {
                lower,
                mid,
                half: h,
            });
            made += 1;
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use core::f64::consts::{FRAC_PI_2, TAU};
    use scx_base::hash::Rng;
    use scx_brep::Document;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{Hole, plate};
    use std::sync::Mutex;

    /// A stop, by its address, and the units past which a look for a cell's side sets it.
    static STOP_AT: Mutex<Option<(usize, u64)>> = Mutex::new(None);

    fn key(stop: &Stop) -> usize {
        core::ptr::from_ref(stop).addr()
    }

    pub(super) fn sets_the_stop(stop: &Stop, used: u64) {
        let at = *STOP_AT.lock().unwrap();
        if at.is_some_and(|(of, at)| of == key(stop) && used >= at) {
            stop.set();
        }
    }

    fn frame(o: [f64; 3], z: Vec3) -> Frame {
        let x = if z.x.abs() < 0.9 * z.length() {
            Vec3::X
        } else {
            Vec3::Y
        };
        Frame::new(Point3::from(o), z, x).unwrap()
    }

    fn wall(o: [f64; 3], z: Vec3, r: f64, k: f64, over: [f64; 2]) -> Wall {
        Wall::new(&frame(o, z), 1.0, r, k, over).unwrap()
    }

    fn circle(o: [f64; 3], z: Vec3, r: f64) -> Circle {
        wall(o, z, r, 0.0, [0.0; 2]).rims()[0]
    }

    fn random_vec(rng: &mut Rng) -> Vec3 {
        loop {
            let v = Vec3::new(
                rng.next_signed_unit(),
                rng.next_signed_unit(),
                rng.next_signed_unit(),
            );
            if v.length() > 0.1 {
                return v;
            }
        }
    }

    fn plenty() -> Budget {
        Budget::new(1000)
    }

    /// The point of `w` at the angle `u` and the share `t` of its height.
    fn at(w: &Wall, u: f64, t: f64) -> Point3 {
        let h = w.over[0] + t * (w.over[1] - w.over[0]);
        let (s, c) = fmath::sin_cos(u);
        w.o + w.z * h + (w.x * c + w.y * s) * (w.r + w.k * h)
    }

    /// The least of `f` over a turn: read at 4096 angles, then about the best of them.
    fn read(f: impl Fn(f64) -> f64) -> f64 {
        let mut h = TAU / 4096.0;
        let (mut best, mut arg) = (f64::INFINITY, 0.0);
        for i in 0..4096 {
            let u = f64::from(i) * h;
            if f(u) < best {
                (best, arg) = (f(u), u);
            }
        }
        while h > 1e-9 {
            for u in [arg - h, arg + h] {
                if f(u) < best {
                    (best, arg) = (f(u), u);
                }
            }
            h *= 0.7;
        }
        best
    }

    /// A circle's least side of a cylinder and of a cone is held, and closely, however little the axis leans and
    /// wherever it stands: also where the line crosses the circle or lies in its plane, and far from the origin.
    #[test]
    fn a_circle_s_least_side_is_held_closely() {
        let mut lines = Vec::new();
        for lean in [
            0.0, 1e-12, 1e-10, 1e-9, 1e-8, 1e-6, 1e-3, 0.1, 1.0, FRAC_PI_2,
        ] {
            let (s, c) = fmath::sin_cos(lean);
            for off in [0.0, 1e-9, 1e-6, 0.5, 9.0, 10.0, 25.0] {
                lines.push(([off, 0.0, 0.0], Vec3::new(0.0, s, c)));
                lines.push(([off, 0.3 * off, 2.0], Vec3::new(s, 0.0, c)));
            }
        }
        let mut rng = Rng::new(11);
        for _ in 0..40 {
            let o = random_vec(&mut rng) * 20.0;
            lines.push(([o.x, o.y, o.z], random_vec(&mut rng)));
        }
        for (i, (o, z)) in lines.into_iter().enumerate() {
            for (far, r, k) in [(0.0, 4.0, 0.0), (0.0, 30.0, 0.2), (1e5, 4.0, -0.7)] {
                let c = circle([far, 0.0, 0.0], Vec3::Z, 10.0);
                let w = wall([o[0] + far, o[1], o[2]], z, r, k, [-20.0, 20.0]);
                for sign in [1.0, -1.0] {
                    let truth = read(|u| sign * w.side(c.point(u)));
                    let got = least_side(&c, &w, sign, &mut plenty(), &Stop::new()).unwrap();
                    let got = got.map(|c| c.gap);
                    let slack = 1e-14 * (30.0 + far);
                    // (beside the axis the distance is the root of what its square is known to)
                    let near = 1e-5 * (1.0 + far).sqrt();
                    if let Some(g) = got {
                        assert!(g <= truth + slack, "line {i}, {sign}: {g} over {truth}");
                        assert!(truth - g <= near, "line {i}, {sign}: {g} under {truth}");
                    } else {
                        assert!(truth <= near, "line {i}, {sign}: none for {truth}");
                    }
                }
            }
        }
    }

    /// No bound of two walls at random passes the distance between two points of them, and the fall allowed along a
    /// stretch is one.
    #[test]
    fn no_bound_passes_a_distance() {
        let mut rng = Rng::new(5);
        let (mut bounded, mut sagged) = (0, 0);
        for i in 0..400 {
            let mut next = |small: bool| {
                let size = if small { 1.0 } else { 6.0 };
                let (o, lean) = (random_vec(&mut rng), random_vec(&mut rng));
                let k = if rng.next_f64() < 0.5 {
                    0.0
                } else {
                    0.5 * rng.next_signed_unit()
                };
                // half of them lean a little from z, the others stand anyhow
                let z = if i % 2 == 0 {
                    Vec3::Z + lean * 0.1
                } else {
                    lean
                };
                let r = size * (1.0 + rng.next_f64());
                wall([o.x, o.y, o.z], z, r, k, [-1.5, 1.5])
            };
            let (a, b) = (next(true), next(false));
            let mut nearest = f64::INFINITY;
            let angle = |i: i32| f64::from(i) * TAU / 24.0;
            for (u, s) in (0..24).flat_map(|u| (0..5).map(move |s| (u, s))) {
                let p = at(&a, angle(u), 0.25 * f64::from(s));
                for (v, t) in (0..24).flat_map(|v| (0..5).map(move |t| (v, t))) {
                    nearest = nearest.min(p.distance(at(&b, angle(v), 0.25 * f64::from(t))));
                }
            }
            for (a, b) in [(&a, &b), (&b, &a)] {
                let got = wall_to_wall(a, b, &mut plenty(), &Stop::new()).unwrap();
                if let Some(g) = got.map(|c| c.gap) {
                    bounded += 1;
                    assert!(g <= nearest, "pair {i}: {g} over {nearest}");
                }
                if let Some(fall) = sag(a, b) {
                    sagged += 1;
                    for u in (0..24).map(angle) {
                        let ends = b.side(at(a, u, 0.0)).min(b.side(at(a, u, 1.0)));
                        for t in 1..8 {
                            let d = b.side(at(a, u, 0.125 * f64::from(t)));
                            assert!(d >= ends - fall - 1e-13, "pair {i}: {d} under {ends}");
                        }
                    }
                }
            }
        }
        assert!(bounded > 50 && sagged > 50, "{bounded}, {sagged}");
    }

    /// Leaned by a hair: a pin and a plug in their seats, longer than them or not, and posts side by side, in both
    /// orders and with the face's heights counted the other way.
    #[test]
    fn walls_that_lean_by_a_hair_are_bounded_to_rounding() {
        let cos = 1.0 / fmath::hypot(1.0, 0.5);
        for lean in [0.0, 1e-12, 1e-9, 1e-7] {
            let z = Vec3::new(lean, 0.0, 1.0);
            let bore = wall([0.0; 3], Vec3::Z, 5.0, 0.0, [-10.0, 10.0]);
            let seat = wall([0.0; 3], Vec3::Z, 10.0, 0.5, [0.0, 10.0]);
            let post = wall([0.0; 3], Vec3::Z, 5.0, 0.0, [-20.0, 20.0]);
            for (a, b, want) in [
                (
                    bore,
                    wall([0.0; 3], z, 4.9, 0.0, [-500.0, 500.0]),
                    0.1 - 10.0 * lean,
                ),
                (
                    bore,
                    wall([0.0; 3], z, 4.9, 0.0, [-5.0, 5.0]),
                    0.1 - 5.0 * lean,
                ),
                (
                    post,
                    wall(
                        [11.0, 0.0, 0.0],
                        Vec3::new(-lean, 0.0, 1.0),
                        5.0,
                        0.0,
                        [-20.0, 20.0],
                    ),
                    1.0 - 20.0 * lean,
                ),
                // the plug's top edge moves out by 10 and down by 15 times the lean
                (
                    seat,
                    wall([0.0; 3], z, 9.5, 0.5, [0.0, 10.0]),
                    (0.5 - (10.0 + 0.5 * 14.5) * lean) * cos,
                ),
                // reaching out of the seat: the seat's own top edge is nearest
                (
                    seat,
                    wall([0.0; 3], z, 9.5, 0.5, [-5.0, 30.0]),
                    (0.5 - (10.0 + 0.5 * 15.0) * lean) * cos,
                ),
            ] {
                let turned = |w: &Wall| Wall {
                    z: -w.z,
                    k: -w.k,
                    over: [-w.over[1], -w.over[0]],
                    ..*w
                };
                for (a, b) in [(a, b), (b, a), (turned(&a), b), (a, turned(&b))] {
                    let g = wall_to_wall(&a, &b, &mut plenty(), &Stop::new());
                    let g = g.unwrap().unwrap().gap;
                    assert!((g - want).abs() < 2e-11, "lean {lean}: {g} for {want}");
                }
            }
        }
    }

    /// Each split is paid for before it is worked out, and stopped.
    #[test]
    fn a_split_against_a_wall_is_charged_and_stopped() {
        let c = circle([0.0; 3], Vec3::Z, 10.0);
        let w = wall(
            [3.0, 1.0, 0.0],
            Vec3::new(0.4, 0.2, 1.0),
            2.0,
            0.1,
            [-20.0, 20.0],
        );
        let mut all = plenty();
        let gap = |c: Option<Close>| c.map(|c| c.gap);
        let whole = gap(least_side(&c, &w, 1.0, &mut all, &Stop::new()).unwrap());
        assert!(whole.is_some() && all.used() >= 1);
        let exact = least_side(&c, &w, 1.0, &mut Budget::new(all.used()), &Stop::new());
        assert_eq!(gap(exact.unwrap()), whole);
        for units in 0..all.used() {
            let short = least_side(&c, &w, 1.0, &mut Budget::new(units), &Stop::new());
            assert!(
                matches!(short, Err(BodyqError::Exhausted { .. })),
                "{short:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let mut unspent = plenty();
        let cut = least_side(&c, &w, 1.0, &mut unspent, &stop);
        assert!(matches!(cut, Err(BodyqError::Cancelled)), "{cut:?}");
        assert_eq!(unspent.used(), 0);
    }

    /// A plate with a row of holes, a thin rod in the middle one: whether the rod's axis misses the plate's face is
    /// asked of every loop, and all of that is paid for and stopped within, after the rims are.
    #[test]
    fn the_side_of_the_axis_is_paid_for_and_stopped_within() {
        let holes = 129_u32;
        let middle = f64::from(4 * (holes / 2) + 2);
        // (square: along a strip's long sides the bound of a straight edge falls by more than its distance)
        let sides = [f64::from(4 * holes); 2];
        let row = (0..holes).map(|i| Hole {
            centre: [f64::from(4 * i + 2), middle],
            radius: 1.0,
        });
        let row: Vec<Hole> = row.collect();
        let body = plate(
            &Frame::WORLD,
            sides,
            Length::from_mm(2.0),
            &row,
            &Document::default(),
        );
        let body = body.unwrap().body;
        let face = |f: &Face<'_>| f.uses().count() > 100;
        let face = body.faces().find(face).unwrap();
        let rod = wall([middle, middle, 0.0], Vec3::Z, 0.25, 0.0, [-5.0, 5.0]);
        let ask = |limit: u64, at: u64| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            *STOP_AT.lock().unwrap() = Some((key(&stop), at));
            let got = Flat::of(face, &mut budget, &stop)
                .and_then(|f| flat_to_wall(&f.unwrap(), &rod, &mut budget, &stop));
            *STOP_AT.lock().unwrap() = None;
            (got.map(|c| c.map(|c| c.gap)), budget.used())
        };
        let (got, whole) = ask(u64::MAX, u64::MAX);
        let gap = got.unwrap().unwrap();
        assert!((gap - 0.75).abs() < 1e-9, "{gap}");
        // what the face's rims take, and its region
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let flat = Flat::of(face, &mut budget, &stop).unwrap().unwrap();
        least_of_rims(&flat.rims, &rod, 1.0, &mut budget, &stop).unwrap();
        let rims = budget.used();
        face.read_region_within(&mut budget, &stop).unwrap();
        let before = budget.used();
        assert!(whole > before + u64::from(holes), "{before} of {whole}");
        assert_eq!(ask(whole, u64::MAX).0, Ok(Some(gap)));
        for limit in [rims, before, before + (whole - before) / 2, whole - 1] {
            let (got, _) = ask(limit, u64::MAX);
            assert_eq!(got, Err(BodyqError::Exhausted { limit }), "of {whole}");
        }
        for at in [before + 1, before + (whole - before) / 2] {
            let (got, used) = ask(u64::MAX, at);
            assert_eq!(got, Err(BodyqError::Cancelled), "{at} of {whole}");
            assert!(at <= used && used < whole, "{used} at {at} of {whole}");
        }
    }

    /// Many straight edges, none told apart by its reach: the gathering, the sort and the walk each pay.
    #[test]
    fn many_straight_rims_are_paid_for_at_each_pass() {
        let w = wall([0.0; 3], Vec3::Z, 5.0, 0.0, [-20.0, 20.0]);
        let line = |x: f64| Rim::Line([-10.0, 10.0].map(|z| Point3::new(x, 0.0, z)));
        let ask = |n: usize, limit: u64| {
            let rims = vec![line(7.0); n];
            let mut budget = Budget::new(limit);
            let got = least_of_rims(&rims, &w, 1.0, &mut budget, &Stop::new());
            (got.map(|c| c.map(|c| c.gap)), budget.used())
        };
        assert_eq!(ask(4, 1).1, 1);
        // 16 blocks to gather, 1000 entries of 10 levels to sort, 15 blocks more to walk
        let whole = 16 + 10_000 / 64 + 15;
        let (got, used) = ask(1000, whole);
        assert!((got.unwrap().unwrap() - 2.0).abs() < 1e-9);
        assert_eq!(used, whole);
        for limit in [15, 16, 16 + 10_000 / 64, whole - 1] {
            let (got, _) = ask(1000, limit);
            assert_eq!(got, Err(BodyqError::Exhausted { limit }));
        }
    }
}
