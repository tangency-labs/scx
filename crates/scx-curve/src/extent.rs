// Written for solidcorex. Apache-2.0.
//! [`Curve2::extent_over`]: the box a plane curve's points over a range actually reach, not
//! an enclosure of them (research 81 §45).
//!
//! [`Curve2::enclose_over`] is an outward-rounded enclosure: certified to hold every point,
//! but loose by its interval arithmetic (a pcurve through a cone's chart inverse overshoots
//! its range by a hundredth of a radian over a quarter of its interval). Where a caller
//! wants the range itself (a face restored to its loops' span), each side is found as the
//! largest value of one coordinate:
//!
//! - **Closed form** for a line and a boost line (their ends: each coordinate is monotone),
//!   a circle and an ellipse: a coordinate is
//!   `o + a cos t + b sin t`, stationary only at `atan2(b, a) + k pi`, so its extremes over
//!   `[lo, hi]` are among the ends and those angles in range.
//! - **Certified search** for every other kind (parabola, hyperbola, NURBS, the angle
//!   pcurves, a curve through a chart): branch and bound on [`Curve2::enclose_jet_over`]. A
//!   cell is dropped when its enclosure lies within `tol` of the best value found at a
//!   point, or when its derivative's enclosure excludes 0 (its largest value is at an end of
//!   the cell, which is evaluated); else it is halved and its middle evaluated.
//!
//! Each side returned is the coordinate of a point of the curve (an end, a stationary
//! angle, a sample), computed in `f64`, and the search proves no point of the range lies
//! more than `tol` beyond it. Where the search cannot prove that within its cell cap or
//! depth, that side is the largest enclosure left (a certified overshoot, never a silent
//! cut); where an enclosure is not finite after every halving, the answer is `None`.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};

use scx_num::vector3d::{Point3, Vec3};

use crate::curve::{Curve, Curve2};
use crate::error::CurveError;
use crate::property::enclosure_units;

/// The most halvings of one cell before its enclosure is taken as it is.
const MAX_DEPTH: u32 = 60;
/// The most cells one side's search encloses before the rest are taken as they are.
const MAX_CELLS: u32 = 4096;

impl Curve2 {
    /// The box the curve's points over `[lo, hi]` reach: each side a coordinate of a point
    /// of the curve, within `tol` of the true extreme (closed form for a line, circle and
    /// ellipse; a certified search for the rest, see the module notes). A point when
    /// `lo == hi`. `None` when `lo > hi`, a bound or `tol` is not finite, or an enclosure
    /// stays infinite after every halving.
    #[must_use]
    pub fn extent_over(&self, lo: f64, hi: f64, tol: f64) -> Option<Extent2d> {
        self.extent_over_within(lo, hi, tol, &mut Budget::unlimited(), &Stop::new())
            .ok()
            .flatten()
    }

    /// [`Self::extent_over`] under a caller's work limit. Each search cell
    /// costs one unit. Closed forms do not enter the search.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] or [`CurveError::Stopped`] before enclosing a cell.
    pub fn extent_over_within(
        &self,
        lo: f64,
        hi: f64,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent2d>, CurveError> {
        if !(lo.is_finite() && hi.is_finite() && tol.is_finite() && lo <= hi) {
            return Ok(None);
        }
        let ends = [self.point(lo), self.point(hi)];
        let mut sides = [0.0; 4];
        let closed = match self {
            // Both coordinates monotone in `t` (the spline's map increases, the other is
            // affine): the ends.
            Self::Line(_) | Self::BoostLine(_) => Some([Vec::new(), Vec::new()]),
            Self::Circle(c) => {
                let r = c.radius().mm();
                Some(stationary(c.frame(), r, r * c.sense().sign(), lo, hi))
            }
            Self::Ellipse(e) => Some(stationary(
                e.frame(),
                e.semi_x().mm(),
                e.semi_y().mm() * e.sense().sign(),
                lo,
                hi,
            )),
            _ => None,
        };
        for (k, side) in sides.iter_mut().enumerate() {
            let (axis, sign) = (k / 2, if k % 2 == 0 { -1.0 } else { 1.0 });
            let f = |p: Point2| sign * if axis == 0 { p.x } else { p.y };
            let mut best = f(ends[0]).max(f(ends[1]));
            *side = match &closed {
                Some(ts) => {
                    for &t in ts.get(axis).into_iter().flatten() {
                        best = best.max(f(self.point(t)));
                    }
                    best
                }
                None if lo == hi => best,
                None => {
                    let Some(value) =
                        self.search((lo, hi), (axis, sign), best, tol.abs(), budget, stop)?
                    else {
                        return Ok(None);
                    };
                    value
                }
            };
            if !side.is_finite() {
                return Ok(None);
            }
        }
        Ok(Extent2d::from_bounds(
            -sides[0], -sides[2], sides[1], sides[3],
        ))
    }

    /// The largest value of `sign` times coordinate `axis` over `[lo, hi]`, `best` the
    /// largest at a point so far: see the module notes.
    fn search(
        &self,
        (lo, hi): (f64, f64),
        (axis, sign): (usize, f64),
        mut best: f64,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, CurveError> {
        let at = |t: f64| {
            let p = self.point(t);
            sign * if axis == 0 { p.x } else { p.y }
        };
        let pick = |p: Point2<Ivl>| signed(if axis == 0 { p.x } else { p.y }, sign);
        let pick_d = |d: Vec2<Ivl>| if axis == 0 { d.x } else { d.y };
        let mut over = f64::NEG_INFINITY;
        let mut cells = 0u32;
        let mut stack = vec![(lo, hi, 0u32)];
        while let Some((a, b, depth)) = stack.pop() {
            budget.charge(1)?;
            stop.check()?;
            cells += 1;
            let j = self.enclose_jet_over(a, b);
            let e = pick(j.point);
            let finite = e.is_finite();
            if finite && e.hi <= best + tol {
                continue;
            }
            let m = 0.5 * (a + b);
            let can_split = depth < MAX_DEPTH && a < m && m < b;
            if finite {
                let d = pick_d(j.d[0]);
                if d.is_finite() && (d.lo > 0.0 || d.hi < 0.0) {
                    best = best.max(at(a)).max(at(b));
                    continue;
                }
                if !can_split || cells >= MAX_CELLS {
                    over = over.max(e.hi);
                    continue;
                }
            } else if !can_split {
                return Ok(None);
            }
            best = best.max(at(m));
            stack.push((m, b, depth + 1));
            stack.push((a, m, depth + 1));
        }
        Ok(Some(best.max(over)))
    }
}

/// `v` or `-v` as `sign` says (exact).
fn signed(v: Ivl, sign: f64) -> Ivl {
    if sign < 0.0 {
        Ivl::new(-v.hi, -v.lo)
    } else {
        v
    }
}

/// The angles in `[lo, hi]` where each coordinate of `o + x a cos t + y b sin t` is
/// stationary (`x`, `y` the frame's axes): `atan2(b y_i, a x_i) + k pi`. A coordinate that
/// is constant has none. A range of a turn or more takes the two angles of one turn (their
/// values repeat).
fn stationary(f: &scx_num::frame::Frame2, a: f64, b: f64, lo: f64, hi: f64) -> [Vec<f64>; 2] {
    let (x, y) = (f.x().as_vec(), f.y().as_vec());
    [
        angles(a * x.x, b * y.x, lo, hi),
        angles(a * x.y, b * y.y, lo, hi),
    ]
}

/// The angles in `[lo, hi]` where `p cos t + q sin t` is stationary: `atan2(q, p) + k pi`
/// (none when both are 0; the two of one turn for a range of a turn or more).
///
/// Of a range that starts more than a turn from 0, they are taken in the same range turned to
/// start within half a turn of 0, where the curve's points are the same: near 2^48 an `f64` is
/// 0.06 radians from the next, and the angle itself could be known no better.
pub(crate) fn angles(p: f64, q: f64, lo: f64, hi: f64) -> Vec<f64> {
    let pi = core::f64::consts::PI;
    if p == 0.0 && q == 0.0 {
        return Vec::new();
    }
    let t0 = fmath::atan2(q, p);
    let span = hi - lo;
    if span >= 2.0 * pi {
        return vec![t0, t0 + pi];
    }
    // perf: a range that starts within a turn of 0 is taken as it is: its angles are as good.
    let (lo, hi) = if lo.abs() > 2.0 * pi {
        // `fmath` reduces a finite angle against enough digits of pi, and the span is known to one rounding.
        let (sin, cos) = fmath::sin_cos(lo);
        let start = fmath::atan2(sin, cos);
        (start, start + span)
    } else {
        (lo, hi)
    };
    let first = ((lo - t0) / pi).ceil();
    let last = ((hi - t0) / pi).floor();
    let mut out = Vec::new();
    let mut k = first;
    while k <= last && out.len() < 3 {
        out.push(t0 + k * pi);
        k += 1.0;
    }
    out
}

impl Curve {
    /// [`Curve::enclose_over`], tight for a circle or an ellipse: each coordinate,
    /// `o + a x_i cos t + b y_i sin t`, is enclosed over `[lo, hi]` by its enclosures at the
    /// ends and at its stationary angles in range ([`angles`]), where its extremes lie. The
    /// interval arithmetic of `enclose_over` takes `cos t` and `sin t` apart, so its box of
    /// an arc that is not along the axes reaches past the arc (a quarter ellipse at 45
    /// degrees by about a fifth of its radius).
    ///
    /// Certified to rounding: each candidate is the interval point at that angle. A
    /// stationary angle off by the rounding of `atan2` (or one taken as just outside the
    /// range, the true one being within that rounding of an end) moves the coordinate by
    /// the square of that rounding times the radius, far below the enclosures' own outward
    /// rounding, however far from 0 the range is. Any other curve, or a range that is not finite and in order, takes
    /// `enclose_over`.
    #[must_use]
    pub fn enclose_tight_over(&self, lo: f64, hi: f64) -> Point3<Ivl> {
        let (frame, a, b) = match self {
            Self::Circle(c) => {
                let r = c.radius().mm();
                (c.frame(), r, r * c.sense().sign())
            }
            Self::Ellipse(e) => (
                e.frame(),
                e.semi_x().mm(),
                e.semi_y().mm() * e.sense().sign(),
            ),
            _ => return self.enclose_over(lo, hi),
        };
        if !(lo.is_finite() && hi.is_finite() && lo < hi) {
            return self.enclose_over(lo, hi);
        }
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        let at = |t: f64| self.point_over(Ivl::new(t, t));
        let (pl, ph) = (at(lo), at(hi));
        let axis = |cx: f64, cy: f64, of: fn(Point3<Ivl>) -> Ivl| {
            angles(a * cx, b * cy, lo, hi)
                .into_iter()
                .fold(of(pl).hull(of(ph)), |v, t| v.hull(of(at(t))))
        };
        Point3::new(
            axis(x.x, y.x, |p| p.x),
            axis(x.y, y.y, |p| p.y),
            axis(x.z, y.z, |p| p.z),
        )
    }
}

/// The most cells one search of [`Curve::ends_along`] encloses before it gives no answer.
const MAX_ALONG_CELLS: u32 = 4096;
/// A cell whose projected range reaches no further past the best point than this many
/// roundings of its own size is dropped by [`Curve::ends_along`]: past that, the enclosure
/// cannot tell its points from the best.
const ALONG_ROUNDING: f64 = 16.0 * f64::EPSILON;

impl Curve {
    /// The points of the curve over `[lo, hi]` that reach least and farthest along `d`: a
    /// curve's directional extent as two of its own points, `[least, farthest]` (the pin's
    /// `Curve::directional_ends`, #33269). A point twice when `lo == hi`.
    ///
    /// A line reaches its extremes at its ends; a circle or an ellipse also at the angles in
    /// range where `d . p` is stationary ([`angles`]). Every other kind (parabola, hyperbola,
    /// NURBS) is searched as [`Curve2::extent_over`] searches one coordinate: branch and
    /// bound on [`Curve::enclose_jet_over`], a cell dropped when its derivative along `d`
    /// excludes 0 (its ends are taken) or when its range along `d` reaches no further than
    /// the best point so far, past rounding; a cell too small to halve gives its ends and
    /// middle. The pin isolates the roots of the same derivative on Bernstein pieces; both
    /// end at a point within rounding of the stationary point.
    ///
    /// The projection is taken relative to the curve's point at `lo`, as the pin recentres
    /// on its first point, so a curve far from the origin keeps its variation along `d`
    /// (its coordinates near 2^53 vary by less than their own ulp otherwise).
    ///
    /// `None` when `lo > hi`, a bound or `d` is not finite, `d` is zero, or a search needs
    /// more than its cell cap or meets an enclosure that is not finite at its smallest cell:
    /// never a point that is not proved extreme to rounding.
    #[must_use]
    pub fn ends_along(&self, lo: f64, hi: f64, d: Vec3) -> Option<[Point3; 2]> {
        self.ends_along_within(lo, hi, d, &mut Budget::unlimited(), &Stop::new())
            .ok()
            .flatten()
    }

    /// [`Curve::ends_along`] under the caller's `budget` and `stop`: every cell the search
    /// encloses is charged what an enclosure costs at the curve's degree (as the property
    /// searches charge a piece) and polls the stop. A closed form charges nothing.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] or [`CurveError::Stopped`] inside the search; `Ok(None)` is
    /// [`Curve::ends_along`]'s own `None`.
    pub fn ends_along_within(
        &self,
        lo: f64,
        hi: f64,
        d: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Point3; 2]>, CurveError> {
        if !(lo.is_finite() && hi.is_finite() && lo <= hi && d.is_finite()) || d == Vec3::ZERO {
            return Ok(None);
        }
        let first = self.point(lo);
        let mut ends = Along::new(first, d);
        ends.include(self.point(hi));
        let stationary = match self {
            Self::Line(_) => Some(Vec::new()),
            Self::Circle(c) => {
                let r = c.radius().mm();
                let f = c.frame();
                Some(angles(
                    r * d.dot(f.x().as_vec()),
                    r * c.sense().sign() * d.dot(f.y().as_vec()),
                    lo,
                    hi,
                ))
            }
            Self::Ellipse(e) => {
                let f = e.frame();
                Some(angles(
                    e.semi_x().mm() * d.dot(f.x().as_vec()),
                    e.semi_y().mm() * e.sense().sign() * d.dot(f.y().as_vec()),
                    lo,
                    hi,
                ))
            }
            _ => None,
        };
        match stationary {
            Some(ts) => {
                for t in ts {
                    ends.include(self.point(t));
                }
            }
            None if lo == hi => {}
            None => {
                for sign in [-1.0, 1.0] {
                    if !self.search_along(lo, hi, sign, &mut ends, budget, stop)? {
                        return Ok(None);
                    }
                }
            }
        }
        Ok(Some([ends.least.1, ends.most.1]))
    }

    /// The search of [`Curve::ends_along`] for the side `sign` (`-1` least, `1` farthest),
    /// each point it evaluates taken into `ends`. `false` past the cell cap or where an
    /// enclosure stays infinite at a cell too small to halve.
    fn search_along(
        &self,
        lo: f64,
        hi: f64,
        sign: f64,
        ends: &mut Along,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        let units = enclosure_units(self);
        let (r, d) = (ends.from, ends.d);
        let di = Vec3::new(Ivl::from(d.x), Ivl::from(d.y), Ivl::from(d.z));
        let mut cells = 0u32;
        let mut stack = vec![(lo, hi, 0u32)];
        while let Some((a, b, depth)) = stack.pop() {
            cells += 1;
            if cells > MAX_ALONG_CELLS {
                return Ok(false);
            }
            budget.charge(units)?;
            stop.check()?;
            let j = self.enclose_jet_over(a, b);
            let p = j.point;
            let rel = Vec3::new(
                p.x - Ivl::from(r.x),
                p.y - Ivl::from(r.y),
                p.z - Ivl::from(r.z),
            );
            let e = signed(di.dot(rel), sign);
            let m = 0.5 * (a + b);
            let can_split = depth < MAX_DEPTH && a < m && m < b;
            if !e.is_finite() {
                if !can_split {
                    return Ok(false);
                }
                ends.include(self.point(m));
                stack.push((m, b, depth + 1));
                stack.push((a, m, depth + 1));
                continue;
            }
            let best = sign * ends.value(sign);
            if e.hi <= best + ALONG_ROUNDING * e.lo.abs().max(e.hi.abs()) {
                continue;
            }
            let slope = di.dot(j.d[0]);
            if slope.is_finite() && (slope.lo > 0.0 || slope.hi < 0.0) {
                ends.include(self.point(a));
                ends.include(self.point(b));
                continue;
            }
            ends.include(self.point(m));
            if !can_split {
                ends.include(self.point(a));
                ends.include(self.point(b));
                continue;
            }
            stack.push((m, b, depth + 1));
            stack.push((a, m, depth + 1));
        }
        Ok(true)
    }
}

/// The least and farthest points along `d` so far, each with its value `d . (p - from)`.
struct Along {
    /// The point projections are taken from.
    from: Point3,
    /// The direction, as given.
    d: Vec3,
    /// The least point and its value.
    least: (f64, Point3),
    /// The farthest point and its value.
    most: (f64, Point3),
}

impl Along {
    /// Starting at `from` itself (value 0 both ways).
    fn new(from: Point3, d: Vec3) -> Self {
        Self {
            from,
            d,
            least: (0.0, from),
            most: (0.0, from),
        }
    }

    /// The best value on side `sign` (`-1` least, `1` farthest).
    fn value(&self, sign: f64) -> f64 {
        if sign < 0.0 {
            self.least.0
        } else {
            self.most.0
        }
    }

    /// Takes `p` where it reaches past either side. A point that is not finite is skipped.
    fn include(&mut self, p: Point3) {
        let v = self.d.dot(p - self.from);
        if !v.is_finite() {
            return;
        }
        if v < self.least.0 {
            self.least = (v, p);
        }
        if v > self.most.0 {
            self.most = (v, p);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame2, Sense};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use crate::conic::Ellipse2;
    use crate::line::Line2;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * (1.0 + b.abs())
    }

    #[test]
    fn a_line_reaches_its_ends() {
        let l = Curve2::Line(Line2::new(Point2::new(1.0, 2.0), Vec2::new(3.0, -1.0)).unwrap());
        let e = l.extent_over(-1.0, 2.0, 1e-12).unwrap();
        let (a, b) = (l.point(-1.0), l.point(2.0));
        assert_eq!((e.min().x, e.max().x), (a.x.min(b.x), a.x.max(b.x)));
        assert_eq!((e.min().y, e.max().y), (a.y.min(b.y), a.y.max(b.y)));
    }

    #[test]
    fn a_tilted_ellipse_reaches_its_closed_form_span() {
        // Semi-axes 3 and 1, the x axis at 30 degrees: the full ellipse spans
        // ±sqrt(9 cos² + sin²) in x and ±sqrt(9 sin² + cos²) in y about the centre.
        let (s, c) = (0.5, 0.75_f64.sqrt());
        let frame = Frame2::new(Point2::new(2.0, -1.0), Vec2::new(c, s)).unwrap();
        let el = Curve2::Ellipse(
            Ellipse2::new(
                frame,
                Length::from_mm(3.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let hx = (9.0 * c * c + s * s).sqrt();
        let hy = (9.0 * s * s + c * c).sqrt();
        let e = el
            .extent_over(0.0, 2.0 * core::f64::consts::PI, 1e-12)
            .unwrap();
        assert!(
            close(e.min().x, 2.0 - hx) && close(e.max().x, 2.0 + hx),
            "{e:?}"
        );
        assert!(
            close(e.min().y, -1.0 - hy) && close(e.max().y, -1.0 + hy),
            "{e:?}"
        );
        // Against the enclosure: the interval form overshoots, the extent does not.
        let loose = el.enclose_over(0.0, 2.0 * core::f64::consts::PI);
        assert!(loose.x.hi > e.max().x + 0.1);
    }

    #[test]
    fn a_quadratic_nurbs_reaches_its_apex() {
        // (0,0), (1,2), (2,0): y(t) = 4 t (1 - t), largest 1 at t = 1/2; x runs 0..2.
        let n = NurbsCurve::<2>::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [1.0, 2.0], [2.0, 0.0]],
            None,
        )
        .unwrap();
        let curve = Curve2::from(n);
        let e = curve.extent_over(0.0, 1.0, 1e-12).unwrap();
        assert!(close(e.max().y, 1.0) && e.max().y <= 1.0 + 1e-15, "{e:?}");
        assert_eq!((e.min().x, e.max().x, e.min().y), (0.0, 2.0, 0.0));
        // Over [0.6, 1]: y falls from 0.96, x rises from 1.2.
        let e = curve.extent_over(0.6, 1.0, 1e-12).unwrap();
        assert!(close(e.max().y, 0.96) && close(e.min().x, 1.2), "{e:?}");
    }
    #[test]
    fn a_turned_ellipse_arc_is_enclosed_by_its_extremes() {
        // The run-on spoke of fillet1019's top round (feature_executive single_face_fillet1019_8):
        // a plane's section of a cylinder, its axes at 45 degrees, over about 85 degrees.
        use crate::conic::Ellipse;
        use scx_num::frame::Frame;
        use scx_num::vector3d::Vec3;
        let frame = Frame::new(
            Point3::new(-18.078383171721395, -18.078383171721345, 25.4),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(1.0, 1.0, 0.0),
        )
        .unwrap();
        let el = Curve::Ellipse(
            Ellipse::new(
                frame,
                Length::from_mm(5.118735987807752),
                Length::from_mm(5.08),
                Sense::Forward,
            )
            .unwrap(),
        );
        let (lo, hi) = (2.4396640343374716, 3.9231927187139677);
        let tight = el.enclose_tight_over(lo, hi);
        let mut least = [f64::INFINITY; 3];
        let mut most = [f64::NEG_INFINITY; 3];
        let n = 20_000;
        for i in 0..=n {
            let p = el.point(lo + (hi - lo) * f64::from(i) / f64::from(n));
            for (k, (v, b)) in [(p.x, tight.x), (p.y, tight.y), (p.z, tight.z)]
                .into_iter()
                .enumerate()
            {
                assert!(b.lo <= v && v <= b.hi, "{k} {v} {b:?}");
                least[k] = least[k].min(v);
                most[k] = most[k].max(v);
            }
        }
        // Tight to the sampled extremes (the samples come within 1e-6 of a smooth extreme).
        for (k, b) in [tight.x, tight.y, tight.z].into_iter().enumerate() {
            assert!(
                least[k] - b.lo <= 1e-6 && b.hi - most[k] <= 1e-6,
                "{k} {b:?}"
            );
        }
        // The interval form takes cos and sin apart and reaches a fifth of the radius past it.
        let loose = el.enclose_over(lo, hi);
        assert!(loose.x.lo < tight.x.lo - 0.5, "{loose:?} {tight:?}");
    }

    // The pin's turning.rs a_backtracking_hermite_reaches_its_inner_projected_maximum
    // (#33269): the cubic Hermite z(t) = 4t - 3t² (start 0, start slope 4, end 1, end slope
    // -2) as scx holds it, a cubic Bézier with z poles 0, 4/3, 5/3, 1; its largest z is 4/3
    // at t = 2/3, past both ends, seen along (1, 0, 1).
    #[test]
    fn a_backtracking_cubic_reaches_its_inner_projected_maximum() {
        let n = NurbsCurve::<3>::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 4.0 / 3.0],
                [0.0, 0.0, 5.0 / 3.0],
                [0.0, 0.0, 1.0],
            ],
            None,
        )
        .unwrap();
        let curve = Curve::from(n);
        let [low, high] = curve
            .ends_along(0.0, 1.0, Vec3::new(1.0, 0.0, 1.0))
            .unwrap();
        assert_eq!(low, Point3::new(0.0, 0.0, 0.0));
        assert!((high.z - 4.0 / 3.0).abs() <= 4.0 * f64::EPSILON, "{high:?}");
    }

    // The pin's turning.rs a_spline_reaches_its_inner_projected_maximum (#33269): the
    // quadratic with poles (x, 0, 0), (x, 1, 1), (x, 0, 2), y(t) = 2t(1 - t) largest 1/2, at
    // x = 0 seen along x tipped by 1e-14 toward y, and at x = 2^53 (where the coordinates
    // vary by less than their ulp unless taken from the curve's own point) along (0.6, 0.8).
    #[test]
    fn a_spline_reaches_its_inner_projected_maximum() {
        for (x, way) in [
            (0.0, Vec3::new(1.0, 1e-14, 0.0)),
            (9_007_199_254_740_992.0, Vec3::new(0.6, 0.8, 0.0)),
        ] {
            let n = NurbsCurve::<3>::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![[x, 0.0, 0.0], [x, 1.0, 1.0], [x, 0.0, 2.0]],
                None,
            )
            .unwrap();
            let c = Curve::from(n);
            let [low, high] = c.ends_along(0.0, 1.0, way).unwrap();
            assert!(
                low.y.abs() < 1e-12 && (high.y - 0.5).abs() < 1e-12,
                "{low:?} .. {high:?}"
            );
        }
    }

    /// Every cell of the search is charged and polls the stop: a budget one unit short runs
    /// out, the exact one answers as [`Curve::ends_along`] does, and a set stop ends it. A
    /// closed form charges nothing.
    #[test]
    fn a_metered_search_charges_its_cells() {
        let n = NurbsCurve::<3>::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                [0.0, 0.0, 0.0],
                [1.0, 3.0, 0.0],
                [2.0, -3.0, 0.0],
                [3.0, 0.0, 0.0],
            ],
            None,
        )
        .unwrap();
        let (c, y, stop) = (Curve::from(n), Vec3::new(0.0, 1.0, 0.0), Stop::new());
        let read = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = c.ends_along_within(0.0, 1.0, y, &mut budget, stop);
            (got, budget.used())
        };
        let (whole, used) = read(u64::MAX, &stop);
        assert!(used > 2, "{used}");
        assert_eq!(whole.unwrap(), c.ends_along(0.0, 1.0, y));
        assert!(read(used, &stop).0.is_ok());
        assert!(matches!(
            read(used - 1, &stop).0,
            Err(CurveError::Exhausted(_))
        ));
        let set = Stop::new();
        set.set();
        assert!(matches!(read(u64::MAX, &set).0, Err(CurveError::Stopped)));
        let line = Curve::Line(
            crate::line::Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 0.0)).unwrap(),
        );
        let mut none = Budget::new(0);
        assert!(
            line.ends_along_within(0.0, 1.0, y, &mut none, &stop)
                .unwrap()
                .is_some()
        );
    }

    #[test]
    fn a_circle_reaches_its_ends_along_a_slant_in_closed_form() {
        use crate::conic::Circle;
        use scx_num::frame::Frame;
        // Radius 5 about z through the origin: along (0.6, 0.8, 0) the whole turn reaches
        // -5 and 5 at (∓3, ∓4, 0); a quarter from angle 0 to pi/2 reaches (5, 0) least and
        // its peak (3, 4) farthest.
        let c = Curve::Circle(
            Circle::new(
                Frame::new(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
                Length::from_mm(5.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let d = Vec3::new(0.6, 0.8, 0.0);
        let near = |p: Point3, x: f64, y: f64| (p.x - x).abs() < 1e-12 && (p.y - y).abs() < 1e-12;
        let [low, high] = c.ends_along(0.0, 2.0 * core::f64::consts::PI, d).unwrap();
        assert!(
            near(low, -3.0, -4.0) && near(high, 3.0, 4.0),
            "{low:?} {high:?}"
        );
        let [low, high] = c.ends_along(0.0, core::f64::consts::FRAC_PI_2, d).unwrap();
        assert!(
            near(low, 5.0, 0.0) && near(high, 3.0, 4.0),
            "{low:?} {high:?}"
        );
        assert!(c.ends_along(1.0, 0.0, d).is_none());
        assert!(c.ends_along(0.0, 1.0, Vec3::ZERO).is_none());
    }

    /// A circle's extremes over most of a turn that starts at up to 2^50: the box holds them,
    /// and the points along a direction are they. An `f64` angle that far out is up to 0.1
    /// radians off, so the point at the stationary angle itself is not the extreme.
    #[test]
    fn a_circle_reaches_its_extremes_however_far_from_0_its_range_is() {
        use crate::axial::AxialRange;
        use crate::conic::{Circle, Circle2};
        use core::f64::consts::TAU;
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        let radius = Length::from_mm(1.0);
        let (sin, cos) = fmath::sin_cos(0.7);
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(cos, sin, 0.0),
        );
        let c = Curve::Circle(Circle::new(frame.unwrap(), radius, Sense::Forward).unwrap());
        let frame = Frame2::new(Point2::ORIGIN, Vec2::new(cos, sin)).unwrap();
        let flat = Curve2::Circle(Circle2::new(frame, radius, Sense::Forward).unwrap());
        let x = Vec3::new(1.0, 0.0, 0.0);
        let is = |a: f64, b: f64| (a - b).abs() <= 8.0 * f64::EPSILON;
        let mut both = 0;
        for power in [0, 3, 10, 20, 28, 30, 34, 40, 45, 48, 50] {
            // Farther out the enclosures of the range's own ends widen.
            let loose = if power <= 20 { 1e-13 } else { 1.0 };
            for sign in [-1.0, 1.0] {
                for i in 0..50 {
                    let lo = sign * (fmath::powi(2.0, power) + 0.37 * f64::from(i));
                    let hi = lo + 6.0;
                    // x = cos(t + 0.7): 1 at -0.7 and -1 at pi - 0.7, where the range has them.
                    let (s, c0) = fmath::sin_cos(lo);
                    let start = fmath::atan2(s, c0);
                    let has = |angle: f64| (angle - start).rem_euclid(TAU) < hi - lo - 1e-9;
                    let most = has(-0.7);
                    let least = has(core::f64::consts::PI - 0.7);
                    both += u32::from(most && least);
                    let boxed = c.enclose_tight_over(lo, hi).x;
                    let ends = c.ends_along(lo, hi, x).unwrap();
                    let reach = flat.extent_over(lo, hi, 0.0).unwrap();
                    let mut axial =
                        AxialRange::new(Point3::ORIGIN, x.normalized().unwrap(), 1e-12).unwrap();
                    axial.add(&c, Extent1d::new(lo, hi).unwrap()).unwrap();
                    let [low, high] = axial.extent().unwrap().range;
                    if most {
                        assert!(boxed.hi >= 1.0 && boxed.hi < 1.0 + loose, "{lo} {boxed:?}");
                        assert!(is(ends[1].x, 1.0) && is(reach.max().x, 1.0), "{lo}");
                        assert!(is(high, 1.0), "{lo} {high}");
                    }
                    if least {
                        assert!(
                            boxed.lo <= -1.0 && boxed.lo > -1.0 - loose,
                            "{lo} {boxed:?}"
                        );
                        assert!(is(ends[0].x, -1.0) && is(reach.min().x, -1.0), "{lo}");
                        assert!(is(low, -1.0), "{lo} {low}");
                    }
                }
            }
        }
        assert!(both > 800, "{both}");
    }
}
