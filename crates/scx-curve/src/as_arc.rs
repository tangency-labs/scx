// Written for solidcorex. Apache-2.0.
//! The circular arc a rational quadratic NURBS curve is (row `PT902`): the circle read-back of
//! the pin's `BSplineCurve::create_analytic_curve`, with its `turns_more_than_once`.
//!
//! The pin samples the curve (`SmCurve::IsArc` on twenty points) and takes it for an arc when
//! the samples lie on one circle within a scaled zero. Here the candidate circle is the one
//! through three points of the curve, and the claim is proved: over each piece (the curve's
//! spans within the range, halved until each turns less than a quarter) the curve and the
//! circle's arc between the piece's ends are within the tolerance of each other both ways,
//! every rounding counted ([`hausdorff_self_about_circle`]). The arc runs from the range's start
//! the way the pieces turn, by the sum of their turns.
//!
//! | pin | here |
//! |---|---|
//! | degree 1 with two control points: an `SmLine` | [`Curve::as_line`], exact |
//! | degree 2 rational: `IsArc(20, scaled zero)`, then the ends within the scaled zero | [`Curve::as_arc`]: proved within `tol` over the whole range |
//! | `turns_more_than_once`: sixteen samples per span, a turn past `2π + 1e-6` is no arc | the pieces' turns summed exactly as angles, the pin's bound kept; a piece turning back is no arc |
//! | the arc's angles in degrees, from the frame's x axis; interior knots doubled for `SmCircle` | radians from the range's start, the frame's x axis through it; [`Circle`] is analytic |
//! | the scaled zero `EFF_ZERO (1 + |C(0.456789)|∞)` | the caller's `tol` |

use core::convert::Infallible;
use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs::circle_deviation::{RefCircle, hausdorff_self_about_circle};

use crate::{Circle, Curve};

/// How far past a whole turn a curve may run and still be read as one arc: the pin's bound
/// in `turns_more_than_once` (`2π + 1e-6`).
const TURN_SLACK: f64 = 1e-6;

impl Curve {
    /// The circle and the angle range of it this curve is over `over`, within `tol` both
    /// ways, proved (module docs): only a rational NURBS curve of degree 2 is read, as the
    /// pin's `create_analytic_curve`. The circle's frame is at its centre with its x axis
    /// through the point at `over`'s start, and its z axis the way the curve turns, so the
    /// range starts at 0. `None` for every other curve, for a range past the curve's domain,
    /// one that turns back or runs more than a whole turn, and one no circle is proved
    /// within `tol` of.
    #[must_use]
    pub fn as_arc(&self, over: Extent1d, tol: f64) -> Option<(Circle, Extent1d)> {
        self.as_arc_within(over, tol)
            .map(|(c, range, _)| (c, range))
    }

    /// [`Curve::as_arc`] with the distance proved: the largest of the pieces' bounds, each
    /// piece and the circle's arc between the piece's ends within it of each other both ways,
    /// at most `tol`. The pieces follow one another round the circle, so the curve runs along
    /// the arc within it in order (row SD13: a section circle proved along a NURBS edge that
    /// is a circle).
    #[must_use]
    pub fn as_arc_within(&self, over: Extent1d, tol: f64) -> Option<(Circle, Extent1d, f64)> {
        free(self.as_arc_by(over, tol, &mut |_| Ok(())))
    }

    /// [`Curve::as_arc_within`] with each piece's proof paid for before it is made: `pay` is given
    /// its work, a unit and one more for every 64 poles of the curve, which every piece's proof reads,
    /// and may refuse it or stop.
    ///
    /// # Errors
    ///
    /// `pay`'s own.
    pub fn as_arc_by<E>(
        &self,
        over: Extent1d,
        tol: f64,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<(Circle, Extent1d, f64)>, E> {
        match self {
            Self::Nurbs(n) if n.degree() == 2 && n.weights().is_some() => {
                self.along_arc_by(over, tol, pay)
            }
            _ => Ok(None),
        }
    }

    /// [`Curve::as_arc_within`] of a NURBS curve of any degree (row `PF9133`: an edge that runs
    /// along an arc by a pace of its own, with no speed at an end). The bound is of two point
    /// sets with common ends: a curve of higher degree may turn back on itself within a piece,
    /// which is not asked, so nothing is said of its length.
    #[must_use]
    pub fn runs_along_arc(&self, over: Extent1d, tol: f64) -> Option<(Circle, Extent1d, f64)> {
        free(self.along_arc_by(over, tol, &mut |_| Ok(())))
    }

    /// [`Curve::runs_along_arc`], each piece's proof paid as by [`Curve::as_arc_by`].
    fn along_arc_by<E>(
        &self,
        over: Extent1d,
        tol: f64,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<(Circle, Extent1d, f64)>, E> {
        let Some(circle) = self.circle_through(over, tol) else {
            return Ok(None);
        };
        let on = self.stays_on_circle_by(over, &circle, tol, pay)?;
        Ok(on.and_then(|(turned, within)| Some((circle, Extent1d::new(0.0, turned)?, within))))
    }

    /// The circle through three points of a NURBS curve over `over`, its frame's x axis through the
    /// first; `None` for any other curve, a range past its domain and points on a line.
    fn circle_through(&self, over: Extent1d, tol: f64) -> Option<Circle> {
        let Self::Nurbs(n) = self else { return None };
        let domain = n.domain();
        if !(tol.is_finite()
            && tol > 0.0
            && over.length() > 0.0
            && over.min() >= domain.min()
            && over.max() <= domain.max())
        {
            return None;
        }
        let at = |f: f64| self.point(over.min() + over.length() * f);
        let (a, b, c) = (at(0.0), at(1.0 / 3.0), at(2.0 / 3.0));
        let (center, z) = circumcircle(a, b, c)?;
        let frame = Frame::new(center, z, a - center)?;
        let radius = a.distance(center);
        Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()
    }

    /// The turn of a NURBS curve over `over` about `circle`, the way of the circle's frame, and
    /// twice the distance proved between it and the circle's arc between its ends (the largest
    /// of its pieces'), at most `tol`. `None` as for [`Curve::runs_along_arc`].
    #[must_use]
    pub fn stays_on_circle(&self, over: Extent1d, circle: &Circle, tol: f64) -> Option<(f64, f64)> {
        free(self.stays_on_circle_by(over, circle, tol, &mut |_| Ok(())))
    }

    /// [`Curve::stays_on_circle`], each piece's proof paid as by [`Curve::as_arc_by`].
    ///
    /// # Errors
    ///
    /// `pay`'s own.
    pub fn stays_on_circle_by<E>(
        &self,
        over: Extent1d,
        circle: &Circle,
        tol: f64,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<(f64, f64)>, E> {
        let Self::Nurbs(n) = self else {
            return Ok(None);
        };
        let frame = circle.frame();
        let reference = RefCircle {
            center: frame.origin().to_vec(),
            x_axis: frame.x().as_vec(),
            y_axis: frame.y().as_vec(),
            radius: circle.radius().mm(),
        };
        let (mut turned, mut within) = (0.0, 0.0_f64);
        for piece in pieces(n, over) {
            let Some((turn, h)) = proved_piece(self, n, piece, &reference, tol, pay)? else {
                return Ok(None);
            };
            turned += turn;
            within = within.max(h);
        }
        // the pin's `turns_more_than_once` bound
        Ok((turned <= TAU + TURN_SLACK).then_some((turned, within)))
    }
}

/// The answer of a proof that nobody pays for.
fn free<T>(answer: Result<Option<T>, Infallible>) -> Option<T> {
    let Ok(found) = answer;
    found
}

/// The centre of the circle through `a`, `b` and `c`, and the unit normal of their plane
/// that turns from `a` through `b` to `c`; `None` when they lie on a line.
fn circumcircle(a: Point3, b: Point3, c: Point3) -> Option<(Point3, Vec3)> {
    let (u, v) = (b - a, c - a);
    let w = u.cross(v);
    let ww = w.dot(w);
    if !(ww > 0.0 && ww.is_finite()) {
        return None;
    }
    let to = (v * u.dot(u) - u * v.dot(v)).cross(w) / (2.0 * ww);
    Some((a + to, w))
}

/// The curve's spans within `over`, each cut by the range's ends.
fn pieces(n: &NurbsCurve<3>, over: Extent1d) -> impl Iterator<Item = Extent1d> + '_ {
    let mut lo = over.min();
    n.knot_vector()
        .breakpoints_from(over.min())
        .map(|(u, _)| u)
        .skip_while(move |&u| u <= over.min())
        .take_while(move |&u| u < over.max())
        .chain(core::iter::once(over.max()))
        .filter_map(move |hi| {
            let piece = if hi > lo { Extent1d::new(lo, hi) } else { None };
            lo = hi;
            piece
        })
}

/// The turn of the piece `over` of `n` (`curve`'s form), when it runs along `reference`
/// within `tol` both ways and turns forward, and the largest bound proved of its parts; it is
/// halved while its ends' turn is not under a quarter, which ends: a piece too short to halve
/// turns back or is refused. Each part is paid for first (`pay`, see [`Curve::as_arc_by`]).
fn proved_piece<E>(
    curve: &Curve,
    n: &NurbsCurve<3>,
    over: Extent1d,
    reference: &RefCircle,
    tol: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<(f64, f64)>, E> {
    let work = 1 + n.points().len() as u64 / 64;
    let turn_of = |piece: Extent1d| {
        turn(
            reference,
            curve.point(piece.min()),
            curve.point(piece.max()),
        )
    };
    let mut stack = vec![over];
    let (mut total, mut within) = (0.0, 0.0_f64);
    while let Some(piece) = stack.pop() {
        pay(work)?;
        let turn = turn_of(piece);
        if turn >= PI {
            // a turn back: no arc the way the curve started
            return Ok(None);
        }
        if turn >= FRAC_PI_2 {
            let mid = piece.mid();
            let halves = (
                Extent1d::new(piece.min(), mid),
                Extent1d::new(mid, piece.max()),
            );
            let (true, (Some(first), Some(second))) =
                (mid > piece.min() && mid < piece.max(), halves)
            else {
                return Ok(None);
            };
            stack.extend([second, first]);
            continue;
        }
        // the piece against itself: twice its distance from the arc between its ends
        let h = match hausdorff_self_about_circle(n, piece, reference) {
            Ok(Some(h)) if h <= tol => h,
            _ => return Ok(None),
        };
        total += turn;
        within = within.max(h);
    }
    Ok(Some((total, within)))
}

/// The turn about `reference`'s axis from `p` to `q`, in `[0, 2π)`.
fn turn(reference: &RefCircle, p: Point3, q: Point3) -> f64 {
    let angle = |r: Point3| {
        let d = r.to_vec() - reference.center;
        fmath::atan2(d.dot(reference.y_axis), d.dot(reference.x_axis))
    };
    (angle(q) - angle(p)).rem_euclid(TAU)
}
