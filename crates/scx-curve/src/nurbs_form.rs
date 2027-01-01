// Written for solidcorex. Apache-2.0.
//! The NURBS form of a curve over a bounded extent: the exact B-spline each kind is, and the
//! map between the curve's parameter and the form's (research 88, area curve slice 1).
//!
//! Ported from the pin's `eval/form.rs` (`curve`, `conic`, `cut_to`, `arcs`, `quarters`,
//! `param`, `angle`) and the analytic kinds' `make_nurb` (`Parabola::make_nurb`,
//! `Hyperbola::make_nurb`, the ellipse's `make_nurb_owned_with_edge_tol` and its
//! `PolarConversion`). The pin kept a NURB twin on every analytic curve; scx keeps the
//! analytic data only (63 §3.2) and builds the form when a caller asks for it.
//!
//! - **Line:** degree 1 over the extent, on the line's own parameter.
//! - **Circle and ellipse:** the quarter arcs of [`Arcs::turn`] over one turn of `2 pi`,
//!   on its quarter grid from the frame's `x` ([`Arcs::bezier`], whose partial end spans
//!   are the pin's `cut_to`). The form's parameter is the arcs' parameter
//!   ([`Arcs::parameter`] of the angle), the pin's `param` scaled by `pi/2`: every form on
//!   one frame has the same parameter at the same angle. An ellipse is the circle's form
//!   scaled by its semi-axes, exact because its parameter is the eccentric angle.
//! - **Parabola:** the quadratic Bezier through the ends, its middle control point where the
//!   end tangents meet, from the parameters in closed form (as the hyperbola's; the pin
//!   intersects the two tangents, which loses it as the arc gets straight: PF7103). The
//!   parabola is quadratic in its parameter, so the form is exact on the same parameter.
//! - **Hyperbola:** the rational quadratic Bezier through the ends, its middle control point
//!   where the end tangents meet and its middle weight `cosh h` (`h` half the extent), which
//!   puts the extent's middle on the form. The form's parameter `s` over the same extent
//!   `[a, b]` maps to the hyperbola's by `t = m + 2 atanh(tanh(h/2) (2u - 1))`, `u = (s -
//!   a) / (b - a)`, `m` the middle: the hyperbolic twin of a circle's arc (`tan` to `tanh`).
//!   [`FormMap`] takes it from the nearer end, where `tanh` would round to its limit over a
//!   wide extent and `m` off the middle of a short one.
//! - **NURBS:** the curve restricted to the extent, on its own parameter.
//!
//! Deviations from the pin: the pin's ellipse twin was SMLib's approximation within an angle
//! tolerance (`elliptical_arc_tol`), with the analytic domain moved to the twin's ends near
//! the quarter angles; here the ellipse's form is exact on the quarter grid like the
//! circle's, so nothing moves. The pin's owner arguments (a generator of an extrusion or a
//! revolution) were unported dispatch gaps there; the surface builds its own form here
//! (`scx-surface` `to_nurbs`).

use core::cmp::Ordering;
use core::f64::consts::{LN_2, TAU};
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::arc_length::{ArcLengthError, AtLength, point_rounding};
use scx_nurbs::length::{LengthBracket, LengthError};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::arcs::Arcs;
use crate::error::{CurveError, Degenerate};
use crate::{Curve, Curve2, Ellipse, Hyperbola, Parabola};

/// How a form's parameter relates to its curve's.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FormMap {
    /// The same parameter (a line, a parabola, a NURBS curve).
    Same,
    /// The quarter arcs of a turn: the form's parameter is [`Arcs::parameter`] of the
    /// curve's angle (a circle, an ellipse).
    Arcs(Arcs),
    /// A hyperbola's extent `[a, b]`: the form's parameter `s` in `[a, b]` is the
    /// hyperbola's `m + 2 atanh(tanh(h/2) (2u - 1))`, `u = (s - a) / (b - a)` (module docs).
    Boost {
        /// The extent's start.
        a: f64,
        /// The extent's end.
        b: f64,
    },
}

impl FormMap {
    /// The form's parameter at the curve's parameter `t`. A [`FormMap::Boost`] takes the
    /// extent's ends to themselves exactly and never decreases over it; past an end it answers
    /// that end.
    #[must_use]
    pub fn to_form(self, t: f64) -> f64 {
        match self {
            Self::Same => t,
            Self::Arcs(arcs) => arcs.parameter(t),
            Self::Boost { a, b } => boost_to_form(a, b, t),
        }
    }

    /// The curve's parameter at the form's parameter `s`. A [`FormMap::Boost`] takes the
    /// extent's ends to themselves exactly and never decreases over it; past an end it answers
    /// that end. It undoes [`FormMap::to_form`] only as far as `s` resolves `t`: over a wide
    /// extent the ends of the curve's parameter crowd into few doubles of the form's.
    #[must_use]
    pub fn from_form(self, s: f64) -> f64 {
        match self {
            Self::Same => s,
            Self::Arcs(arcs) => arcs.angle(s),
            Self::Boost { a, b } => boost_from_form(a, b, s),
        }
    }
}

/// `2^-64`: what the boost maps hold a ratio of distances at. Over an end's neighbourhood the
/// ratio, or its reciprocal, passes the largest double while the distance it gives is an ordinary
/// one; times this it does so only where that distance rounds to zero. A power of two, so it
/// rounds nothing by itself.
const HELD: f64 = f64::from_bits((1023 - 64) << 52);

/// The form's parameter at a hyperbola's `t`, for its form over `[lo, hi]`. With `n` and `f` the
/// distances from `t` to the nearer end and to the farther, the module's map puts `s` at
/// `L / (1 + x)` from the nearer end, `x = sinh(f / 2) / sinh(n / 2)` and `L` the extent: `x` is
/// taken as a ratio of `1 - e^-f` to `1 - e^-n` times `e^((f - n) / 2)`, the latter in two halves,
/// which stay in the normal range, and all of it times [`HELD`].
///
/// Within `gamma(12 + 2 h)` of its distance to the nearer end, `h` half the extent, plus one
/// least positive double, plus the rounding of `s` itself. Counted: two for each `1 - e^-d`; one
/// and `h` for each half of the exponential; three divisions in `x`; then the sum, `L` and the last
/// division. No step before the last rounds under the normal range unless the distance is under half
/// the least positive double; the last, back from [`HELD`], may, by at most half of one.
///
/// `lo` and `hi`, and a parameter past them, answer the end as it was given. Between them every
/// step is correctly rounded and monotone in `t`, one formula on each side of the middle, which
/// goes to the middle and where both sides stop, so the result never decreases; and the map over
/// `[-hi, -lo]` is this one mirrored, to the bit.
fn boost_to_form(lo: f64, hi: f64, t: f64) -> f64 {
    if t <= lo {
        return lo;
    }
    if t >= hi {
        return hi;
    }
    let share = |near: f64, far: f64| {
        let grown = |d: f64| -fmath::exp_m1(-d);
        let fall = fmath::exp(0.25 * (near - far));
        // `x`, times `HELD`; past the largest double the distance is zero
        let x = grown(far) / (grown(near) / HELD) / fall / fall;
        (hi - lo) / (HELD + x) * HELD
    };
    let (l, r) = (t - lo, hi - t);
    match l.partial_cmp(&r) {
        Some(Ordering::Less) => no_more(lo + share(l, r), middle(lo, hi)),
        Some(Ordering::Greater) => no_less(hi - share(r, l), middle(lo, hi)),
        Some(Ordering::Equal) => middle(lo, hi),
        // not a number stays so
        None => f64::NAN,
    }
}

/// The hyperbola's parameter at its form's `s` over `[lo, hi]`, the inverse of
/// [`boost_to_form`]: from the nearer end, `log(1 + y)`, `y = 2 sinh h / (x + e^-h)`, `x` the
/// farther distance of `s` over the nearer, held times [`HELD`].
///
/// Within `gamma(7 + h)` of the smaller of 1 and its distance to the nearer end, plus three least
/// positive doubles, plus the rounding of that distance and of `t`: `y` has two and `h` from
/// `sinh h`, four from its denominator and one from the division, and the logarithm passes on at
/// most that. Under the normal range `h`, `y / 2` and the logarithm each round by at most half a
/// least positive double, the first two counted twice in `y`. The ends and the order are kept as
/// there. `sinh h` is finite for every form there is, whose weight is `cosh h`.
fn boost_from_form(lo: f64, hi: f64, s: f64) -> f64 {
    if s <= lo {
        return lo;
    }
    if s >= hi {
        return hi;
    }
    let h = 0.5 * (hi - lo);
    let (sh, e) = (fmath::sinh(h), fmath::exp(-h));
    // `HELD` back out of `x`: on `sinh h` where that is large, on the quotient where it is
    // small, so neither passes the range of a double. One choice for the whole extent.
    let (sh, back) = if sh >= 1.0 {
        (sh * HELD, 1.0)
    } else {
        (sh, HELD)
    };
    let run = |near: f64, far: f64| {
        let half = sh / (far / (near / HELD) + HELD * e) * back;
        let y = 2.0 * half;
        if y.is_finite() {
            fmath::ln_1p(y)
        } else {
            // `y` overflows in the last `log 2` of `h`, beside the middle: `log y`, and no
            // less than the other formula's last, which keeps the order
            no_less(LN_2 + fmath::ln(half), fmath::ln_1p(f64::MAX))
        }
    };
    let (l, r) = (s - lo, hi - s);
    match l.partial_cmp(&r) {
        Some(Ordering::Less) => no_more(lo + run(l, r), middle(lo, hi)),
        Some(Ordering::Greater) => no_less(hi - run(r, l), middle(lo, hi)),
        Some(Ordering::Equal) => middle(lo, hi),
        // not a number stays so
        None => f64::NAN,
    }
}

/// The middle of `[lo, hi]`, where the two halves of a boost map meet.
fn middle(lo: f64, hi: f64) -> f64 {
    0.5 * (lo + hi)
}

/// `x`, or `most` past it; not a number stays so.
fn no_more(x: f64, most: f64) -> f64 {
    if x > most { most } else { x }
}

/// `x`, or `least` short of it; not a number stays so.
fn no_less(x: f64, least: f64) -> f64 {
    if x < least { least } else { x }
}

/// A curve's NURBS form over an extent ([`Curve::nurbs_form`]).
#[derive(Debug, Clone, PartialEq)]
pub struct NurbsForm {
    /// The form: the curve over the extent, exactly, within the rounding of its control
    /// data.
    pub curve: Arc<NurbsCurve<3>>,
    /// The map between the curve's parameter and the form's.
    pub map: FormMap,
}

impl Curve {
    /// The NURBS form of the curve over `over` (module docs): the form is the curve's image
    /// of `over`, and `map` takes the curve's parameter to the form's; the form's domain is
    /// `over` mapped.
    ///
    /// # Errors
    ///
    /// [`Degenerate::Extent`] for an extent of no length; [`CurveError::OutsideDomain`] for
    /// a circle or an ellipse over more than one turn, or an extent past a NURBS curve's
    /// domain; [`CurveError::NotFinite`] where a hyperbola's ends overflow; a NURBS cause
    /// from building the form ([`CurveError::Nurbs`]).
    pub fn nurbs_form(&self, over: Extent1d) -> crate::Result<NurbsForm> {
        let (lo, hi) = (over.min(), over.max());
        if lo >= hi {
            return Err(CurveError::Degenerate(Degenerate::Extent { at: lo }));
        }
        let (curve, map) = match self {
            Self::Line(l) => {
                let (p, q) = (l.point(lo), l.point(hi));
                let k = KnotVector::new(1, vec![lo, lo, hi, hi])?;
                (
                    NurbsCurve::new(k, vec![p.to_array(), q.to_array()], None)?,
                    FormMap::Same,
                )
            }
            Self::Circle(c) => {
                let r = c.radius().mm();
                conic_form(c.frame(), r, r * c.sense().sign(), over)?
            }
            Self::Ellipse(e) => ellipse_form(e, over)?,
            Self::Parabola(p) => (parabola_form(p, lo, hi)?, FormMap::Same),
            Self::Hyperbola(h) => (hyperbola_form(h, lo, hi)?, FormMap::Boost { a: lo, b: hi }),
            Self::Nurbs(n) => {
                let Self::Nurbs(cut) = self.restrict(over)? else {
                    unreachable!("a NURBS curve restricts to a NURBS curve")
                };
                return Ok(NurbsForm {
                    curve: if Arc::ptr_eq(&cut, n) { n.clone() } else { cut },
                    map: FormMap::Same,
                });
            }
        };
        Ok(NurbsForm {
            curve: Arc::new(curve),
            map,
        })
    }
}

impl Curve {
    /// The parameter `length` (negative: backwards) along the curve from `start`, within
    /// `over`, enclosed to `accuracy`: the pin's `Curve::find_parameter_at_arc_length_within`.
    /// A line's and a circle's are closed forms (the pin's line and `arc_bound` brackets: the
    /// parameter is `start` plus the length over the speed, the bound the evaluation's
    /// rounding); every other kind's bisects its own length brackets
    /// ([`Curve::length_bracket`], through [`scx_nurbs::arc_length::parameter_by_brackets`]),
    /// in its own parameter (PF2985: the pin, and scx before, bisected its NURBS form's,
    /// certified for the form's rounded control points and mapped parameter, not the curve).
    /// A length past `over`'s end in the direction asked gives [`AtLength::PastEnd`].
    ///
    /// # Errors
    ///
    /// Those of [`Curve::length_bracket`] for `over`; [`CurveError::ArcLength`] with the
    /// causes of [`scx_nurbs::arc_length::parameter_by_brackets`].
    pub fn parameter_at_length(
        &self,
        over: Extent1d,
        start: f64,
        length: f64,
        accuracy: f64,
    ) -> crate::Result<AtLength> {
        let speed = match self {
            Self::Line(l) => l.direction().length(),
            Self::Circle(c) => c.radius().mm(),
            _ => {
                return scx_nurbs::arc_length::parameter_by_brackets(
                    over,
                    start,
                    length,
                    accuracy,
                    |range, width| {
                        let b = self.length_bracket(range, width)?;
                        Ok((b.lower, b.upper))
                    },
                    |t| self.rounding_at(t),
                );
            }
        };
        if !(accuracy.is_finite() && accuracy > 0.0) {
            return Err(ArcLengthError::Accuracy { accuracy }.into());
        }
        if !length.is_finite() {
            return Err(ArcLengthError::Length { length }.into());
        }
        if !(over.min() <= start && start <= over.max()) {
            return Err(ArcLengthError::StartOutside {
                start,
                domain: over,
            }
            .into());
        }
        let at = start + length / speed;
        let rounding = |t: f64| {
            let p = self.point(t);
            let size = p.x.abs().max(p.y.abs()).max(p.z.abs());
            // the evaluation's rounding (degree 1 for the line, 2 for the arc) and that of
            // the parameter's sum and quotient, as length
            point_rounding(if matches!(self, Self::Line(_)) { 1 } else { 2 }, size)
                + gamma(3) * speed * t.abs()
        };
        Ok(if at > over.max() {
            AtLength::PastEnd {
                param: over.max(),
                bound: rounding(over.max()),
            }
        } else if at < over.min() {
            AtLength::PastEnd {
                param: over.min(),
                bound: rounding(over.min()),
            }
        } else {
            AtLength::Reached {
                param: at,
                bound: rounding(at),
            }
        })
    }

    /// The curve's length over `range` as a certified bracket no wider than `width` where
    /// the rounding lets it be (the pin's `Curve::length_reached`): a line's and a circle's
    /// are their speed times the parameter's span, an ellipse's its speed's cosine series
    /// (`ellipse_length`; PF2976: the pin takes its B-spline's, which runs out of pieces
    /// before a narrow width) where that is within its cost and its floor is not past the
    /// width and the pieces' and it is not the dearer (PF2985), a conic's otherwise its own
    /// pieces' (`conic_length`; PF2982: the pin takes its B-spline twin's, which is certified
    /// for the twin's rounded control points, not the conic), a NURBS curve's its own over
    /// `range` ([`NurbsCurve::length_bracket`]; not a restriction's, whose inserted knots
    /// round its points), a bracket wider than asked returned as it stands with
    /// [`LengthBracket::short`] naming why.
    ///
    /// # Errors
    ///
    /// [`CurveError::Length`] for a `width` not finite and not negative; those of
    /// [`Curve::nurbs_form`] for `range`, and the causes of the bracket.
    pub fn length_bracket(&self, range: Extent1d, width: f64) -> crate::Result<LengthBracket> {
        if !(width.is_finite() && width >= 0.0) {
            return Err(LengthError::Width { width }.into());
        }
        if let Self::Ellipse(e) = self {
            let (a, b) = (e.semi_x().mm(), e.semi_y().mm());
            // the series or the pieces, decided up front (PF2985)
            if let crate::conic_length::EllipseRoute::Series(plan) =
                crate::conic_length::ellipse_route(a, b, range, width)
                && let Some(b) = crate::ellipse_length::bracket(a, b, range, width, plan)
            {
                return Ok(b);
            }
        }
        let speed = match self {
            Self::Line(l) => l.direction().length(),
            Self::Circle(c) => c.radius().mm(),
            Self::Nurbs(n) => {
                self.length_range(range)?;
                return Ok(n.length_bracket(range, width)?);
            }
            _ => {
                let (conic, lo, hi) = self.conic_parts(range)?;
                return Ok(scx_nurbs::length::bracket_by_halving(
                    conic.parts(lo, hi)?,
                    width,
                )?);
            }
        };
        // the speed (a vector's length, or exact), the span and their product, each rounded
        let length = speed * (range.max() - range.min());
        let rounding = gamma(4) * length;
        Ok(LengthBracket {
            lower: (length - rounding).max(0.0),
            upper: length + rounding,
            pieces: 1,
            short: None,
        })
    }

    /// Whether the curve's length over `range` is at most `limit`, certified (the pin's
    /// `Curve::proved_length_at_most`): `Some(true)` where proved at most, `Some(false)`
    /// where proved more, `None` where `most` pieces or the rounding do not settle it. A
    /// line's and a circle's from their closed forms, a conic's from its own pieces (PF2982),
    /// a NURBS curve's from its own ([`NurbsCurve::length_at_most`]), as
    /// [`Curve::length_bracket`].
    ///
    /// # Errors
    ///
    /// As [`Curve::length_bracket`], with [`LengthError::Width`] for the limit.
    pub fn length_at_most(
        &self,
        range: Extent1d,
        limit: f64,
        most: usize,
    ) -> crate::Result<Option<bool>> {
        self.at_most(range, limit, most, &mut |_| Ok(()))
    }

    /// [`Curve::length_at_most`], the same answer, every piece charged to `budget`, and `stop` asked,
    /// before the piece is made. `most` bounds the halving: the pieces a NURBS curve's knots cut are
    /// made, and charged, however many they are.
    ///
    /// # Errors
    ///
    /// As [`Curve::length_at_most`]; [`CurveError::Exhausted`] and [`CurveError::Stopped`].
    pub fn length_at_most_paid(
        &self,
        range: Extent1d,
        limit: f64,
        most: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> crate::Result<Option<bool>> {
        let mut pay = |pieces: u64| -> crate::Result<()> {
            stop.check()?;
            Ok(budget.charge(pieces)?)
        };
        // asked of nothing: a poll
        pay(0)?;
        self.at_most(range, limit, most, &mut pay)
    }

    fn at_most(
        &self,
        range: Extent1d,
        limit: f64,
        most: usize,
        pay: &mut impl FnMut(u64) -> crate::Result<()>,
    ) -> crate::Result<Option<bool>> {
        if !(limit.is_finite() && limit >= 0.0) {
            return Err(LengthError::Width { width: limit }.into());
        }
        match self {
            Self::Line(_) | Self::Circle(_) => {
                pay(1)?;
                let b = self.length_bracket(range, 0.0)?;
                Ok(if b.upper <= limit {
                    Some(true)
                } else if b.lower > limit {
                    Some(false)
                } else {
                    None
                })
            }
            Self::Nurbs(n) => {
                self.length_range(range)?;
                n.length_at_most_paid(range, limit, most, pay)
            }
            _ => {
                let (conic, lo, hi) = self.conic_parts(range)?;
                pay(1)?;
                let parts = conic.parts(lo, hi)?;
                pay(u64::try_from(parts.len().saturating_sub(1)).unwrap_or(u64::MAX))?;
                scx_nurbs::length::at_most_by_halving_paid(parts, limit, most, pay)
            }
        }
    }

    /// The curve's length over `range` as a certified bracket, asked `width` wide, where it is proved at
    /// most `limit`; `None` where it is not. Every piece is charged to `budget`, and `stop` asked,
    /// before the piece is made. A line and a circle by their closed forms, for one unit; an ellipse by
    /// its pieces, not by its series.
    ///
    /// # Errors
    ///
    /// As [`Curve::length_bracket`], with [`LengthError::Width`] for the limit too;
    /// [`CurveError::Exhausted`] and [`CurveError::Stopped`].
    pub fn length_up_to(
        &self,
        range: Extent1d,
        limit: f64,
        width: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> crate::Result<Option<LengthBracket>> {
        let mut pay = |pieces: u64| -> crate::Result<()> {
            stop.check()?;
            Ok(budget.charge(pieces)?)
        };
        // asked of nothing: a poll
        pay(0)?;
        match self {
            Self::Line(_) | Self::Circle(_) => {
                pay(1)?;
                if !(limit.is_finite() && limit >= 0.0) {
                    return Err(LengthError::Width { width: limit }.into());
                }
                let b = self.length_bracket(range, width)?;
                Ok((b.upper <= limit).then_some(b))
            }
            Self::Nurbs(n) => {
                self.length_range(range)?;
                n.length_up_to(range, limit, width, &mut pay)
            }
            _ => {
                let (conic, lo, hi) = self.conic_parts(range)?;
                pay(1)?;
                let parts = conic.parts(lo, hi)?;
                pay(u64::try_from(parts.len().saturating_sub(1)).unwrap_or(u64::MAX))?;
                scx_nurbs::length::bracket_up_to_by_halving(parts, limit, width, &mut pay)
            }
        }
    }

    /// `range` checked as [`Curve::nurbs_form`] checks it: of some length, and within a
    /// NURBS curve's domain.
    fn length_range(&self, range: Extent1d) -> crate::Result<()> {
        let (lo, hi) = (range.min(), range.max());
        if lo >= hi {
            return Err(CurveError::Degenerate(Degenerate::Extent { at: lo }));
        }
        if let Self::Nurbs(n) = self {
            let domain = n.domain();
            if lo < domain.min() || hi > domain.max() {
                return Err(CurveError::OutsideDomain {
                    extent: range,
                    domain,
                });
            }
        }
        Ok(())
    }

    /// An ellipse's, a parabola's or a hyperbola's own form over `range`, checked as
    /// [`Curve::nurbs_form`] checks it (an ellipse over at most a turn, a hyperbola's ends
    /// finite); any other kind (one whose form is not a conic's) as its form's
    /// [`Degenerate`] cause.
    fn conic_parts(
        &self,
        range: Extent1d,
    ) -> crate::Result<(crate::conic_length::Conic, f64, f64)> {
        use crate::conic_length::Conic;
        self.length_range(range)?;
        let (lo, hi) = (range.min(), range.max());
        let conic = match self {
            Self::Ellipse(e) => {
                let arcs = Arcs::turn(TAU);
                if !arcs.fits(arcs.parameter(lo), arcs.parameter(hi)) {
                    let domain = Extent1d::new(lo, lo + TAU).unwrap_or(range);
                    return Err(CurveError::OutsideDomain {
                        extent: range,
                        domain,
                    });
                }
                Conic::Ellipse {
                    a: e.semi_x().mm(),
                    b: e.semi_y().mm(),
                }
            }
            Self::Hyperbola(h) => {
                if !(h.point(lo).is_finite() && h.point(hi).is_finite()) {
                    return Err(CurveError::NotFinite(crate::error::Part::Origin));
                }
                Conic::Hyperbola {
                    a: h.semi_x().mm(),
                    b: h.semi_y().mm(),
                }
            }
            Self::Parabola(p) => Conic::Parabola { f: p.focal().mm() },
            _ => return Err(CurveError::Degenerate(Degenerate::Extent { at: lo })),
        };
        Ok((conic, lo, hi))
    }

    /// The ends of the curve over `range` and how far each may be from the exact one: the
    /// evaluated points within the rounding of their form's degree (the pin's
    /// `ends_with_rounding`). `None` where the rounding is not finite.
    fn ends_with_rounding(&self, range: Extent1d) -> Option<(Point3, Point3, f64)> {
        let (p, q) = (self.point(range.min()), self.point(range.max()));
        let size = [p.x, p.y, p.z, q.x, q.y, q.z]
            .iter()
            .fold(0.0_f64, |m, v| m.max(v.abs()));
        let e = point_rounding(self.rounding_degree(), size);
        e.is_finite().then_some((p, q, e))
    }

    /// The degree whose rounding an evaluated point carries (the pin's
    /// `evaluation_rounding`): a line's 1, a NURBS curve's own, every other kind's 2.
    fn rounding_degree(&self) -> usize {
        match self {
            Self::Line(_) => 1,
            Self::Nurbs(n) => n.degree(),
            _ => 2,
        }
    }

    /// How far the evaluated point at `t` may be from the exact one ([`point_rounding`] of
    /// its largest coordinate, as [`Curve::ends_with_rounding`]); `None` where not finite.
    fn rounding_at(&self, t: f64) -> Option<f64> {
        let p = self.point(t);
        let e = point_rounding(
            self.rounding_degree(),
            p.x.abs().max(p.y.abs()).max(p.z.abs()),
        );
        e.is_finite().then_some(e)
    }

    /// Whether the curve over `range` and `other` over `other_range` are proved within
    /// `budget` of each other: every point of each within `budget` of a point of the other,
    /// rounding included (the pin's `Curve::proved_within`, #17098).
    ///
    /// A curve of length at most `L` whose ends are `c` apart lies in the ellipse with its
    /// ends as foci and major axis `L`, every point of which is within the semi-minor axis
    /// `b = sqrt(L^2 - c^2) / 2` of the chord; every point of the chord is within `b` of the
    /// curve. So each curve is within its `b` of its chord, and the two chords, paired end to
    /// end either way round, within the larger end distance of each other. `L` is
    /// [`Curve::length_bracket`]'s upper end, asked as narrow as the budget needs. `false`
    /// where no bound fits the budget: a length or end with no certified bound, or curves
    /// farther apart.
    #[must_use]
    pub fn proved_within(
        &self,
        range: Extent1d,
        other: &Self,
        other_range: Extent1d,
        budget: f64,
    ) -> bool {
        if !(budget.is_finite() && budget > 0.0) {
            return false;
        }
        let (Some(a), Some(b)) = (
            self.ends_with_rounding(range),
            other.ends_with_rounding(other_range),
        ) else {
            return false;
        };
        let dist = |p: Point3, q: Point3| (p - q).length() * (1.0 + gamma(4));
        let ends = dist(a.0, b.0)
            .max(dist(a.1, b.1))
            .min(dist(a.0, b.1).max(dist(a.1, b.0)))
            + 2.0 * (a.2 + b.2);
        // what is left of the budget for the two curves' distances to their chords
        let room = (budget - ends) / (2.0 * (1.0 + gamma(4)));
        if room.is_nan() || room <= 0.0 {
            return false;
        }
        [(self, range, a), (other, other_range, b)]
            .into_iter()
            .all(|(curve, r, (p, q, e))| {
                // the exact chord is at least the computed one less both ends' rounding
                let chord = (((p - q).length() - 2.0 * e) * (1.0 - gamma(4))).max(0.0);
                // the longest length whose semi-minor axis is `room`
                let longest = (chord * chord + 4.0 * room * room).sqrt() * (1.0 - gamma(4));
                let width = longest - chord;
                if width.is_nan() || width <= 0.0 {
                    return false;
                }
                let Ok(bracket) = curve.length_bracket(r, width) else {
                    return false;
                };
                let upper = bracket.upper;
                let semi_minor =
                    (upper * upper - chord * chord).max(0.0).sqrt() * 0.5 * (1.0 + gamma(4));
                !semi_minor.is_nan() && semi_minor <= room
            })
    }
}

impl Curve {
    /// The curve's NURBS form over `over` ([`Curve::nurbs_form`]) with its domain `over`:
    /// the form's knots moved and scaled from its domain onto `over` (a circle's or an
    /// ellipse's form runs over the extent mapped onto its arcs' parameter; every other
    /// kind's already runs over `over`). Its ends are the curve's points at `over`'s ends;
    /// inside, its parameter is not the curve's (its map is [`NurbsForm::map`] composed with
    /// the move). For callers that join forms end to start on the curves' own intervals
    /// (a draft's joined edges, the constructors of `scx-make`).
    ///
    /// # Errors
    ///
    /// Those of [`Curve::nurbs_form`].
    pub fn nurbs_over(&self, over: Extent1d) -> crate::Result<NurbsCurve<3>> {
        let form = self.nurbs_form(over)?;
        let curve = Arc::unwrap_or_clone(form.curve);
        let from = curve.domain();
        if from == over {
            return Ok(curve);
        }
        let (f0, f1) = (from.min(), from.max());
        let (t0, t1) = (over.min(), over.max());
        let scale = (t1 - t0) / (f1 - f0);
        let knots = curve
            .knots()
            .iter()
            .map(|&k| match k {
                // the ends exactly
                _ if k == f0 => t0,
                _ if k == f1 => t1,
                _ => t0 + (k - f0) * scale,
            })
            .collect();
        let k = KnotVector::new(curve.degree(), knots)?;
        let weights = curve.weights().map(<[f64]>::to_vec);
        Ok(NurbsCurve::new(k, curve.points().to_vec(), weights)?)
    }
}

fn ellipse_form(e: &Ellipse, over: Extent1d) -> crate::Result<(NurbsCurve<3>, FormMap)> {
    conic_form(
        e.frame(),
        e.semi_x().mm(),
        e.semi_y().mm() * e.sense().sign(),
        over,
    )
}

/// `O + rx cos t x + ry sin t y` over `over` (at most one turn) on the quarter arcs of a
/// turn of `2 pi` (the pin's `conic`; `cut_to` is [`Arcs::bezier`]'s partial end spans).
fn conic_form(
    frame: &Frame,
    rx: f64,
    ry: f64,
    over: Extent1d,
) -> crate::Result<(NurbsCurve<3>, FormMap)> {
    let arcs = Arcs::turn(TAU);
    let (lo, hi) = (arcs.parameter(over.min()), arcs.parameter(over.max()));
    if !arcs.fits(lo, hi) {
        let domain = Extent1d::new(over.min(), over.min() + TAU).unwrap_or(over);
        return Err(CurveError::OutsideDomain {
            extent: over,
            domain,
        });
    }
    let (knots, ctrl) = arcs.bezier(lo, hi);
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let points = ctrl
        .iter()
        .map(|&(c, s, _)| (o + x * (rx * c) + y * (ry * s)).to_array())
        .collect();
    let weights = ctrl.iter().map(|&(_, _, w)| w).collect();
    let k = KnotVector::new(2, knots)?;
    Ok((
        NurbsCurve::new(k, points, Some(weights))?,
        FormMap::Arcs(arcs),
    ))
}

/// The parabola over `[lo, hi]`: the quadratic Bezier through its ends whose middle point is
/// where the end tangents meet (the pin's `Parabola::make_nurb`), from the parameters
/// (`Parabola::corner`): intersecting the two tangents loses it as the arc gets straight.
fn parabola_form(p: &Parabola, lo: f64, hi: f64) -> crate::Result<NurbsCurve<3>> {
    let (mid, _) = p.corner(lo, hi);
    let k = KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi])?;
    Ok(NurbsCurve::new(
        k,
        vec![
            p.point(lo).to_array(),
            mid.to_array(),
            p.point(hi).to_array(),
        ],
        None,
    )?)
}

/// The hyperbola over `[lo, hi]`: the rational quadratic Bezier through its ends whose middle
/// point is where the end tangents meet, with middle weight `cosh h`, `h` half the extent (the
/// pin's `Hyperbola::make_nurb`), both from the parameters (`Hyperbola::corner`).
fn hyperbola_form(h: &Hyperbola, lo: f64, hi: f64) -> crate::Result<NurbsCurve<3>> {
    let (s, e) = (h.point(lo), h.point(hi));
    let (mid, w) = h.corner(lo, hi);
    if !(s.is_finite() && e.is_finite() && w.is_finite()) {
        return Err(CurveError::NotFinite(crate::error::Part::Origin));
    }
    let k = KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi])?;
    Ok(NurbsCurve::new(
        k,
        vec![s.to_array(), mid.to_array(), e.to_array()],
        Some(vec![1.0, w, 1.0]),
    )?)
}

impl Curve2 {
    /// The pcurve's NURBS form over `lo < hi`, on the curve's own extent `over`: a line (and an
    /// angle line with no rate, a line in the uv) as one degree-1 span; a circle
    /// or an ellipse as quarter arcs on the arcs parameter of its angle ([`Arcs::bezier`]); a
    /// parabola as the quadratic through its ends whose middle point is where the end tangents
    /// meet, a hyperbola the same with middle weight `cosh h`, `h` half the extent (the pin's
    /// `make_nurb` forms, as [`Curve::nurbs_form`] makes them in 3-D); a NURBS curve restricted
    /// to `over`. Its ends are the curve's points at `over`'s ends; inside, its parameter need
    /// not be the curve's. `None` for an angle wave, a boost line or a curve through a chart
    /// (no NURBS form), an angle line with a rate, a conic over more than one turn, or an extent
    /// of no length.
    #[must_use]
    pub fn nurbs_over(&self, over: Extent1d) -> Option<NurbsCurve<2>> {
        let (lo, hi) = (over.min(), over.max());
        if lo >= hi {
            return None;
        }
        let segment = |p: Point2, q: Point2| {
            let k = KnotVector::new(1, vec![lo, lo, hi, hi]).ok()?;
            NurbsCurve::new(k, vec![p.to_array(), q.to_array()], None).ok()
        };
        match self {
            Self::Line(l) => segment(l.point(lo), l.point(hi)),
            Self::AngleLine(l) if l.rate() == 0.0 && hi - lo <= TAU => segment(
                // each end on the arc inside the extent: a whole turn's end is the turn's
                l.jet::<0>(lo, Approach::Above).point,
                l.jet::<0>(hi, Approach::Below).point,
            ),
            Self::Circle(c) => {
                let r = c.radius().mm();
                conic2(c.frame(), [r, r * c.sense().sign()], lo, hi)
            }
            Self::Ellipse(e) => conic2(
                e.frame(),
                [e.semi_x().mm(), e.semi_y().mm() * e.sense().sign()],
                lo,
                hi,
            ),
            Self::Parabola(p) => {
                quadratic2([p.point(lo), p.corner(lo, hi).0, p.point(hi)], 1.0, over)
            }
            Self::Hyperbola(h) => {
                let (mid, w) = h.corner(lo, hi);
                quadratic2([h.point(lo), mid, h.point(hi)], w, over)
            }
            Self::Nurbs(_) => match self.restrict(over).ok()? {
                Self::Nurbs(n) => Some(Arc::unwrap_or_clone(n)),
                _ => None,
            },
            _ => None,
        }
    }
}

/// The conic `o + x rx cos t + y ry sin t` of `frame` over the angles `lo..hi` as quarter
/// arcs on the arcs parameter ([`conic_form`], in the plane); `None` past a turn.
fn conic2(frame: &Frame2, [rx, ry]: [f64; 2], lo: f64, hi: f64) -> Option<NurbsCurve<2>> {
    let arcs = Arcs::turn(TAU);
    let (a, b) = (arcs.parameter(lo), arcs.parameter(hi));
    if !arcs.fits(a, b) {
        return None;
    }
    let (knots, ctrl) = arcs.bezier(a, b);
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let points = ctrl
        .iter()
        .map(|&(cs, sn, _)| (o + x * (rx * cs) + y * (ry * sn)).to_array())
        .collect();
    let weights = ctrl.iter().map(|&(_, _, w)| w).collect();
    NurbsCurve::new(KnotVector::new(2, knots).ok()?, points, Some(weights)).ok()
}

/// The rational quadratic of the control points `points` over `over`, the middle one's weight
/// `w` ([`parabola_form`], [`hyperbola_form`] in the plane).
fn quadratic2(points: [Point2; 3], w: f64, over: Extent1d) -> Option<NurbsCurve<2>> {
    if !(points.iter().all(|p| p.is_finite()) && w.is_finite()) {
        return None;
    }
    let (lo, hi) = (over.min(), over.max());
    let k = KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).ok()?;
    let weights = (w != 1.0).then(|| vec![1.0, w, 1.0]);
    NurbsCurve::new(k, points.iter().map(|p| p.to_array()).collect(), weights).ok()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::Circle;
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    fn frame() -> Frame {
        Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.6, 0.8, 0.0),
        )
        .unwrap()
    }

    /// `nurbs_over` runs over the extent asked: its domain is `over`, its ends are the
    /// curve's points at `over`'s ends, and every point of it is a point of its curve (the
    /// form's, at the mapped parameter, checked against [`Curve::nurbs_form`]'s map).
    #[test]
    fn nurbs_over_runs_over_the_extent_on_the_curve() {
        let mm = Length::from_mm;
        let curves: Vec<(Curve, Extent1d)> = vec![
            (
                Circle::new(frame(), mm(2.5), Sense::Forward)
                    .unwrap()
                    .into(),
                Extent1d::new(-0.5, 2.9).unwrap(),
            ),
            (
                Circle::new(frame(), mm(2.5), Sense::Reversed)
                    .unwrap()
                    .into(),
                Extent1d::new(0.3, 1.0).unwrap(),
            ),
            (
                Ellipse::new(frame(), mm(3.0), mm(1.0), Sense::Forward)
                    .unwrap()
                    .into(),
                Extent1d::new(-1.0, 4.0).unwrap(),
            ),
            (
                Hyperbola::new(frame(), mm(1.5), mm(0.7), Sense::Forward)
                    .unwrap()
                    .into(),
                Extent1d::new(-1.2, 0.9).unwrap(),
            ),
            (
                Parabola::new(frame(), mm(0.4), Sense::Forward)
                    .unwrap()
                    .into(),
                Extent1d::new(-2.0, 1.0).unwrap(),
            ),
        ];
        for (c, over) in curves {
            let n = c.nurbs_over(over).unwrap();
            assert_eq!(n.domain(), over);
            let form = c.nurbs_form(over).unwrap();
            let (f, g) = (form.curve.domain(), over);
            let at = |n: &NurbsCurve<3>, u: f64| {
                let [x, y, z] = n.point(u, Approach::Above).unwrap();
                Point3::new(x, y, z)
            };
            for i in 0..=64 {
                let s = f64::from(i) / 64.0;
                let (u, v) = (
                    g.min() + s * (g.max() - g.min()),
                    f.min() + s * (f.max() - f.min()),
                );
                let d = (at(&n, u) - at(&form.curve, v)).length();
                assert!(d <= 1e-13, "{c:?} at {u}: {d}");
            }
            for t in [over.min(), over.max()] {
                let p = at(&n, t);
                assert!((p - c.point(t)).length() <= 1e-13, "{c:?} end {t}");
            }
        }
    }

    /// A pcurve's NURBS form in the plane (#32523, the pin's `trim_nurb` forms of its trims):
    /// a parabola's and a hyperbola's quadratic every point of it on the conic (truth: `x =
    /// y^2 / 4F` and `(x/a)^2 - (y/b)^2 = 1` in its frame), through the curve's own ends; a
    /// line's two ends; an extent of no length has none.
    #[test]
    fn a_pcurves_form_lies_on_it_and_runs_end_to_end() {
        use crate::{Hyperbola2, Line2, Parabola2};
        use scx_num::vector2d::Vec2;
        let frame = Frame2::new(Point2::new(1.0, -2.0), Vec2::new(0.6, 0.8)).unwrap();
        let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
        let local = |p: [f64; 2]| {
            let w = Point2::new(p[0], p[1]) - o;
            (w.dot(x), w.dot(y))
        };
        let (f, a, b) = (0.75, 2.0, 1.5);
        let parabola =
            Curve2::Parabola(Parabola2::new(frame, Length::from_mm(f), Sense::Forward).unwrap());
        let hyperbola = Curve2::Hyperbola(
            Hyperbola2::new(
                frame,
                Length::from_mm(a),
                Length::from_mm(b),
                Sense::Reversed,
            )
            .unwrap(),
        );
        let on_parabola = |(px, py): (f64, f64)| px - py * py / (4.0 * f);
        let on_hyperbola = |(px, py): (f64, f64)| (px / a) * (px / a) - (py / b) * (py / b) - 1.0;
        let over = Extent1d::new(-1.25, 0.8).unwrap();
        for (c, on) in [
            (&parabola, &on_parabola as &dyn Fn((f64, f64)) -> f64),
            (&hyperbola, &on_hyperbola),
        ] {
            let n = c.nurbs_over(over).unwrap();
            let d = n.domain();
            for i in 0..=64 {
                let t = d.min() + (d.max() - d.min()) * f64::from(i) / 64.0;
                let p = n.point(t, Approach::Above).unwrap();
                assert!(on(local(p)).abs() <= 1e-13, "{c:?} at {t}");
            }
            for (t, at) in [(d.min(), over.min()), (d.max(), over.max())] {
                let [px, py] = n.point(t, Approach::Above).unwrap();
                assert!(
                    (Point2::new(px, py) - c.point(at)).length() <= 1e-14,
                    "{c:?} end {at}"
                );
            }
        }
        let line = Curve2::Line(Line2::new(Point2::new(0.5, 0.25), Vec2::new(1.0, -2.0)).unwrap());
        let n = line.nurbs_over(over).unwrap();
        assert_eq!(n.degree(), 1);
        assert_eq!(
            n.points(),
            &[line.point(-1.25).to_array(), line.point(0.8).to_array()]
        );
        assert!(Extent1d::new(0.5, 0.5).is_none_or(|e| line.nurbs_over(e).is_none()));
    }
}
