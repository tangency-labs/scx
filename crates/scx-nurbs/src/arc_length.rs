// Written for solidcorex. Apache-2.0.
//! The parameter a given arc length from a start, enclosed (research 88, area curve slice
//! 1, its brackets slice 3): the exact parameter lies between two parameters proved from the
//! length brackets of [`NurbsCurve::length_bracket`], and the curve between them is proved no longer
//! than the bound returned.
//!
//! Ported from the pin's `curve/arc_length_enclosure.rs` (`enclose_parameter_at_length`,
//! `point_rounding`) and `Curve::find_parameter_at_arc_length_within` (`curve/curve/p3.rs`),
//! which has no upstream.
//!
//! **Construction.** The length `L(t)` from the start to `t` increases with `t`, and
//! [`NurbsCurve::length_bracket`] gives a bracket `[l(t), u(t)]` of it, as narrow as the
//! coordinates' rounding lets it be, none refused for its width (the pin's `length_reached`).
//! For the length `s` asked:
//!
//! - `t_a`, the greatest `t` found with `u(t) <= s`, is at most the exact parameter `t*`:
//!   `L(t_a) <= u(t_a) <= s = L(t*)`, and `L` increases;
//! - `t_b`, the least `t` found with `l(t) >= s`, is at least `t*`.
//!
//! Each is found by bisecting the parameter until the brackets' values at the two ends of
//! the bisection differ by at most `eps`, the share [`SHARES`] of the accuracy asked. So
//! `t_b - t_a` spans at most `4 eps` of curve. The parameter returned is the middle of `t_a`
//! and `t_b`; its bound is the larger of the two halves' upper length brackets plus the
//! rounding of evaluating the curve there ([`point_rounding`]). When the bisection reaches
//! the parameter resolution before the gap closes the result is refused
//! ([`ArcLengthError::NotResolved`]), after the bound is judged: a bound past the accuracy
//! is [`ArcLengthError::BelowFloor`] first, as the pin's one caller judged its unconverged
//! result.
//!
//! A length provably past the curve's end (above the upper bracket of the whole span)
//! returns the end ([`AtLength::PastEnd`]) with the evaluation's rounding as its bound; the
//! caller adds the overshoot's bound.

use core::fmt;

use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;

use crate::NurbsCurve;
use crate::length::LengthError;

/// The share of the accuracy that one bracket's width, or one bisection's gap, may use: the
/// enclosure spans at most four of them, and its halves' brackets one more; an eighth leaves
/// a margin for the rounding of the evaluation (the pin's `SHARES`).
pub const SHARES: f64 = 8.0;

/// The parameter at an arc length ([`NurbsCurve::parameter_at_length`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AtLength {
    /// The parameter, and a bound on how far along the curve it may lie from the exact one.
    Reached {
        /// The parameter.
        param: f64,
        /// The bound, as length along the curve.
        bound: f64,
    },
    /// The length runs provably past the curve's end in the direction asked: the end, and
    /// the rounding of its evaluation.
    PastEnd {
        /// The end's parameter.
        param: f64,
        /// The rounding of the end's evaluation.
        bound: f64,
    },
}

/// Why no parameter at an arc length.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ArcLengthError {
    /// The accuracy is not a positive length.
    Accuracy {
        /// The accuracy asked.
        accuracy: f64,
    },
    /// The arc length is not finite.
    Length {
        /// The length asked.
        length: f64,
    },
    /// The start lies outside the curve's domain.
    StartOutside {
        /// The start.
        start: f64,
        /// The domain.
        domain: Extent1d,
    },
    /// A length enclosure could not be made as narrow as asked.
    NotEnclosed,
    /// The parameter resolution ran out before the enclosure closed.
    NotResolved,
    /// The bound reached is past the accuracy asked: the brackets' floor (their rounding)
    /// leaves it no narrower (the pin's `LengthBelowFloor`).
    BelowFloor {
        /// The accuracy asked.
        accuracy: f64,
        /// The bound reached.
        floor: f64,
    },
    /// A cause from the length bracket.
    Bracket(LengthError),
}

impl ArcLengthError {
    /// The error's kind: [`ErrorKind::Refused`], or the enclosure cause's own.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Bracket(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Accuracy { .. } => "arc_length_accuracy",
            Self::Length { .. } => "arc_length_length",
            Self::StartOutside { .. } => "arc_length_start_outside",
            Self::NotEnclosed => "arc_length_not_enclosed",
            Self::NotResolved => "arc_length_not_resolved",
            Self::BelowFloor { .. } => "arc_length_below_floor",
            Self::Bracket(e) => e.name(),
        }
    }
}

impl fmt::Display for ArcLengthError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Accuracy { accuracy } => {
                write!(f, "an accuracy of {accuracy} is not a positive length")
            }
            Self::Length { length } => write!(f, "an arc length of {length} is not finite"),
            Self::StartOutside { start, domain } => write!(
                f,
                "the start {start} is outside the domain [{}, {}]",
                domain.min(),
                domain.max()
            ),
            Self::NotEnclosed => f.write_str("the length is not enclosed as narrowly as asked"),
            Self::NotResolved => {
                f.write_str("the parameter resolution ran out before the enclosure closed")
            }
            Self::BelowFloor { accuracy, floor } => write!(
                f,
                "an accuracy of {accuracy} is below the floor {floor} the brackets reach"
            ),
            Self::Bracket(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for ArcLengthError {}

impl From<LengthError> for ArcLengthError {
    fn from(e: LengthError) -> Self {
        Self::Bracket(e)
    }
}

/// How far an evaluated point of a curve of degree `p` and size `size` can be from the exact
/// one: the pin's `evaluation_rounding` (`curve/length_bound.rs`), `gamma(16 (p + 2)) (1 +
/// size)`.
#[must_use]
pub fn point_rounding(p: usize, size: f64) -> f64 {
    gamma(16 * (p + 2)) * (1.0 + size)
}

impl NurbsCurve<3> {
    /// The rounding of the evaluated point at `t` ([`point_rounding`] of its largest
    /// coordinate), `None` where the evaluation fails or is not finite.
    fn rounding_at(&self, t: f64) -> Option<f64> {
        let p = self.point(t, crate::Approach::Above).ok()?;
        let size = p.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let e = point_rounding(self.degree(), size);
        e.is_finite().then_some(e)
    }

    /// The parameter `length` (negative: backwards) along the curve from `start`, enclosed to
    /// `accuracy` (module docs): [`AtLength::Reached`] with a bound at most `accuracy` on how
    /// far along the curve it may lie from the exact one, or [`AtLength::PastEnd`]. The
    /// curve's own length brackets ([`NurbsCurve::length_bracket`]) over its domain, through
    /// [`parameter_by_brackets`].
    ///
    /// # Errors
    ///
    /// As [`parameter_by_brackets`].
    pub fn parameter_at_length(
        &self,
        start: f64,
        length: f64,
        accuracy: f64,
    ) -> Result<AtLength, ArcLengthError> {
        parameter_by_brackets(
            self.domain(),
            start,
            length,
            accuracy,
            |range, width| {
                let b = self.length_bracket(range, width)?;
                Ok((b.lower, b.upper))
            },
            |t| self.rounding_at(t),
        )
    }
}

/// The parameter `length` (negative: backwards) along a curve from `start`, within `range`,
/// enclosed to `accuracy` (module docs), from the curve's own length brackets: `bracket`
/// gives a certified bracket `(lower, upper)` of the length over a range, no wider than the
/// width asked where its rounding lets it be (none refused for its width), and `rounding_at`
/// the rounding of the curve's evaluated point at a parameter (`None` where not finite).
/// [`AtLength::Reached`] with a bound at most `accuracy` on how far along the curve it may
/// lie from the exact one, or [`AtLength::PastEnd`] at `range`'s end. A NURBS curve's
/// ([`NurbsCurve::parameter_at_length`]) and every curve kind's in `scx-curve` (PF2985), so
/// the parameter is the curve's own, not a form's.
///
/// # Errors
///
/// [`ArcLengthError::Accuracy`], [`ArcLengthError::Length`] and
/// [`ArcLengthError::StartOutside`] for the inputs; [`ArcLengthError::BelowFloor`] where
/// the brackets' rounding leaves the bound past the accuracy;
/// [`ArcLengthError::NotEnclosed`] where an end's rounding is not finite;
/// [`ArcLengthError::NotResolved`] where the parameter's resolution runs out first; the
/// brackets' own causes.
pub fn parameter_by_brackets<E: From<ArcLengthError>>(
    range: Extent1d,
    start: f64,
    length: f64,
    accuracy: f64,
    bracket: impl Fn(Extent1d, f64) -> Result<(f64, f64), E>,
    rounding_at: impl Fn(f64) -> Option<f64>,
) -> Result<AtLength, E> {
    if !(accuracy.is_finite() && accuracy > 0.0) {
        return Err(ArcLengthError::Accuracy { accuracy }.into());
    }
    if !length.is_finite() {
        return Err(ArcLengthError::Length { length }.into());
    }
    if !(range.min() <= start && start <= range.max()) {
        return Err(ArcLengthError::StartOutside {
            start,
            domain: range,
        }
        .into());
    }
    // the bracket of the length between `a` and `b`, in either order, no wider than `width`,
    // taken as it stands, none refused for its width (module docs)
    let bracket = |a: f64, b: f64, width: f64| -> Result<(f64, f64), E> {
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        if lo == hi {
            return Ok((0.0, 0.0));
        }
        let over = Extent1d::new(lo, hi).ok_or(ArcLengthError::NotEnclosed)?;
        bracket(over, width)
    };
    let eps = accuracy / SHARES;
    let forward = length >= 0.0;
    let s = length.abs();
    let end = if forward { range.max() } else { range.min() };
    let between = |t: f64| bracket(start, t, eps);
    let whole = between(end)?;
    if s > whole.1 {
        let bound = rounding_at(end).ok_or(ArcLengthError::NotEnclosed)?;
        return Ok(AtLength::PastEnd { param: end, bound });
    }

    // `t_a`: the greatest parameter found whose length's upper bracket is at most `s`.
    let (mut a, mut upper_a) = (start, 0.0);
    let (mut b, mut upper_b) = (end, whole.1);
    if upper_b <= s {
        (a, upper_a) = (b, upper_b);
    }
    // a bisection that reaches the parameter resolution first is unresolved: judged after
    // the bound, so a floor past the accuracy is reported as that (the pin's order)
    let mut resolved = true;
    while upper_b - upper_a > eps {
        let m = 0.5 * (a + b);
        if m == a || m == b {
            resolved = false;
            break;
        }
        let upper = between(m)?.1;
        if upper <= s {
            (a, upper_a) = (m, upper);
        } else {
            (b, upper_b) = (m, upper);
        }
    }

    // `t_b`: the least parameter found whose length's lower bracket is at least `s`; the
    // end is taken to be one (the exact parameter is on the curve).
    let (mut c, mut lower_c) = (start, 0.0);
    let (mut d, mut lower_d) = (end, whole.0);
    if s <= 0.0 {
        (d, lower_d) = (c, lower_c);
    }
    while lower_d - lower_c > eps {
        let m = 0.5 * (c + d);
        if m == c || m == d {
            resolved = false;
            break;
        }
        let lower = between(m)?.0;
        if lower >= s {
            (d, lower_d) = (m, lower);
        } else {
            (c, lower_c) = (m, lower);
        }
    }

    // `t_a <= t* <= t_b` in the direction of travel; a pair out of order is rounding of
    // equal parameters.
    let (near, far) = if forward == (a <= d) { (a, d) } else { (d, a) };
    let middle = 0.5 * (near + far);
    let rounding = rounding_at(middle).ok_or(ArcLengthError::NotEnclosed)?;
    let bound = bracket(near, middle, eps)?
        .1
        .max(bracket(middle, far, eps)?.1)
        + rounding;
    // a bracket wider than asked leaves a bound past the accuracy: refused, never answered
    // loosely
    if bound > accuracy {
        return Err(ArcLengthError::BelowFloor {
            accuracy,
            floor: bound,
        }
        .into());
    }
    if !resolved {
        return Err(ArcLengthError::NotResolved.into());
    }
    Ok(AtLength::Reached {
        param: middle,
        bound,
    })
}
