// Written for solidcorex. Apache-2.0.
//! A size that varies along the spine (research 80 row BL17): a radius or a chord width as
//! a polynomial in Bernstein form of the spine parameter.
//!
//! The law's value at spine parameter `t` is `Σ b_i B_i^n(s)` with `s = (t - origin) scale`
//! (`n` from 1 to 3, the Bernstein basis on `[0, 1]`), so `s` runs from 0 at `origin` to 1
//! at `origin + 1 / scale` (a negative `scale` runs the law against the spine). The map is
//! the definition: `origin` and `scale` are the stored `f64`s, and an interval or series
//! evaluation of it encloses the exact law at every point.
//!
//! Every value `b_i` is finite and not below zero, and not all of them zero, so the law is
//! not below zero over `s ∈ [0, 1]` by the convex hull of the Bernstein basis, at most the
//! largest value there, and above zero strictly inside `(0, 1)`: it can be zero only at an
//! end (the pin's allowed zero end radius; a law all of whose values are zero pinches the
//! whole piece, [`LawError::Pinched`]). A net's section at a
//! zero end is one point, read by the supports' normals, so nothing divides by the law
//! there ([`Law::zero_at`], row `PF535`); a reader that needs it above zero over a run reads
//! [`Law::range`]. Past `[0, 1]`
//! the polynomial runs on (a trace reaches past an open end, WR-609); [`Law::range`] gives a
//! certified enclosure of the law over any run of `t`, which the trace reads to march past
//! an open end only as far as the law stays above zero.
//!
//! One polynomial piece, so the law is smooth everywhere and a span's series never crosses
//! a break. A law of several pieces (a B-spline with interior knots, `scx_blend::EdgeLaw`)
//! is one [`Law`] per piece: the blend cuts its edge at the breaks and gives each piece's
//! round its own (row `PT200`).
//!
//! A law names which round it asks for ([`LawRound`], research 80 "BL56 as built" and row
//! `BL56b`). Where the law's value varies they are different bodies with the same rails:
//! - [`LawRound::CrossSection`]: at each station the section lies in the plane of the
//!   ball's centre and its two feet, so a [`super::Section::Circle`] is the ball's great
//!   circle through the feet, of the law's radius. Between two planes its sections square
//!   to the edge are circles of radius `r`. Built.
//! - [`LawRound::RollingBall`]: the envelope of the balls, which touches each ball on its
//!   characteristic circle, centred at `c - (r r' / |c'|^2) c'` and off the feet's plane
//!   where `r' != 0`. A linear radius law between two planes along their line is a cone
//!   (row `BL56c`, [`super::Blend::exact`]); elsewhere a circle section is the net of the
//!   touch circles (row `PF1092`, [`super::Blend::section_circle`]), its balls proved not to
//!   fold first ([`super::Blend::balls_fold`]), and a chord the chord between the feet.
//!   [`super::Blend::new`] refuses a varying law of this round under another section
//!   ([`super::BlendError::RollingBallLaw`]). A law whose values are all equal is the same
//!   body either way and is built.

use core::fmt;
use std::sync::Arc;

use scx_num::error::ErrorKind;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::trig::Ranged;

use super::arc_length::ArcLengthMap;

/// The most values a law holds: a cubic.
pub const LAW_VALUES: usize = 4;

/// What a [`Law`] measures.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Measure {
    /// The ball's radius.
    Radius,
    /// The distance between the two feet; the radius follows from the angle between the
    /// supports' normals, as for [`super::Size::ChordWidth`].
    ChordWidth,
}

/// Which round a varying [`Law`] asks for (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum LawRound {
    /// Each station's section in the plane of the ball's centre and its feet: the round
    /// whose sections square to a straight edge between planes are circles of the law's
    /// radius.
    CrossSection,
    /// The envelope of the balls (built where the law varies only as the cone of a linear
    /// radius law between two planes).
    RollingBall,
}

/// A radius or chord width varying along the spine (module docs).
///
/// Its map from the spine parameter is `s = (u(t) - origin) scale`, `u` the identity or,
/// on an edge whose parameter does not run with its length, the edge's [`ArcLengthMap`]
/// (row `PF5833`, [`Law::along`]): shared behind an `Arc`, compared by content.
#[derive(Debug, Clone, PartialEq)]
pub struct Law {
    measure: Measure,
    round: LawRound,
    values: [f64; LAW_VALUES],
    count: usize,
    origin: f64,
    scale: f64,
    along: Option<Arc<ArcLengthMap>>,
}

/// How far off a piece's end `s = 0` or `s = 1` a parameter still reads as that end
/// ([`Law::zero_at`]): the rounding of a law placed on an edge's parameters.
const END_SLACK: f64 = 1e-9;

/// The pieces [`Law::range`] splits a run into: each piece is enclosed by the centred form,
/// whose excess falls with the square of the piece's width.
const RANGE_PIECES: usize = 32;

impl Law {
    /// The law of `measure` asking for `round`, with Bernstein values `values` (two to
    /// four, millimetres) over `s = (t - origin) scale` (module docs).
    ///
    /// # Errors
    ///
    /// [`LawError::Count`] for fewer than two or more than four values,
    /// [`LawError::Value`] for a value not finite or below zero, [`LawError::Pinched`] for
    /// values that are all zero (the law is zero inside the piece; a zero at an end is
    /// allowed), and
    /// [`LawError::Map`] for an `origin` not finite or a `scale` not finite and nonzero.
    pub fn new(
        measure: Measure,
        round: LawRound,
        values: &[f64],
        origin: f64,
        scale: f64,
    ) -> Result<Self, LawError> {
        let count = values.len();
        if !(2..=LAW_VALUES).contains(&count) {
            return Err(LawError::Count { count });
        }
        let mut v = [0.0; LAW_VALUES];
        for (slot, &x) in v.iter_mut().zip(values) {
            if !(x.is_finite() && x >= 0.0) {
                return Err(LawError::Value { value: x });
            }
            *slot = x;
        }
        if values.iter().all(|&x| x == 0.0) {
            return Err(LawError::Pinched);
        }
        if !(origin.is_finite() && scale.is_finite() && scale != 0.0) {
            return Err(LawError::Map { origin, scale });
        }
        Ok(Self {
            measure,
            round,
            values: v,
            count,
            origin,
            scale,
            along: None,
        })
    }

    /// The same law read along `map`'s arc length: at spine parameter `t` it is this law's
    /// value at `u(t)` (module docs of [`super::arc_length`]). The map is the sampled table,
    /// so a geometry read through it owes `Owed::LawArcLength`.
    #[must_use]
    pub fn along(mut self, map: Arc<ArcLengthMap>) -> Self {
        self.along = Some(map);
        self
    }

    /// The arc-length map the law reads its spine parameter through, if any.
    #[must_use]
    pub fn arc_length(&self) -> Option<&Arc<ArcLengthMap>> {
        self.along.as_ref()
    }

    /// The parameter the law's affine map reads at `t`: `u(t)` through the arc-length map,
    /// else `t`.
    fn u_at(&self, t: f64) -> f64 {
        self.along.as_ref().map_or(t, |m| m.map(t))
    }

    /// `u(t)` and `u'(t)` in `t`'s ring (`t` and one where no map).
    fn u_over<T: Ranged>(&self, t: T) -> [T; 2] {
        match &self.along {
            Some(m) => m.over(t),
            None => [t, T::lift(1.0)],
        }
    }

    /// What it measures.
    #[must_use]
    pub const fn measure(&self) -> Measure {
        self.measure
    }

    /// Which round it asks for.
    #[must_use]
    pub const fn round(&self) -> LawRound {
        self.round
    }

    /// The Bernstein values, millimetres.
    #[must_use]
    pub fn values(&self) -> &[f64] {
        self.values.get(..self.count).unwrap_or(&[])
    }

    /// Whether its values differ, so the law's value varies along the spine.
    #[must_use]
    pub fn varies(&self) -> bool {
        self.values()
            .iter()
            .any(|v| self.values().first() != Some(v))
    }

    /// The spine parameter where `s = 0`.
    #[must_use]
    pub const fn origin(&self) -> f64 {
        self.origin
    }

    /// `ds / dt`.
    #[must_use]
    pub const fn scale(&self) -> f64 {
        self.scale
    }

    /// The largest value: the law's bound over `s ∈ [0, 1]` (module docs).
    #[must_use]
    pub fn largest(&self) -> f64 {
        self.values().iter().copied().fold(0.0, f64::max)
    }

    /// Whether the law is zero at one of its ends: the first value or the last is zero. It
    /// is above zero strictly between them, as no value is below and not all are zero.
    #[must_use]
    pub fn zero_end(&self) -> bool {
        let v = self.values();
        v.first() == Some(&0.0) || v.last() == Some(&0.0)
    }

    /// Whether the law's zero end is at `t`, to a rounding of the piece's own ends.
    #[must_use]
    pub fn zero_at(&self, t: f64) -> bool {
        let s = (self.u_at(t) - self.origin) * self.scale;
        let v = self.values();
        (v.first() == Some(&0.0) && s.abs() <= END_SLACK)
            || (v.last() == Some(&0.0) && (s - 1.0).abs() <= END_SLACK)
    }

    /// The law at `t`, in any ring: a point (`f64`), an enclosure over an interval of `t`,
    /// or a series over a run of spine parameters. De Casteljau's steps, each a ring
    /// operation, so a ring of ranges encloses the exact value; through an arc-length map,
    /// the value at the map's `u(t)` ([`ArcLengthMap::over`], the sampled table's
    /// interpolant enclosed piece by piece).
    #[must_use]
    pub fn at<T: Ranged>(&self, t: T) -> T {
        let [u, _] = self.u_over(t);
        let s = (u - T::lift(self.origin)) * T::lift(self.scale);
        bernstein(self.values(), s)
    }

    /// The law's rate `d/dt` at `t`, in any ring: the derivative's Bernstein values
    /// `n (b_{i+1} - b_i)`, times `scale`, times `u'(t)` through an arc-length map.
    #[must_use]
    pub fn rate<T: Ranged>(&self, t: T) -> T {
        let [u, du] = self.u_over(t);
        self.rate_in_u(u) * du
    }

    /// The law's rate `d/du` at `u`, the parameter its affine map reads.
    fn rate_in_u<T: Ring>(&self, u: T) -> T {
        let v = self.values();
        let n = v.len().saturating_sub(1);
        let d: Vec<T> = v
            .windows(2)
            .map(|w| match w {
                [a, b] => (T::lift(*b) - T::lift(*a)) * T::lift(n as f64),
                _ => T::lift(0.0),
            })
            .collect();
        let s = (u - T::lift(self.origin)) * T::lift(self.scale);
        bernstein_in(&d, s) * T::lift(self.scale)
    }

    /// A certified enclosure of the law over every `t` between `a` and `b` (either order):
    /// the run split into [`RANGE_PIECES`] pieces, each enclosed by the tighter of the
    /// direct form and the centred form `L(m) + L'(I) (I - m)`, and the hull taken. `None`
    /// for an end that is not finite.
    #[must_use]
    pub fn range(&self, a: f64, b: f64) -> Option<Ivl> {
        if !(a.is_finite() && b.is_finite()) {
            return None;
        }
        let (lo, hi) = (a.min(b), a.max(b));
        let w = (hi - lo) / RANGE_PIECES as f64;
        let mut out: Option<Ivl> = None;
        for k in 0..RANGE_PIECES {
            let p_lo = lo + w * k as f64;
            let p_hi = if k + 1 == RANGE_PIECES {
                hi
            } else {
                lo + w * (k + 1) as f64
            };
            let i = Ivl::new(p_lo, p_hi);
            let m = i.mid();
            let direct = self.at(i);
            let centred = self.at(Ivl::from(m)) + self.rate(i) * (i - Ivl::from(m));
            let piece = Ivl::new(direct.lo.max(centred.lo), direct.hi.min(centred.hi));
            let piece = if piece.lo <= piece.hi { piece } else { direct };
            out = Some(out.map_or(piece, |o| o.hull(piece)));
        }
        out.filter(|x| x.lo.is_finite() && x.hi.is_finite())
    }
}

/// `Σ b_i B_i^n(s)` by de Casteljau's steps.
fn bernstein<T: Ring>(values: &[f64], s: T) -> T {
    let lifted: Vec<T> = values.iter().map(|&v| T::lift(v)).collect();
    bernstein_in(&lifted, s)
}

fn bernstein_in<T: Ring>(values: &[T], s: T) -> T {
    let mut b: Vec<T> = values.to_vec();
    let one_less = T::lift(1.0) - s;
    let n = b.len();
    for level in 1..n {
        for i in 0..n - level {
            if let (Some(&x), Some(&y)) = (b.get(i), b.get(i + 1))
                && let Some(slot) = b.get_mut(i)
            {
                *slot = x * one_less + y * s;
            }
        }
    }
    b.first().copied().unwrap_or_else(|| T::lift(0.0))
}

/// Why a [`Law`] cannot be made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LawError {
    /// Fewer than two or more than [`LAW_VALUES`] values.
    Count {
        /// The values given.
        count: usize,
    },
    /// A value is not finite, or is below zero.
    Value {
        /// The value.
        value: f64,
    },
    /// Every value is zero, so the law is zero inside the piece (a zero at an end alone is
    /// allowed).
    Pinched,
    /// The map from the spine parameter is not finite, or its scale is zero.
    Map {
        /// The origin given.
        origin: f64,
        /// The scale given.
        scale: f64,
    },
}

impl LawError {
    /// The cause's kind (research 62 §10): a refused request.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Count { .. } => "law_count",
            Self::Value { .. } => "law_value",
            Self::Pinched => "law_pinched",
            Self::Map { .. } => "law_map",
        }
    }
}

impl fmt::Display for LawError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Count { count } => {
                write!(f, "a law takes two to {LAW_VALUES} values, not {count}")
            }
            Self::Value { value } => {
                write!(f, "the law's value {value} is not finite and at least zero")
            }
            Self::Pinched => f.write_str("the law's values are all zero"),
            Self::Map { origin, scale } => write!(
                f,
                "the law's map (origin {origin}, scale {scale}) is not finite with a nonzero \
                 scale"
            ),
        }
    }
}

impl std::error::Error for LawError {}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn a_linear_law_runs_between_its_values() {
        let l = Law::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[1.0, 3.0],
            2.0,
            0.5,
        )
        .unwrap();
        assert!((l.at(2.0) - 1.0).abs() < 1e-15);
        assert!((l.at(4.0) - 3.0).abs() < 1e-15);
        assert!((l.at(3.0) - 2.0).abs() < 1e-15);
        assert!((l.rate(3.0) - 1.0).abs() < 1e-15);
    }

    #[test]
    fn the_range_holds_every_sampled_value_and_is_tight() {
        let l = Law::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[2.0, 0.5, 4.0, 1.0],
            0.0,
            1.0,
        )
        .unwrap();
        let r = l.range(-0.25, 1.25).unwrap();
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for k in 0..=1000 {
            let v = l.at(-0.25 + 1.5 * f64::from(k) / 1000.0);
            assert!(r.lo <= v && v <= r.hi);
            lo = lo.min(v);
            hi = hi.max(v);
        }
        assert!(lo - r.lo < 2e-2 && r.hi - hi < 2e-2, "{r:?} {lo} {hi}");
    }

    /// The pin's `law_pinches`: a zero end radius is a law (zero only at the end), a piece of
    /// all zeros is not; and a zero end is a zero lower bound, named by `zero_end`
    /// and found by `zero_at`.
    #[test]
    fn a_zero_end_is_a_law_and_a_zero_piece_is_not() {
        let l = Law::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[0.0, 2.0],
            0.0,
            1.0,
        )
        .unwrap();
        assert_eq!(l.at(0.0), 0.0);
        assert!(l.at(0.25) > 0.0);
        assert!(l.range(0.0, 1.0).unwrap().lo <= 0.0);
        assert!(l.range(0.25, 1.0).unwrap().lo > 0.0);
        assert!(l.zero_end() && l.zero_at(0.0));
        assert!(!l.zero_at(1.0) && !l.zero_at(1e-6));
        // the same law placed on an edge's parameters, run the other way: zero at 12
        let back = Law::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[0.0, 2.0],
            12.0,
            -0.1,
        )
        .unwrap();
        assert!(back.zero_at(12.0) && !back.zero_at(2.0));
        // zeros among the middle values alone are no zero of the law
        let mid = [1.0, 0.0, 0.0, 1.0];
        let mid = Law::new(Measure::Radius, LawRound::CrossSection, &mid, 0.0, 1.0).unwrap();
        assert!(!mid.zero_end() && !mid.zero_at(0.0) && !mid.zero_at(0.5));
        assert!(
            Law::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[1.0, 0.0, 0.0, 1.0],
                0.0,
                1.0
            )
            .is_ok()
        );
    }

    #[test]
    fn bad_laws_are_refused_by_name() {
        let name = |r: Result<Law, LawError>| r.unwrap_err().name();
        assert_eq!(
            name(Law::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[1.0],
                0.0,
                1.0
            )),
            "law_count"
        );
        assert_eq!(
            name(Law::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[0.0, 0.0],
                0.0,
                1.0
            )),
            "law_pinched"
        );
        assert_eq!(
            name(Law::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[1.0, -0.5],
                0.0,
                1.0
            )),
            "law_value"
        );
        assert_eq!(
            name(Law::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[1.0, 2.0],
                0.0,
                0.0
            )),
            "law_map"
        );
    }
}
