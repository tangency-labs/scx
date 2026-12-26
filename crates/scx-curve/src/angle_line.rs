// Written for solidcorex. Apache-2.0.
//! [`AngleLine2`]: a straight line in angle and height, drawn in the NURBS-compatible uv
//! (research 63 D13, §4.11).
//!
//! In that uv an angle direction is the parameter of quarter arcs ([`Arcs`]), not the
//! angle, so a circle about a surface's axis (or a sphere's meridian, a torus's tube circle)
//! is not a straight line in uv. This kind is that curve, exactly: one coordinate is
//! `arcs.parameter(start + s t)` (`s = ±1`), the other `other + rate t`. The parameter `t`
//! is the 3-D circle's own angle (63 X11), so the pcurve and the edge share a parameter, as
//! STEP and OCCT expect of a pcurve.
//!
//! The pin has no such kind: its surfaces' pcurves are in a radians uv, where these are
//! degree-1 splines affine in the circle's angle (63 §4.11). OCCT's surfaces are also
//! parametrised in radians, so there a pcurve of this shape is a `Geom2d_Line`; this kind
//! is that line seen through the arc parameter map of the NURBS uv (63 D13).
//!
//! The map is `C^1` at an arc break and its second derivative jumps there, so a jet takes
//! the side the caller asks for, as a NURBS curve's does.
//!
//! [`AngleWave2`] is the same angle coordinate with a sinusoid in the other: `u` the arc
//! parameter of `start + s t`, `v = mean + c cos t + d sin t`. It is a plane's oblique
//! section of a cylinder (an ellipse) in the cylinder's uv, `t` the ellipse's own angle:
//! the ellipse projects along the axis onto the cylinder's circle with conjugate, hence
//! perpendicular, semi-diameters of length `r`, so its azimuth is `start + s t` exactly,
//! and its height is affine in `cos t` and `sin t` (63 §4.14). The pin's pcurve of the same
//! section (WR-680) is a rational curve in the azimuth, not in the edge's parameter.

use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet2;
use scx_num::trig::Trig;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::Approach;

use crate::arcs::Arcs;
use crate::error::{CurveError, Part};

/// Which uv coordinate is the angle's arc parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AngleAxis {
    /// `u` is the angle's parameter, `v` affine in `t`.
    U,
    /// `v` is the angle's parameter, `u` affine in `t`.
    V,
}

/// A line in angle and height: one coordinate the [`Arcs`] parameter of the angle
/// `start + s t`, the other `other + rate t`; see the [module](self) docs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AngleLine2 {
    arcs: Arcs,
    axis: AngleAxis,
    start: f64,
    sense: Sense,
    other: f64,
    rate: f64,
    /// The parameter of a single arc's middle ([`Arcs::mobius`]), added to the arc map;
    /// zero on the quarter arcs (their map is absolute).
    offset: f64,
}

impl AngleLine2 {
    /// The line whose `axis` coordinate is `arcs.parameter(start + s t)`, `s` `+1` for
    /// [`Sense::Forward`] and `-1` reversed, and whose other coordinate is `other + rate t`.
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] when `start` or `other` ([`Part::Origin`]) or `rate`
    /// ([`Part::Direction`]) is not finite, or ([`Part::Period`]) for the arcs of a single
    /// arc, whose middle's parameter only [`AngleLine2::on_arc`] takes (so an edit that
    /// rebuilds a line through `new` fails on one rather than dropping the middle).
    pub fn new(
        arcs: Arcs,
        axis: AngleAxis,
        start: f64,
        sense: Sense,
        other: f64,
        rate: f64,
    ) -> crate::Result<Self> {
        if arcs.is_mobius() {
            return Err(CurveError::NotFinite(Part::Period));
        }
        Self::build(arcs, axis, start, sense, other, rate, 0.0)
    }

    /// The line whose `axis` coordinate is `offset` plus the parameter of the angle
    /// `start + s t` on the single arc `arcs` ([`Arcs::mobius`]), `offset` the parameter of
    /// the arc's middle, and whose other coordinate is `other`: a conic arc of any extent
    /// in its own parameter, `t` the circle's angle.
    ///
    /// # Errors
    ///
    /// As [`AngleLine2::new`], with `offset` ([`Part::Origin`]) too, and
    /// [`CurveError::NotFinite`] ([`Part::Period`]) for arcs that are not a single arc.
    pub fn on_arc(
        arcs: Arcs,
        offset: f64,
        axis: AngleAxis,
        start: f64,
        sense: Sense,
        other: f64,
    ) -> crate::Result<Self> {
        if !arcs.is_mobius() {
            return Err(CurveError::NotFinite(Part::Period));
        }
        if !offset.is_finite() {
            return Err(CurveError::NotFinite(Part::Origin));
        }
        Self::build(arcs, axis, start, sense, other, 0.0, offset)
    }

    fn build(
        arcs: Arcs,
        axis: AngleAxis,
        start: f64,
        sense: Sense,
        other: f64,
        rate: f64,
        offset: f64,
    ) -> crate::Result<Self> {
        if !start.is_finite() || !other.is_finite() {
            return Err(CurveError::NotFinite(Part::Origin));
        }
        if !rate.is_finite() {
            return Err(CurveError::NotFinite(Part::Direction));
        }
        Ok(Self {
            arcs,
            axis,
            start,
            sense,
            other,
            rate,
            offset,
        })
    }

    /// The parameter of a single arc's middle added to the arc map ([`AngleLine2::on_arc`]),
    /// zero for the quarter arcs.
    #[must_use]
    pub const fn offset(&self) -> f64 {
        self.offset
    }

    /// The angle direction.
    #[must_use]
    pub const fn arcs(&self) -> Arcs {
        self.arcs
    }

    /// Which coordinate is the angle's parameter.
    #[must_use]
    pub const fn axis(&self) -> AngleAxis {
        self.axis
    }

    /// The angle at `t = 0`.
    #[must_use]
    pub const fn start(&self) -> f64 {
        self.start
    }

    /// Whether the angle grows with `t` ([`Sense::Forward`]) or falls.
    #[must_use]
    pub const fn sense(&self) -> Sense {
        self.sense
    }

    /// The other coordinate at `t = 0`.
    #[must_use]
    pub const fn other(&self) -> f64 {
        self.other
    }

    /// The other coordinate's rate in `t`.
    #[must_use]
    pub const fn rate(&self) -> f64 {
        self.rate
    }

    /// The angle at `t`.
    #[must_use]
    pub fn angle(&self, t: f64) -> f64 {
        self.start + self.sense.sign() * t
    }

    /// The `t` whose point has `p`'s coordinate along [`Self::axis`], in closed form: the
    /// inverse of [`Self::point`], up to rounding, for a `p` on the line. The other coordinate
    /// is not read.
    #[must_use]
    pub fn parameter(&self, p: Point2) -> f64 {
        let along = match self.axis {
            AngleAxis::U => p.x,
            AngleAxis::V => p.y,
        };
        (self.arcs.angle(along - self.offset) - self.start) * self.sense.sign()
    }

    /// Every `t` on a turn; on the half turn the `t` whose angle is in `[-pi/2, pi/2]`.
    #[must_use]
    pub fn domain(&self) -> ParamDomain {
        angle_domain(self.arcs, self.start, self.sense)
    }

    /// The point at `t`, on the arc above the angle at a break.
    #[must_use]
    pub fn point(&self, t: f64) -> Point2 {
        self.jet_over::<f64, 0>(t, Approach::Above).point
    }

    /// The point and the first `D` derivatives at `t`, from `side` at an arc break.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet2<D> {
        self.jet_over(t, side)
    }

    /// The point at `t` in the scalar `T`.
    #[must_use]
    pub fn point_over<T: Trig>(&self, t: T) -> Point2<T> {
        self.jet_over::<T, 0>(t, Approach::Above).point
    }

    /// [`Self::point`] at each of `ts`, into `out`, zipped.
    pub(crate) fn fill(&self, ts: &[f64], out: &mut [Point2]) {
        for (p, &t) in out.iter_mut().zip(ts) {
            *p = self.point(t);
        }
    }

    /// The point and the first `D` derivatives at `t` in the scalar `T`, from `side` at an
    /// arc break: the angle's derivatives are `s^n` times the arc map's (the chain rule
    /// through `start + s t`), the other coordinate's `rate` and then zero.
    #[must_use]
    pub fn jet_over<T: Trig, const D: usize>(&self, t: T, side: Approach) -> CurveJet2<D, T> {
        let l = T::lift;
        let (a, da) = angle_jet::<T, D>(self.arcs, self.start, self.sense, t, side);
        // Only a single arc's map is relative to its middle; the quarter arcs' value is
        // left as the map gives it (an added zero is not free in every ring).
        let a = if self.arcs.is_mobius() {
            a + l(self.offset)
        } else {
            a
        };
        let b = l(self.other) + l(self.rate) * t;
        let mut d = [Vec2::new(l(0.0), l(0.0)); D];
        for (n, (out, &da)) in d.iter_mut().zip(da.iter()).enumerate() {
            let db = l(if n == 0 { self.rate } else { 0.0 });
            *out = match self.axis {
                AngleAxis::U => Vec2::new(da, db),
                AngleAxis::V => Vec2::new(db, da),
            };
        }
        let point = match self.axis {
            AngleAxis::U => Point2::new(a, b),
            AngleAxis::V => Point2::new(b, a),
        };
        CurveJet2 { point, d }
    }

    /// Whether the line over `over` is proved at `at` or on one side of it in the coordinate `axis`:
    /// `above` it or below. Both coordinates are monotone in `t`, so the two ends tell.
    ///
    /// The affine coordinate is compared on the stored numbers with no rounding. So is the angle's
    /// where `at` is a break of the arcs: the parameter is past the break exactly where the angle
    /// `start + s t` is past that multiple of `pi / 2` (the real one, between two neighbouring
    /// numbers), whatever a rounded evaluation of it says. At any other `at` the two ends'
    /// enclosures are read. If one straddles `at` on a single arc, an exact comparison with
    /// a bound on the tangent can still prove the side. This extra proof requires the whole
    /// interval to lie within one radian either way of the arc's middle.
    #[must_use]
    pub fn stays(&self, axis: AngleAxis, over: Extent1d, at: f64, above: bool) -> bool {
        /// The angles, either way, up to which a half turn's end arcs and a single arc rise.
        const RISES: f64 = 3.0;
        let side = |s: i32| if above { s >= 0 } else { s <= 0 };
        let ends = [over.min(), over.max()];
        if axis != self.axis {
            let (o, r) = (Expansion::of(self.other), Expansion::of(self.rate));
            return ends.iter().all(|t| {
                side(
                    o.add(&r.mul(&Expansion::of(*t)))
                        .sub(&Expansion::of(at))
                        .sign(),
                )
            });
        }
        if !self.arcs.is_turn() && !ends.iter().all(|&t| self.angle(t).abs() <= RISES) {
            return false;
        }
        if let Some(quarters) = self.arcs.break_quarters(at) {
            // the multiple of `pi / 2` hardest to be on the asked side of
            let up = core::f64::consts::FRAC_PI_2.next_up();
            let quarter = if (quarters > 0.0) == above {
                up
            } else {
                core::f64::consts::FRAC_PI_2
            };
            let to = Expansion::of(quarters).mul(&Expansion::of(quarter));
            let (start, s) = (Expansion::of(self.start), self.sense.sign());
            return ends
                .iter()
                .all(|t| side(start.add(&Expansion::of(s * t)).sub(&to).sign()));
        }
        let mut straddles = false;
        for t in ends {
            let p = self.point_over(Ivl::new(t, t));
            let x = match axis {
                AngleAxis::U => p.x,
                AngleAxis::V => p.y,
            };
            if (above && x.lo >= at) || (!above && x.hi <= at) {
                continue;
            }
            if !self.arcs.is_mobius() || !at.is_finite() || !(x.lo..=x.hi).contains(&at) {
                return false;
            }
            straddles = true;
        }
        if !straddles {
            return true;
        }
        // Only a single arc, with neither end proved past the cut. Compare
        // the limiting end using the odd, increasing tangent of the half angle.
        let (lo, hi) = match self.sense {
            Sense::Forward => (over.min(), over.max()),
            Sense::Reversed => (-over.max(), -over.min()),
        };
        let start = Expansion::of(self.start);
        let (lo, hi) = (start.add(&Expansion::of(lo)), start.add(&Expansion::of(hi)));
        if lo.add(&Expansion::of(1.0)).sign() < 0 || hi.sub(&Expansion::of(1.0)).sign() > 0 {
            return false;
        }
        if above {
            self.arcs
                .mobius_within(&lo.neg(), &Expansion::difference(self.offset, at))
        } else {
            self.arcs
                .mobius_within(&hi, &Expansion::difference(at, self.offset))
        }
    }

    /// The same line run the other way, `C'(t) = C(-t)`: the sense and the rate reversed.
    /// Exact: `start + (-s)(t)` is `start + s(-t)` to the bit.
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            sense: self.sense.reversed(),
            rate: -self.rate,
            ..*self
        }
    }
}

/// The domain of an angle coordinate `start + s t` on `arcs`: every `t` on a turn; on the
/// half turn the `t` whose angle is in `[-pi/2, pi/2]`.
fn angle_domain(arcs: Arcs, start: f64, sense: Sense) -> ParamDomain {
    if arcs.is_turn() {
        return ParamDomain::Unbounded;
    }
    let s = sense.sign();
    // The half turn's angles run to `pi/2`; the single arc's map is finite short of `pi`.
    let reach = if arcs.is_mobius() {
        core::f64::consts::PI
    } else {
        core::f64::consts::FRAC_PI_2
    };
    let ends = [(-reach - start) * s, (reach - start) * s];
    Extent1d::spanning(ends[0], ends[1]).map_or(ParamDomain::Unbounded, ParamDomain::Bounded)
}

/// The angle coordinate `arcs.parameter(start + s t)` and its first `D` derivatives in `t`,
/// from `side` at an arc break: the arc map's derivatives in the angle times `s^n` (the
/// chain rule through `start + s t`).
fn angle_jet<T: Trig, const D: usize>(
    arcs: Arcs,
    start: f64,
    sense: Sense,
    t: T,
    side: Approach,
) -> (T, [T; D]) {
    let l = T::lift;
    let s = sense.sign();
    let phi = l(start) + l(s) * t;
    // The angle falls as `t` grows when reversed, so `t`'s side is the angle's other one.
    let angle_side = match (sense, side) {
        (Sense::Forward, side) => side,
        (_, Approach::Above) => Approach::Below,
        (_, Approach::Below) => Approach::Above,
    };
    let (a, mut da) = arcs.parameter_jet::<T, D>(phi, angle_side);
    let mut sign = 1.0;
    for x in &mut da {
        sign *= s;
        *x = *x * l(sign);
    }
    (a, da)
}

/// The most weight [`AngleWave2::rational_spans`]' bound takes: an arc's `1 + tan^2(pi / 8)`,
/// `1.1716`, rounded up.
const W_MOST: f64 = 1.18;

/// One span of [`AngleWave2::rational_spans`]: per control point `([u w, v w], w)`.
pub type RationalSpan = Vec<([f64; 2], f64)>;

/// A plane's section of a cylinder in its uv: `u` the [`Arcs`] parameter of the angle
/// `start + s t`, `v = mean + c cos t + d sin t`; see the [module](self) docs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AngleWave2 {
    arcs: Arcs,
    start: f64,
    sense: Sense,
    mean: f64,
    amp_cos: f64,
    amp_sin: f64,
}

impl AngleWave2 {
    /// The curve whose `u` is `arcs.parameter(start + s t)` (`s` `+1` for
    /// [`Sense::Forward`], `-1` reversed) and whose `v` is
    /// `mean + amp_cos cos t + amp_sin sin t`.
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] when `start` or `mean` ([`Part::Origin`]) or an amplitude
    /// ([`Part::Direction`]) is not finite.
    pub fn new(
        arcs: Arcs,
        start: f64,
        sense: Sense,
        mean: f64,
        amp_cos: f64,
        amp_sin: f64,
    ) -> crate::Result<Self> {
        // A single arc's map needs its middle's parameter, which only a line holds.
        if arcs.is_mobius() {
            return Err(CurveError::NotFinite(Part::Period));
        }
        if !start.is_finite() || !mean.is_finite() {
            return Err(CurveError::NotFinite(Part::Origin));
        }
        if !amp_cos.is_finite() || !amp_sin.is_finite() {
            return Err(CurveError::NotFinite(Part::Direction));
        }
        Ok(Self {
            arcs,
            start,
            sense,
            mean,
            amp_cos,
            amp_sin,
        })
    }

    /// The angle direction.
    #[must_use]
    pub const fn arcs(&self) -> Arcs {
        self.arcs
    }

    /// The angle at `t = 0`.
    #[must_use]
    pub const fn start(&self) -> f64 {
        self.start
    }

    /// Whether the angle grows with `t` ([`Sense::Forward`]) or falls.
    #[must_use]
    pub const fn sense(&self) -> Sense {
        self.sense
    }

    /// `v`'s mean, the height where the plane meets the axis.
    #[must_use]
    pub const fn mean(&self) -> f64 {
        self.mean
    }

    /// `v`'s coefficients of `cos t` and `sin t`.
    #[must_use]
    pub const fn amplitudes(&self) -> (f64, f64) {
        (self.amp_cos, self.amp_sin)
    }

    /// The angle at `t`.
    #[must_use]
    pub fn angle(&self, t: f64) -> f64 {
        self.start + self.sense.sign() * t
    }

    /// As [`AngleLine2::domain`]: every `t` on a turn.
    #[must_use]
    pub fn domain(&self) -> ParamDomain {
        angle_domain(self.arcs, self.start, self.sense)
    }

    /// The point at `t`, on the arc above the angle at a break.
    #[must_use]
    pub fn point(&self, t: f64) -> Point2 {
        self.jet_over::<f64, 0>(t, Approach::Above).point
    }

    /// The point and the first `D` derivatives at `t`, from `side` at an arc break.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet2<D> {
        self.jet_over(t, side)
    }

    /// The point at `t` in the scalar `T`.
    #[must_use]
    pub fn point_over<T: Trig>(&self, t: T) -> Point2<T> {
        self.jet_over::<T, 0>(t, Approach::Above).point
    }

    /// [`Self::point`] at each of `ts`, into `out`, zipped.
    pub(crate) fn fill(&self, ts: &[f64], out: &mut [Point2]) {
        for (p, &t) in out.iter_mut().zip(ts) {
            *p = self.point(t);
        }
    }

    /// The point and the first `D` derivatives at `t` in the scalar `T`, from `side` at an
    /// arc break (`v` is smooth): `u` as [`AngleLine2`]'s angle coordinate, `v`'s `n`-th
    /// derivative `c cos(t + n pi/2) + d sin(t + n pi/2)`.
    #[must_use]
    pub fn jet_over<T: Trig, const D: usize>(&self, t: T, side: Approach) -> CurveJet2<D, T> {
        let l = T::lift;
        let (u, du) = angle_jet::<T, D>(self.arcs, self.start, self.sense, t, side);
        let (sin, cos) = t.sin_cos();
        let (c, d) = (l(self.amp_cos), l(self.amp_sin));
        let v = l(self.mean) + c * cos + d * sin;
        let mut out = [Vec2::new(l(0.0), l(0.0)); D];
        // (cos, sin) of t + n pi/2: each derivative turns the pair a quarter forward.
        let (mut cn, mut sn) = (cos, sin);
        for (o, &du) in out.iter_mut().zip(du.iter()) {
            (cn, sn) = (l(0.0) - sn, cn);
            *o = Vec2::new(du, c * cn + d * sn);
        }
        CurveJet2 {
            point: Point2::new(u, v),
            d: out,
        }
    }

    /// Its exact rational form over `lo < hi`, as homogeneous Bézier spans along `t`, each
    /// `([u w, v w], w)` per control point, and one bound of every coordinate's error: per arc
    /// of the angle, a rational cubic in the arc parameter (the pin's pcurve of the same
    /// section, WR-680, is a rational curve in the azimuth: its trims are its NURBS form's
    /// Bézier segments, `contact::trim_segments`).
    ///
    /// On an arc, `(cos theta, sin theta)` is the rational quadratic `(X, Y) / W` of
    /// [`Arcs::bezier`] in `tau`, the arc parameter, with `t = s (theta - start)`. So
    /// `v = mean + P cos theta + Q sin theta`, `P = c cos start - s d sin start`,
    /// `Q = c sin start + s d cos start`, is `(mean W + P X + Q Y) / W`, and `u = tau` is
    /// `tau W / W`, `tau` affine over the span: degree 3, the others raised to it.
    ///
    /// **Error.** The arc data `(c, s, w)` are within a few ulps of the unit circle's blossom,
    /// `w <= 1.18` (`1 + tan^2(pi / 8)`); `P`, `Q` and each control are sums of a few products
    /// of numbers at most `|mean| + |c| + |d|` and `max |tau|` times 1.18, so rounded by
    /// `gamma_64` of `4 (largest + |mean| + |c| + |d| + max |tau|)`. The arcs' break and
    /// middle parameters are rounded too: a point's `tau` is off its angle's by at most
    /// `4 eps (max |tau| + 3.3 L)` along `u` (`L` an arc's length; as scx-surface's pieces
    /// bound it, `Along::tau_shift`), and the angle moves `v` by at most
    /// `|dv / du| <= 1.66 (|c| + |d|) / L` times that. Twice both is carried, as the bound of
    /// every homogeneous coordinate and of the point's. `None` for an extent of no length or
    /// more than a turn (`hi - lo` past `2 pi` by more than 8 ulps of it), a weight past 1.18
    /// (a far range's rounding), or values not finite.
    /// The spans are cut at every break of the arcs strictly inside.
    #[must_use]
    pub fn rational_spans(&self, lo: f64, hi: f64) -> Option<(Vec<RationalSpan>, f64)> {
        if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
            return None;
        }
        // At most a turn of the angle (`t` is the angle's own measure), by `hi - lo` against
        // the turn with a few ulps of the turn for its rounding: not by `Arcs::fits` alone,
        // whose slack grows with the size of the arc parameter, so far out it admits more
        // than a turn (zzGQ: 7 at a start of 1e14). A far range whose own rounding puts its
        // width past that is declined too (the face stays untrimmed).
        if hi - lo > 2.0 * core::f64::consts::PI * (1.0 + 8.0 * f64::EPSILON) {
            return None;
        }
        let s = self.sense.sign();
        let (pa, pb) = (self.angle(lo), self.angle(hi));
        let (a, b) = (self.arcs.parameter(pa), self.arcs.parameter(pb));
        let (a, b) = (a.min(b), a.max(b));
        if !(a < b && self.arcs.fits(a, b)) {
            return None;
        }
        // Cut at every break strictly inside, each piece on one arc by that arc's formula
        // (`Arcs::bezier` on a range no break is strictly inside is one span, from the side
        // inside it at either end). Not `bezier(a, b)` itself: it lets an arc run on past a
        // break within its slack, which grows with the parameter's size, so far out it can
        // carry an arc a good part of a quarter past its end, with weights past 1.18 (zzGC).
        let mut ends = vec![a];
        ends.extend(self.arcs.breaks(a, b)?);
        ends.push(b);
        let mut ctrl = Vec::with_capacity(2 * ends.len());
        for w2 in ends.windows(2) {
            let &[t0, t1] = w2 else {
                return None;
            };
            let (_, three) = self.arcs.bezier(t0, t1);
            if three.len() != 3 || ctrl.last().is_some_and(|l| three.first() != Some(l)) {
                return None;
            }
            // (each piece's end is the next one's start: a break's exact axis point)
            ctrl.extend(three.into_iter().skip(usize::from(!ctrl.is_empty())));
        }
        // The bound below takes every weight at most 1.18 (`1 + tan^2(pi / 8)` rounded up), as
        // on an arc; a far range's rounding of `tau` past its arc could break that.
        if ctrl.iter().any(|&(_, _, w)| !(w > 0.0 && w <= W_MOST)) {
            return None;
        }
        let (sin0, cos0) = (
            scx_num::fmath::sin(self.start),
            scx_num::fmath::cos(self.start),
        );
        let (c, d) = (self.amp_cos, self.amp_sin);
        let p = c * cos0 - s * d * sin0;
        let q = c * sin0 + s * d * cos0;
        let mean = self.mean;
        let mut spans = Vec::with_capacity(ends.len().saturating_sub(1));
        let mut largest = 0.0_f64;
        for (i, w2) in ends.windows(2).enumerate() {
            let (&[t0, t1], Some(three)) = (w2, ctrl.get(2 * i..2 * i + 3)) else {
                return None;
            };
            // the quadratic's homogeneous W and V
            let w: Vec<f64> = three.iter().map(|&(_, _, w)| w).collect();
            let v: Vec<f64> = three
                .iter()
                .map(|&(x, y, w)| mean * w + p * (x * w) + q * (y * w))
                .collect();
            let (&[w0, w1, w2], &[v0, v1, v2]) = (w.as_slice(), v.as_slice()) else {
                return None;
            };
            let raise =
                |x0: f64, x1: f64, x2: f64| [x0, (x0 + 2.0 * x1) / 3.0, (2.0 * x1 + x2) / 3.0, x2];
            let ww = raise(w0, w1, w2);
            let vv = raise(v0, v1, v2);
            let uu = [
                t0 * w0,
                (t1 * w0 + 2.0 * t0 * w1) / 3.0,
                (2.0 * t1 * w1 + t0 * w2) / 3.0,
                t1 * w2,
            ];
            let span: RationalSpan = uu
                .into_iter()
                .zip(vv)
                .zip(ww)
                .map(|((u, v), w)| ([u, v], w))
                .collect();
            for &([x, y], _) in &span {
                largest = largest.max(x.abs()).max(y.abs());
            }
            spans.push(span);
        }
        if s < 0.0 {
            // (along `t` the angle falls)
            spans.reverse();
            for span in &mut spans {
                span.reverse();
            }
        }
        let size = mean.abs() + c.abs() + d.abs();
        let far = a.abs().max(b.abs());
        let arc = self.arcs.length() / 4.0;
        let shift = 4.0 * f64::EPSILON * (far + 3.3 * arc);
        let error = 2.0
            * (scx_num::certified::gamma(64) * 4.0 * (largest + size + far)
                + shift * (1.0 + 1.66 * (c.abs() + d.abs()) / arc));
        let finite = error.is_finite()
            && spans
                .iter()
                .flatten()
                .all(|([x, y], w)| x.is_finite() && y.is_finite() && *w > 0.0);
        finite.then_some((spans, error))
    }

    /// The same curve run the other way, `C'(t) = C(-t)`: the sense and the sine's
    /// amplitude reversed. Exact: `start + (-s) t` is `start + s (-t)` and
    /// `sin(-t) = -sin t` to the bit (the sine is odd in `fmath`).
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            sense: self.sense.reversed(),
            amp_sin: -self.amp_sin,
            ..*self
        }
    }
}

#[cfg(test)]
mod tests {

    /// A single arc's line carries its middle's parameter, which only `on_arc` takes: `new`
    /// refuses the arcs (a rebuild through it fails rather than dropping the middle), and
    /// `on_arc` refuses the quarter arcs.
    #[test]
    fn a_single_arc_line_is_built_with_its_middle() {
        let one = Arcs::mobius(0.7).unwrap();
        let line = |offset: f64| {
            AngleLine2::on_arc(one, offset, AngleAxis::V, 0.2, Sense::Forward, 1.5).unwrap()
        };
        assert!(AngleLine2::new(one, AngleAxis::V, 0.2, Sense::Forward, 1.5, 0.0).is_err());
        assert!(
            AngleLine2::on_arc(Arcs::half(), 1.0, AngleAxis::V, 0.0, Sense::Forward, 0.0).is_err()
        );
        assert!(AngleLine2::on_arc(one, f64::NAN, AngleAxis::V, 0.0, Sense::Forward, 0.0).is_err());
        // The offset moves the angle coordinate and nothing else; the other stays fixed.
        let (a, b) = (line(0.0), line(3.0));
        for t in [-0.3, 0.0, 0.4] {
            let (p, q) = (a.point(t), b.point(t));
            assert!((q.y - p.y - 3.0).abs() < 1e-15 && q.x == p.x && p.x == 1.5);
        }
        assert_eq!(b.offset(), 3.0);
        assert_eq!(b.reversed().offset(), 3.0);
    }
    use super::*;
    use core::f64::consts::{FRAC_PI_2, PI};

    fn lines() -> Vec<AngleLine2> {
        let mut out = Vec::new();
        for arcs in [Arcs::turn(1.0), Arcs::turn(2.0 * PI * 3.0), Arcs::half()] {
            for axis in [AngleAxis::U, AngleAxis::V] {
                for sense in [Sense::Forward, Sense::Reversed] {
                    out.push(AngleLine2::new(arcs, axis, 0.3, sense, 1.5, -0.25).unwrap());
                }
            }
        }
        out
    }

    /// A quarter arcs' line's angle coordinate is the arc map's enclosure as it is: only a
    /// single arc adds its middle, since an interval sum widens even by an exact zero
    /// (`FIX-500`: the widened seam turned valid NURBS twins' checks into refusals).
    #[test]
    fn a_quarter_arc_line_does_not_widen_the_arc_map() {
        for line in lines() {
            for t in [-0.9, 0.0, 0.3, 1.7] {
                let ti = Ivl::from(t);
                let (a, _) =
                    angle_jet::<Ivl, 1>(line.arcs, line.start, line.sense, ti, Approach::Above);
                let j = line.jet_over::<Ivl, 1>(ti, Approach::Above);
                let got = match line.axis {
                    AngleAxis::U => j.point.x,
                    AngleAxis::V => j.point.y,
                };
                assert_eq!((got.lo, got.hi), (a.lo, a.hi), "{line:?} at {t}");
            }
        }
    }

    #[test]
    fn the_angle_coordinate_is_the_arc_parameter() {
        for c in lines() {
            for i in -20..=20 {
                let t = f64::from(i) * 0.07;
                if let ParamDomain::Bounded(e) = c.domain()
                    && !e.contains_value(t, 0.0)
                {
                    continue;
                }
                let p = c.point(t);
                let (a, b) = match c.axis() {
                    AngleAxis::U => (p.x, p.y),
                    AngleAxis::V => (p.y, p.x),
                };
                let want = c.arcs().parameter(c.angle(t));
                assert!((a - want).abs() < 1e-14 * (1.0 + want.abs()), "{c:?} {t}");
                assert!((c.arcs().angle(a) - c.angle(t)).abs() < 1e-14 * (1.0 + t.abs()));
                assert!(
                    (c.parameter(p) - t).abs() < 1e-14 * (1.0 + t.abs()),
                    "{c:?} {t}"
                );
                assert_eq!(b, 1.5 - 0.25 * t);
            }
        }
    }

    /// A single arc's line, its middle off the origin, on each axis and in each sense.
    #[test]
    fn an_arc_line_gives_back_its_parameter() {
        let arcs = Arcs::mobius(1.0).unwrap();
        for axis in [AngleAxis::U, AngleAxis::V] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let c = AngleLine2::on_arc(arcs, 0.5, axis, 0.3, sense, 2.0).unwrap();
                for t in [-0.9, -0.2, 0.0, 0.4, 1.1] {
                    let back = c.parameter(c.point(t));
                    assert!((back - t).abs() < 1e-14, "{c:?} {t}: {back}");
                }
            }
        }
    }

    #[test]
    fn derivatives_match_differences_on_both_sides() {
        let h = 1e-6;
        for c in lines() {
            for t in [0.11, -0.4, FRAC_PI_2 - 0.35, 0.9] {
                let j: CurveJet2<3> = c.jet(t, Approach::Above);
                for n in 0..3 {
                    let lo: CurveJet2<3> = c.jet(t - h, Approach::Above);
                    let hi: CurveJet2<3> = c.jet(t + h, Approach::Above);
                    let (fl, fh) = if n == 0 {
                        (
                            lo.point - Point2::new(0.0, 0.0),
                            hi.point - Point2::new(0.0, 0.0),
                        )
                    } else {
                        (lo.d[n - 1], hi.d[n - 1])
                    };
                    let fd = (fh - fl) * (0.5 / h);
                    let scale = 1.0 + j.d[n].length();
                    assert!((fd - j.d[n]).length() < 1e-5 * scale, "{c:?} {t} {n}");
                }
            }
        }
    }

    #[test]
    fn a_break_has_one_tangent_and_two_curvatures() {
        // Angle pi/2 is a break of the turn: reached at t = pi/2 - 0.3, forward.
        let c =
            AngleLine2::new(Arcs::turn(1.0), AngleAxis::U, 0.3, Sense::Forward, 0.0, 0.0).unwrap();
        let t = FRAC_PI_2 - 0.3;
        let below: CurveJet2<2> = c.jet(t, Approach::Below);
        let above: CurveJet2<2> = c.jet(t, Approach::Above);
        assert!((below.point - above.point).length() < 1e-15);
        assert!((below.d[0] - above.d[0]).length() < 1e-14);
        assert!(below.d[1].x * above.d[1].x < 0.0, "{below:?} {above:?}");
        // Reversed, the side in t is the other side in the angle.
        let r = c.reversed();
        let rb: CurveJet2<2> = r.jet(-t, Approach::Below);
        assert!((rb.d[1].x - above.d[1].x).abs() < 1e-12, "{rb:?} {above:?}");
    }

    #[test]
    fn reversed_runs_back() {
        for c in lines() {
            let r = c.reversed();
            for t in [0.0, 0.2, -0.7] {
                assert_eq!(r.point(-t), c.point(t));
            }
        }
    }

    #[test]
    fn a_single_arc_cannot_be_proved_from_ends_across_a_pole() {
        let v = AngleAxis::V;
        let a =
            AngleLine2::on_arc(Arcs::mobius(1.0).unwrap(), 0., v, 0., Sense::Forward, 1.).unwrap();
        let span = Extent1d::new(0., 2. * PI).unwrap();
        assert!(!a.stays(v, span, 2., false));
        assert!(!a.stays(v, span, -2., true));
    }

    #[test]
    fn a_straddling_single_arc_needs_both_ends_within_one_radian() {
        // At the near end the enclosure of the parameter straddles zero.
        // Move the far end from one radian to just beyond it, so little
        // that the rounded angle is still one radian.
        let v = AngleAxis::V;
        let span = Extent1d::new(0., 1.25).unwrap();
        let room = 0.151_679_167_450_762_38;
        for sense in [Sense::Forward, Sense::Reversed] {
            let s = sense.sign();
            for start in [0.25_f64, 0.25_f64.next_down()] {
                let line = AngleLine2::on_arc(
                    Arcs::mobius(1.).unwrap(),
                    s * room,
                    v,
                    -s * start,
                    sense,
                    0.,
                )
                .unwrap();
                assert_eq!(line.angle(span.max()), s);
                assert_eq!(line.stays(v, span, 0., s > 0.), start == 0.25);
                // Clear enclosures still decide either way.
                assert!(line.stays(v, span, -s, s > 0.));
                assert!(!line.stays(v, span, s, s > 0.));
            }
        }
    }

    /// A meridian to the pole and a latitude circle of a ball stay within the ends they run to, to the
    /// bit, where their enclosures pass them; a number past the end does not, nor does an end that is
    /// cut inside the line's range.
    #[test]
    fn a_line_stays_on_its_side_of_an_end_it_reaches() {
        let over = |lo, hi| Extent1d::new(lo, hi).unwrap();
        let (u, v) = (AngleAxis::U, AngleAxis::V);
        let line = |arcs, axis, start, other, rate| {
            AngleLine2::new(arcs, axis, start, Sense::Forward, other, rate).unwrap()
        };
        let up = line(Arcs::half(), v, -FRAC_PI_2, 0.25, 0.0);
        let whole = over(0.0, PI);
        assert!(up.stays(v, whole, 0.0, true) && up.stays(v, whole, 1.0, false));
        assert!(up.stays(u, whole, 0.25, true) && up.stays(u, whole, 0.25, false));
        assert!(!up.stays(u, whole, 0.25_f64.next_up(), true));
        assert!(!up.stays(v, over(0.0, PI.next_up()), 1.0, false));
        assert!(!up.stays(v, over(-1e-15, PI), 0.0, true));
        assert!(!up.stays(v, whole, 0.5, true) && !up.stays(v, whole, 0.5, false));
        assert!(up.stays(v, over(FRAC_PI_2, PI), 0.5, true));
        assert!(!up.stays(v, over(FRAC_PI_2.next_down(), PI), 0.5, true));
        // between two breaks: by the ends' enclosures
        assert!(up.stays(v, over(2.0, PI), 0.6, true) && !up.stays(v, over(2.0, PI), 0.7, true));
        // past either end of the half turn the end arc's formula runs on: `v` is 1.705 to 1.820 and
        // -0.820 to -0.705 here, and a multiple of the span is no break
        let on = line(Arcs::half(), v, 0.0, 0.0, 0.0);
        for (lo, hi, at, inner, above) in
            [(2.8, 2.9, 1.5, 1.9, false), (-2.9, -2.8, -0.5, -0.9, true)]
        {
            assert!(!on.stays(v, over(lo, hi), at, above), "{at}");
            assert!(on.stays(v, over(lo, hi), at, !above), "{at}");
            assert!(on.stays(v, over(lo, hi), inner, above), "{inner}");
        }
        // a turn has a break at every multiple
        let round = line(Arcs::turn(1.0), u, 0.0, 0.5, 0.0);
        assert!(round.stays(u, over(12.0, 4.0 * PI), 2.0, false));
        assert!(round.stays(u, over(-FRAC_PI_2, -1.0), -0.25, true));
        // past the pole the map turns back
        assert!(!up.stays(v, over(0.0, 7.0), 1.0, false));
        let turn = over(0.0, 2.0 * PI);
        assert!(round.stays(u, turn, 0.0, true) && round.stays(u, turn, 1.0, false));
        assert!(!round.stays(u, over(0.0, (2.0 * PI).next_up()), 1.0, false));
        assert!(!round.stays(u, over(-1e-300, 1.0), 0.0, true));
        // the affine coordinate with a rate
        let slant = line(Arcs::turn(1.0), u, 0.0, 0.5, -0.25);
        assert!(slant.stays(v, over(0.0, 1.0), 0.25, true));
        assert!(!slant.stays(v, over(0.0, 1.0), 0.25_f64.next_up(), true));
    }

    #[test]
    fn intervals_enclose_the_values() {
        for c in lines() {
            for (lo, hi) in [(0.1, 0.2), (-0.5, 1.4), (1.0, 1.0)] {
                let e = c.point_over(Ivl::new(lo, hi));
                for i in 0..=16 {
                    let t = lo + (hi - lo) * f64::from(i) / 16.0;
                    let p = c.point(t);
                    assert!(
                        e.x.lo <= p.x && p.x <= e.x.hi && e.y.lo <= p.y && p.y <= e.y.hi,
                        "{c:?} {t} {e:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn non_finite_data_is_refused() {
        let a = Arcs::turn(1.0);
        let f = Sense::Forward;
        assert!(AngleLine2::new(a, AngleAxis::U, f64::NAN, f, 0.0, 0.0).is_err());
        assert!(AngleLine2::new(a, AngleAxis::U, 0.0, f, f64::INFINITY, 0.0).is_err());
        assert!(AngleLine2::new(a, AngleAxis::U, 0.0, f, 0.0, f64::NAN).is_err());
    }

    fn waves() -> Vec<AngleWave2> {
        let mut out = Vec::new();
        for arcs in [Arcs::turn(1.0), Arcs::turn(2.0 * PI * 3.0)] {
            for sense in [Sense::Forward, Sense::Reversed] {
                out.push(AngleWave2::new(arcs, 0.3, sense, 1.5, -0.25, 0.75).unwrap());
            }
        }
        out
    }

    #[test]
    fn a_wave_is_the_arc_parameter_and_a_sinusoid() {
        for c in waves() {
            for i in -40..=40 {
                let t = f64::from(i) * 0.17;
                let p = c.point(t);
                let want = c.arcs().parameter(c.angle(t));
                assert!((p.x - want).abs() < 1e-14 * (1.0 + want.abs()), "{c:?} {t}");
                let v = 1.5 - 0.25 * scx_num::fmath::cos(t) + 0.75 * scx_num::fmath::sin(t);
                assert!((p.y - v).abs() < 1e-15 * 4.0, "{c:?} {t}");
            }
        }
    }

    /// The rational spans hold the wave: at each `t` the span whose `u` range holds `u(t)` has
    /// that `u` at its local `(u - u0) / (u1 - u0)` (the arc parameter is affine there) and the
    /// wave's `v` within the error carried; the spans run along `t`, end to end, from `u(lo)`
    /// to `u(hi)`; positive weights. A far start and a wave of a turn are taken; more than a
    /// turn is refused.
    #[test]
    fn a_wave_s_rational_spans_hold_it() {
        let mut all = waves();
        all.push(
            AngleWave2::new(
                Arcs::turn(2.0 * PI * 10.0),
                2000.3,
                Sense::Forward,
                -40.0,
                8.0,
                -3.0,
            )
            .unwrap(),
        );
        for c in all {
            for (lo, hi) in [(-0.4, 1.3), (0.2, 0.2 + 2.0 * PI), (-3.0, 2.5)] {
                let (spans, error) = c.rational_spans(lo, hi).unwrap();
                let far = c.point(lo).x.abs().max(c.point(hi).x.abs());
                assert!(error > 0.0 && error < 1e-12 * (1.0 + far), "{error:e}");
                let at = |span: &Vec<([f64; 2], f64)>, x: f64| {
                    let mut level: Vec<[f64; 3]> =
                        span.iter().map(|&([u, v], w)| [u, v, w]).collect();
                    while level.len() > 1 {
                        level = level
                            .windows(2)
                            .map(|p| core::array::from_fn(|k| (1.0 - x) * p[0][k] + x * p[1][k]))
                            .collect();
                    }
                    [level[0][0] / level[0][2], level[0][1] / level[0][2]]
                };
                let (first, last) = (spans.first().unwrap(), spans.last().unwrap());
                let ends = [at(first, 0.0), at(last, 1.0)];
                for (e, t) in ends.iter().zip([lo, hi]) {
                    let p = c.point(t);
                    let tol = 1e-13 * (1.0 + p.x.abs());
                    assert!(
                        (e[0] - p.x).abs() < tol && (e[1] - p.y).abs() < error,
                        "{c:?} {t}"
                    );
                }
                for i in 0..=200 {
                    let t = lo + (hi - lo) * f64::from(i) / 200.0;
                    let p = c.point(t);
                    let held = spans.iter().any(|span| {
                        let (u0, u1) = (at(span, 0.0)[0], at(span, 1.0)[0]);
                        let x = (p.x - u0) / (u1 - u0);
                        (-1e-9..=1.0 + 1e-9).contains(&x) && {
                            let q = at(span, x.clamp(0.0, 1.0));
                            (q[0] - p.x).abs() <= 1e-13 * (1.0 + p.x.abs())
                                && (q[1] - p.y).abs() <= error
                        }
                    });
                    assert!(held, "{c:?} {t}");
                }
                assert!(spans.iter().flatten().all(|&(_, w)| w > 0.0));
            }
            assert!(c.rational_spans(0.0, 2.0 * PI + 0.5).is_none());
            assert!(c.rational_spans(1.0, 1.0).is_none());
        }
    }

    /// zzGC: far out the arcs' break slack grows with the parameter, and `Arcs::bezier` ran
    /// an arc on past a break 2.25e-4 after the start (a turn of 1e-3 at 1.6e10), weight 2.34:
    /// the first span's start was 0.48 off the wave's true height 0 with an error of 0.19.
    /// Cut at every break, each span's ends are the wave's within the error carried (or the
    /// spans are declined), here and at a period of 1 with amplitude 100.
    #[test]
    fn a_far_wave_s_spans_are_cut_at_every_break() {
        let far = [
            (
                Arcs::try_turn(0.001).unwrap(),
                100_000_000_000_001.5,
                0.0,
                1.0,
            ),
            (
                Arcs::try_turn(1.0).unwrap(),
                100_000_000_000_001.5,
                0.0,
                100.0,
            ),
        ];
        for (arcs, start, c, d) in far {
            let w = AngleWave2::new(arcs, start, Sense::Forward, 0.0, c, d).unwrap();
            let (spans, error) = w.rational_spans(0.0, 6.0).unwrap();
            let (a, b) = (
                w.arcs.parameter(w.angle(0.0)),
                w.arcs.parameter(w.angle(6.0)),
            );
            let breaks = w.arcs.breaks(a.min(b), a.max(b)).unwrap();
            assert_eq!(spans.len(), breaks.len() + 1);
            let ([_, v], weight) = spans[0][0];
            assert!((v / weight - w.point(0.0).y).abs() <= error, "{error}");
            let ([_, v], weight) = *spans[spans.len() - 1].last().unwrap();
            assert!((v / weight - w.point(6.0).y).abs() <= error, "{error}");
            for span in &spans {
                assert!(span.iter().all(|&(_, w)| w > 0.0 && w <= W_MOST));
            }
            // (zzGQ: past a turn, here 7, is declined however far out the arcs' slack reaches)
            assert!(w.rational_spans(0.0, 7.0).is_none());
        }
    }

    #[test]
    fn a_wave_s_derivatives_match_differences() {
        let h = 1e-6;
        for c in waves() {
            for t in [0.11, -0.4, FRAC_PI_2 - 0.35, 0.9, 4.0] {
                let j: CurveJet2<3> = c.jet(t, Approach::Above);
                for n in 0..3 {
                    let lo: CurveJet2<3> = c.jet(t - h, Approach::Above);
                    let hi: CurveJet2<3> = c.jet(t + h, Approach::Above);
                    let (fl, fh) = if n == 0 {
                        (
                            lo.point - Point2::new(0.0, 0.0),
                            hi.point - Point2::new(0.0, 0.0),
                        )
                    } else {
                        (lo.d[n - 1], hi.d[n - 1])
                    };
                    let fd = (fh - fl) * (0.5 / h);
                    let scale = 1.0 + j.d[n].length();
                    assert!((fd - j.d[n]).length() < 1e-5 * scale, "{c:?} {t} {n}");
                }
            }
        }
    }

    #[test]
    fn a_wave_shares_the_line_s_angle_coordinate() {
        // The helper both kinds use: the u of a wave is the u of the line, to the bit.
        for sense in [Sense::Forward, Sense::Reversed] {
            let a = Arcs::turn(2.0);
            let w = AngleWave2::new(a, 0.3, sense, 0.0, 1.0, 1.0).unwrap();
            let l = AngleLine2::new(a, AngleAxis::U, 0.3, sense, 0.0, 0.0).unwrap();
            for t in [0.0, 1.27, -2.5, FRAC_PI_2 - 0.3] {
                for side in [Approach::Below, Approach::Above] {
                    let (jw, jl): (CurveJet2<2>, CurveJet2<2>) = (w.jet(t, side), l.jet(t, side));
                    assert_eq!(jw.point.x, jl.point.x);
                    assert_eq!(jw.d[0].x, jl.d[0].x);
                    assert_eq!(jw.d[1].x, jl.d[1].x);
                }
            }
        }
    }

    #[test]
    fn a_wave_reversed_runs_back() {
        for c in waves() {
            let r = c.reversed();
            for t in [0.0, 0.2, -0.7, 3.9] {
                assert_eq!(r.point(-t), c.point(t));
            }
            assert_eq!(r.reversed(), c);
        }
    }

    #[test]
    fn a_wave_s_intervals_enclose_the_values() {
        for c in waves() {
            for (lo, hi) in [(0.1, 0.2), (-0.5, 1.4), (1.0, 1.0), (-4.0, 4.0)] {
                let e = c.point_over(Ivl::new(lo, hi));
                for i in 0..=16 {
                    let t = lo + (hi - lo) * f64::from(i) / 16.0;
                    let p = c.point(t);
                    assert!(
                        e.x.lo <= p.x && p.x <= e.x.hi && e.y.lo <= p.y && p.y <= e.y.hi,
                        "{c:?} {t} {e:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_wave_refuses_non_finite_data() {
        let a = Arcs::turn(1.0);
        let f = Sense::Forward;
        assert!(AngleWave2::new(a, f64::NAN, f, 0.0, 0.0, 0.0).is_err());
        assert!(AngleWave2::new(a, 0.0, f, f64::INFINITY, 0.0, 0.0).is_err());
        assert!(AngleWave2::new(a, 0.0, f, 0.0, f64::NAN, 0.0).is_err());
        assert!(AngleWave2::new(a, 0.0, f, 0.0, 0.0, f64::NEG_INFINITY).is_err());
    }
}
