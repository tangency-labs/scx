// Written for solidcorex. Apache-2.0.
//! The offset generator of a screw-swept line, fitted piecewise linear with a certified chord
//! bound: the pin's `ScrewOffsetSection` (`surface::procedural_sweep::screw_offset`, #14683)
//! `approximate_over`, `approximate_profile`, `certify_profile` and their chord bounds, in
//! scx's shape (row PF4397).
//!
//! For the line `P(t) = s + b t` and the screw's velocity per radian
//! `W(p) = lambda k + k x (p - o)` ([`super::OffsetGenerator`]'s sign), the unnormalised normal
//! is `V(t) = W(P(t)) x b = A + t B`, `A = W(s) x b`, `B = (k x b) x b`: affine in `t`. The
//! offset generator is `C = P + d V / |V|`. A chord over `t`-width `w` stands at most
//! `w^2 max |C''| / 8` from `C`, and `|C''| <= 2 |d| |V x B| |B| / |V|^3`, where `V x B = A x B`
//! is constant over the line (Patrikalakis, Maekawa and Cho, *Shape Interrogation for
//! Computer Aided Design and Manufacturing*, §11.3.1). Rounded interval arithmetic encloses
//! the bound, the denominator's least value over the chord, and each stored end's distance
//! from its exact point.
//!
//! The line's parameter is the generator's own `v` through the map `t = (v - lo) / (hi - lo)`
//! (the pin's `source`): `[0, 1]` for a [`Generator::Line`](super::super::Generator::Line),
//! whose `t` is `v` itself, and the knot span of a two-point degree-1 NURBS curve. The fitted
//! curve keeps `v`: its knots are the chords' ends mapped back, its ends the sweep's range
//! exactly, so the offset surface's `uv` is the source's.
//!
//! The offset is proved regular over the range before it is fitted ([`super::regular`], the
//! pin's `certify_regular`, which the pin runs inside `approximate_over` and again inside
//! `certify_profile`; once here, on the same range).
//!
//! Deviations: the pin halves the tolerance for the chords and certifies the stored curve
//! against the whole; the same here. The pin's subdivision caps are [`super::MAX_LEAVES`] and
//! [`super::MAX_DEPTH`].

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::Ended;
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::blend::tay::{Tay, tay_sqrt};

use super::{MAX_DEPTH, MAX_LEAVES, ScrewedError};

/// The offset generator `C = P + d V / |V|` of a screw-swept line (module docs).
pub(super) struct LineSection {
    /// The source map `t = (v - lo) / (hi - lo)`.
    lo: f64,
    hi: f64,
    /// `P(0)`, `P'(t)`, `V(0)` and `V'(t)`, as stored (the interval forms enclose the exact).
    start: Point3,
    tangent: Vec3,
    normal_start: Vec3,
    normal_rate: Vec3,
    start_box: Point3<Ivl>,
    tangent_box: Vec3<Ivl>,
    normal_start_box: Vec3<Ivl>,
    normal_rate_box: Vec3<Ivl>,
    d: f64,
    /// The screw's origin and stored axis, and its rise per radian `pitch / 2 pi` enclosed
    /// (the pin's `origin`, `axis` and `rise_box`, read by the meridian bounds).
    origin: Point3,
    axis: Vec3,
    rise_box: Ivl,
}

/// The chords' ends ([`LineSection::chords`]): strictly ascending line parameters `t` and the
/// generator's points there, the first and last the interval's ends.
struct Chords {
    t: Vec<f64>,
    points: Vec<Point3>,
}

impl LineSection {
    /// The section of the line `P(v) = a + (b - a) (v - lo) / (hi - lo)` screwed about the axis
    /// through `origin` along the unit `axis` with the rise `pitch` per turn (`lambda = pitch /
    /// 2 pi` per radian), offset by `d` along `V` (module docs); `None` where the data is not
    /// finite, the line has no length or `[lo, hi]` is not ascending.
    pub(crate) fn new(
        (a, b): (Point3, Point3),
        (lo, hi): (f64, f64),
        (origin, axis, pitch): (Point3, Vec3, f64),
        d: f64,
    ) -> Option<Self> {
        let lambda = pitch / TAU;
        let width = hi - lo;
        let finite = a.is_finite() && b.is_finite() && d.is_finite() && lambda.is_finite();
        if !finite || !width.is_finite() || width <= 0.0 {
            return None;
        }
        let start_box = a.map(Ivl::from);
        let tangent_box = b.map(Ivl::from) - start_box;
        let start = a;
        let tangent = tangent_box.map(Ivl::mid);
        let k = axis.map(Ivl::from);
        let velocity = k * Ivl::from(lambda) + k.cross(start_box - origin.map(Ivl::from));
        let normal_start_box = velocity.cross(tangent_box);
        let normal_rate_box = k.cross(tangent_box).cross(tangent_box);
        let normal_start = (axis * lambda + axis.cross(start - origin)).cross(tangent);
        let normal_rate = axis.cross(tangent).cross(tangent);
        let finite = |v: Vec3<Ivl>| [v.x, v.y, v.z].iter().all(|x| x.is_finite());
        let ok = tangent.is_finite()
            && tangent.length_squared() > 0.0
            && normal_start.is_finite()
            && normal_rate.is_finite()
            && finite(normal_start_box)
            && finite(normal_rate_box);
        ok.then_some(Self {
            lo,
            hi,
            start,
            tangent,
            normal_start,
            normal_rate,
            start_box,
            tangent_box,
            normal_start_box,
            normal_rate_box,
            d,
            origin,
            axis,
            rise_box: Ivl::from(pitch) / Ivl::new(TAU, TAU),
        })
    }

    /// The generator's point at the line parameter `t`, in floating point (the pin's
    /// `evaluate`); `None` where the normal is singular or the point not finite.
    fn point(&self, t: f64) -> Option<Point3> {
        let v = self.normal_start + self.normal_rate * t;
        let length = v.length();
        if !(length.is_finite() && length > 0.0) {
            return None;
        }
        let p = self.start + self.tangent * t + v * (self.d / length);
        p.is_finite().then_some(p)
    }

    /// `V` over the line parameters `t`, enclosed.
    fn normal_box(&self, t: Ivl) -> Vec3<Ivl> {
        self.normal_start_box + self.normal_rate_box * t
    }

    /// The generator's points over `t`, enclosed. At `d = 0` the line itself, its normal never
    /// divided by (the pin's `point_box`).
    fn point_box(&self, t: Ivl) -> Point3<Ivl> {
        let line = self.start_box + self.tangent_box * t;
        if self.d == 0.0 {
            return line;
        }
        let normal = self.normal_box(t);
        line + normal * (Ivl::from(self.d) / normal.norm())
    }

    /// How far `p` may stand from the generator's exact point at a `t` in `t`.
    fn end_error(&self, t: Ivl, p: Point3) -> f64 {
        (self.point_box(t) - p.map(Ivl::from)).norm().hi
    }

    /// The bound of the chord from `a` to `b` between the line parameters enclosed by `from`
    /// and `to` from the generator at the same parameter (module docs; the pin's
    /// `chord_bound_enclosed`); infinite where `V` is not proved non-zero over the chord.
    fn chord_bound(&self, from: Ivl, to: Ivl, a: Point3, b: Point3) -> f64 {
        let n = self.normal_box(Ivl::new(from.lo, to.hi));
        let lower = (n.x * n.x + n.y * n.y + n.z * n.z).lo;
        // A NaN end is refuted too.
        if lower.is_nan() || lower <= 0.0 {
            return f64::INFINITY;
        }
        let cross = self.normal_start_box.cross(self.normal_rate_box).norm();
        let rate = self.normal_rate_box.norm();
        let sq = Ivl::from(lower);
        let curvature = Ivl::from(2.0) * Ivl::from(self.d.abs()) * cross * rate / (sq * sq.sqrt());
        let width = to - from;
        let chord = curvature * width * width / Ivl::from(8.0);
        let ends = self.end_error(from, a).max(self.end_error(to, b));
        (chord + Ivl::from(ends)).hi
    }

    /// `t` of the generator parameter `v`, enclosed.
    fn to_line(&self, v: f64) -> Ivl {
        (Ivl::from(v) - Ivl::from(self.lo)) / (Ivl::from(self.hi) - Ivl::from(self.lo))
    }

    /// Chords from `from` to `to` (line parameters), each certified within `aim` of the
    /// generator (the pin's `approximate_over`): a chord past the aim is halved, depth first
    /// and left first so the ends come out ascending. One unit of `budget` per chord asked.
    ///
    /// # Errors
    ///
    /// [`ScrewedError::NotWithin`] past the pin's caps ([`Ended::Cap`]) or where a chord has
    /// no floating-point middle ([`Ended::NoRoom`]); [`ScrewedError::NotRegular`] for a point
    /// whose normal is singular in floating point; the budget and the stop.
    fn chords(
        &self,
        (from, to): (f64, f64),
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Chords, ScrewedError> {
        let first = self.point(from).ok_or(ScrewedError::NotRegular)?;
        let last = self.point(to).ok_or(ScrewedError::NotRegular)?;
        let mut pending = vec![(from, to, first, last, 0_u32)];
        let mut out = Chords {
            t: vec![from],
            points: vec![first],
        };
        let mut splits = 0_usize;
        while let Some((t0, t1, a, b, depth)) = pending.pop() {
            stop.check().map_err(|_| ScrewedError::Stopped)?;
            budget.charge(1).map_err(|_| ScrewedError::Exhausted)?;
            let bound = self.chord_bound(Ivl::from(t0), Ivl::from(t1), a, b);
            if bound.is_finite() && bound <= aim {
                out.t.push(t1);
                out.points.push(b);
                continue;
            }
            if depth >= MAX_DEPTH || splits >= MAX_LEAVES - 1 {
                return Err(ScrewedError::NotWithin {
                    bound,
                    ended: Ended::Cap,
                });
            }
            let mid = t0 + (t1 - t0) * 0.5;
            if mid <= t0 || mid >= t1 {
                return Err(ScrewedError::NotWithin {
                    bound,
                    ended: Ended::NoRoom,
                });
            }
            let p = self.point(mid).ok_or(ScrewedError::NotRegular)?;
            pending.push((mid, t1, p, b, depth + 1));
            pending.push((t0, mid, a, p, depth + 1));
            splits += 1;
        }
        Ok(out)
    }

    /// The generator over `range` (its own `v`) fitted by a degree-1 curve on `v` within
    /// `within`, and the certified bound of its distance from the generator at the same `v`
    /// (the pin's `approximate_profile`): chords within half of `within`, their ends mapped
    /// back to `v` (the range's ends exactly), and the stored curve certified again
    /// ([`Self::certify`]).
    ///
    /// # Errors
    ///
    /// Those of the chords; [`ScrewedError::NotWithin`] ([`Ended::Floor`]) where the mapped
    /// knots do not ascend or the stored curve's bound is past `within`.
    pub(super) fn fit(
        &self,
        range: Extent1d,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(NurbsCurve<3>, f64), ScrewedError> {
        let floor = |bound| ScrewedError::NotWithin {
            bound,
            ended: Ended::Floor,
        };
        let width = self.hi - self.lo;
        let (v0, v1) = (range.min(), range.max());
        let chords = self.chords(
            ((v0 - self.lo) / width, (v1 - self.lo) / width),
            within * 0.5,
            budget,
            stop,
        )?;
        let mut knots: Vec<f64> = chords.t.iter().map(|&t| self.lo + width * t).collect();
        if let Some(k) = knots.first_mut() {
            *k = v0;
        }
        if let Some(k) = knots.last_mut() {
            *k = v1;
        }
        if knots
            .array_windows::<2>()
            .any(|&[a, b]| !(a.is_finite() && b.is_finite() && a < b))
        {
            return Err(floor(f64::INFINITY));
        }
        let mut all = Vec::with_capacity(knots.len() + 2);
        all.push(v0);
        all.extend_from_slice(&knots);
        all.push(v1);
        let curve = KnotVector::new(1, all)
            .ok()
            .and_then(|kv| {
                NurbsCurve::new(
                    kv,
                    chords.points.iter().map(|p| p.to_array()).collect(),
                    None,
                )
                .ok()
            })
            .ok_or_else(|| floor(f64::INFINITY))?;
        let bound = self.certify(&curve).ok_or_else(|| floor(f64::INFINITY))?;
        if bound > within {
            return Err(floor(bound));
        }
        Ok((curve, bound))
    }

    /// The certified bound of the distance from the degree-1 curve `curve` (on the generator's
    /// `v`) to the generator at the same `v`, each span's chord bound with its knots mapped to
    /// the line's `t` enclosed (the pin's `certify_profile`, its regularity proved by the
    /// caller over the same range); `None` for a curve that is not a clamped polynomial
    /// degree-1 curve of finite points, or a bound not finite.
    pub(super) fn certify(&self, curve: &NurbsCurve<3>) -> Option<f64> {
        if curve.degree() != 1 || curve.weights().is_some() {
            return None;
        }
        let (pts, knots) = (curve.points(), curve.knots());
        let n = pts.len();
        if !(2..=MAX_LEAVES + 1).contains(&n) || knots.len() != n + 2 {
            return None;
        }
        let mut bound = 0.0_f64;
        for (i, &[p, q]) in pts.array_windows::<2>().enumerate() {
            let (&a, &b) = (knots.get(i + 1)?, knots.get(i + 2)?);
            if !(a.is_finite() && b.is_finite() && a < b) {
                return None;
            }
            let (p, q) = (Point3::from_array(p), Point3::from_array(q));
            if !(p.is_finite() && q.is_finite()) {
                return None;
            }
            bound = bound.max(self.chord_bound(self.to_line(a), self.to_line(b), p, q));
        }
        bound.is_finite().then_some(bound)
    }
}

/// The section's axial half-plane coordinates over a parameter interval, enclosed (the pin's
/// `MeridianBounds`): the radius, the height with the angular phase's lift taken off, their
/// rates along the line parameter `t`, and the phase itself on the open half-plane.
#[derive(Clone, Copy, Debug)]
pub(crate) struct MeridianBounds {
    pub(crate) radius: Ivl,
    pub(crate) height: Ivl,
    pub(crate) radius_rate: Ivl,
    pub(crate) height_rate: Ivl,
    pub(crate) phase: Ivl,
}

/// [`MeridianBounds`] over an interval of offsets, with the rates along the offset at fixed
/// `t` and the oriented area against the source's normal (the pin's `MeridianFamilyBounds`):
/// a positive lower bound of that area proves the offset regular and on the source's side.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FamilyBounds {
    pub(crate) section: MeridianBounds,
    pub(crate) radius_distance: Ivl,
    pub(crate) height_distance: Ivl,
    pub(crate) oriented_area: Ivl,
}

/// Whether every end of `x` is finite.
fn bounded(x: Ivl) -> bool {
    x.lo.is_finite() && x.hi.is_finite()
}

impl LineSection {
    /// The line's two points `P(0)` and `P(1)` (the pin's `NormalOffsetSource::points`).
    pub(crate) fn points(&self) -> (Point3, Point3) {
        (self.start, self.start + self.tangent_box.map(Ivl::mid))
    }

    /// The offset `d`.
    pub(crate) const fn distance(&self) -> f64 {
        self.d
    }

    /// The meridian frame `(e, k x e, k)` about the stored axis made unit, `e` the part of
    /// `radial` square to it made unit, all enclosed (the pin's `meridian_frame`); `None`
    /// where the axis or `e` is not proved off zero.
    fn meridian_frame(&self, radial: Vec3) -> Option<(Vec3<Ivl>, Vec3<Ivl>, Vec3<Ivl>)> {
        let k = self.axis.map(Ivl::from);
        let length = k.norm();
        if length.lo <= 0.0 || !length.hi.is_finite() {
            return None;
        }
        let axis = k * (Ivl::from(1.0) / length);
        let radial = radial.map(Ivl::from);
        let reference = radial - axis * radial.dot(axis);
        let length = reference.norm();
        if length.lo <= 0.0 || !length.hi.is_finite() {
            return None;
        }
        let e = reference * (Ivl::from(1.0) / length);
        Some((e, axis.cross(e), axis))
    }

    /// [`MeridianBounds`] over `t` in `[from, to]` at the section's own offset (the pin's
    /// `meridian_bounds`).
    ///
    /// # Errors
    ///
    /// Those of [`Self::family_bounds`], and an interval whose chart is not proved regular.
    pub(crate) fn meridian_bounds(
        &self,
        from: f64,
        to: f64,
        radial: Vec3,
    ) -> Result<MeridianBounds, &'static str> {
        Ok(self
            .family_bounds(from, to, radial, Ivl::from(self.d))?
            .ok_or("the section interval does not prove a regular open meridian chart")?
            .section)
    }

    /// [`FamilyBounds`] over `t` in `[from, to]` and the offsets `distance` (the pin's
    /// `meridian_family_chart_bounds`, in scx's sign of `V`, whose oriented area is taken
    /// against `-V` so that it is the pin's): `None` where `V` or the open half-plane on
    /// `radial` is not proved over the interval, which a caller may cut.
    ///
    /// # Errors
    ///
    /// Non-finite or reversed parameters or offsets, a reference on the axis, or an enclosure
    /// that is not finite.
    pub(crate) fn family_bounds(
        &self,
        from: f64,
        to: f64,
        radial: Vec3,
        distance: Ivl,
    ) -> Result<Option<FamilyBounds>, &'static str> {
        if !from.is_finite() || !to.is_finite() || from > to {
            return Err("a meridian interval must be finite and ascending");
        }
        if !bounded(distance) || distance.lo > distance.hi {
            return Err("a meridian offset family must be finite and ascending");
        }
        let (e, f, axis) = self
            .meridian_frame(radial)
            .ok_or("a meridian reference cannot be proved off the axis")?;
        let t = Ivl::new(from, to);
        let v = self.normal_box(t);
        let length = v.norm();
        if !length.lo.is_finite() || length.lo <= 0.0 {
            return Ok(None);
        }
        let inverse = Ivl::from(1.0) / length;
        let normal = v * inverse;
        let normal_derivative =
            (self.normal_rate_box - normal * normal.dot(self.normal_rate_box)) * inverse;
        let point = (self.start_box + self.tangent_box * t + normal * distance)
            - self.origin.map(Ivl::from);
        let tangent = self.tangent_box + normal_derivative * distance;
        let (x, y) = (point.dot(e), point.dot(f));
        if x.lo <= 0.0 {
            return Ok(None);
        }
        let (dx, dy) = (tangent.dot(e), tangent.dot(f));
        let radius_squared = x.square() + y.square();
        let radius = radius_squared.sqrt();
        let phase = (y / x).atan();
        let phase_rate = (x * dy - y * dx) / radius_squared;
        let section = MeridianBounds {
            radius,
            height: point.dot(axis) - self.rise_box * phase,
            radius_rate: (x * dx + y * dy) / radius,
            height_rate: tangent.dot(axis) - self.rise_box * phase_rate,
            phase,
        };
        let parts = [
            section.radius,
            section.height,
            section.radius_rate,
            section.height_rate,
            section.phase,
        ];
        if !parts.into_iter().all(bounded) {
            return Err("the meridian interval is outside the finite range");
        }
        let (nx, ny) = (normal.dot(e), normal.dot(f));
        let k = self.axis.map(Ivl::from);
        let velocity = k.cross(point) + k * self.rise_box;
        let out = FamilyBounds {
            section,
            radius_distance: (x * nx + y * ny) / radius,
            height_distance: normal.dot(axis) - self.rise_box * (x * ny - y * nx) / radius_squared,
            // the pin's `(C' x W) . V_pin`, `V_pin = -V` here
            oriented_area: velocity.cross(tangent).dot(v),
        };
        let parts = [out.radius_distance, out.height_distance, out.oriented_area];
        if !parts.into_iter().all(bounded) {
            return Err("the meridian family derivative is outside the finite range");
        }
        Ok(Some(out))
    }

    /// `tan(-phase / 2)` and its Taylor coefficients (derivatives over their factorials) in
    /// `t`, each enclosed over the whole interval `t` (the pin's `meridian_half_angle_jet`):
    /// the positive half-plane on `radial` picks one meridian, and `-y / (|p| + x)` needs no
    /// angle.
    ///
    /// # Errors
    ///
    /// An interval not finite and ascending, `V` or the half-plane not proved, or overflow.
    pub(crate) fn half_angle_jet(&self, t: Ivl, radial: Vec3) -> Result<Tay<Ivl, 5>, &'static str> {
        if !bounded(t) || t.lo > t.hi {
            return Err("invalid meridian Taylor interval");
        }
        let constant = Tay::<Ivl, 5>::constant;
        let variable = Tay::of_terms(t, Ivl::from(1.0));
        let (e, f, _) = self
            .meridian_frame(radial)
            .ok_or("a meridian reference cannot be proved off the axis")?;
        let pick = |v: Vec3<Ivl>| [v.x, v.y, v.z];
        let v: Vec<Tay<Ivl, 5>> = pick(self.normal_start_box)
            .into_iter()
            .zip(pick(self.normal_rate_box))
            .map(|(a, b)| constant(a) + constant(b) * variable)
            .collect();
        let squared = v
            .iter()
            .fold(constant(Ivl::from(0.0)), |sum, &x| sum + x * x);
        if squared.at(0).lo <= 0.0 {
            return Err("meridian Taylor normal is not proved regular");
        }
        let length = tay_sqrt(&squared);
        let (mut x, mut y) = (constant(Ivl::from(0.0)), constant(Ivl::from(0.0)));
        let start = self.start_box - self.origin.map(Ivl::from);
        for (((((s, rate), normal), ex), fy), _) in [start.x, start.y, start.z]
            .into_iter()
            .zip(pick(self.tangent_box))
            .zip(v)
            .zip(pick(e))
            .zip(pick(f))
            .zip(0..3)
        {
            let component = constant(s)
                + constant(rate) * variable
                + constant(Ivl::from(self.d)) * normal / length;
            x = x + constant(ex) * component;
            y = y + constant(fy) * component;
        }
        if x.at(0).lo <= 0.0 {
            return Err("meridian Taylor interval leaves its radial half-plane");
        }
        let denominator = tay_sqrt(&(x * x + y * y)) + x;
        if denominator.at(0).lo <= 0.0 {
            return Err("meridian half-angle has no positive denominator");
        }
        let q = (constant(Ivl::from(0.0)) - y) / denominator;
        if !q.c.iter().all(|&c| bounded(c)) {
            return Err("meridian Taylor coefficients overflowed");
        }
        Ok(q)
    }

    /// Upper bounds of the surface's speed along the generator's line parameter and along the
    /// turn's angle, over `t` and every turn (the pin's `speed_upper_bounds`): triangle bounds
    /// of the rotation and its derivative about the stored axis. At `d = 0` the tangent is the
    /// line's and its normal is not needed.
    ///
    /// # Errors
    ///
    /// `V` not proved over `t`, or a bound that is not finite.
    pub(crate) fn speed_upper_bounds(&self, t: Ivl) -> Result<[f64; 2], &'static str> {
        let tangent = if self.d == 0.0 {
            self.tangent_box
        } else {
            let v = self.normal_box(t);
            let length = v.norm();
            if !length.lo.is_finite() || length.lo <= 0.0 {
                return Err("pcurve range has no regular normal enclosure");
            }
            let inverse = Ivl::from(1.0) / length;
            let normal = v * inverse;
            let dn = (self.normal_rate_box - normal * normal.dot(self.normal_rate_box)) * inverse;
            self.tangent_box + dn * Ivl::from(self.d)
        };
        let k = self.axis.map(Ivl::from);
        let q = k.dot(k);
        let q = Ivl::new(q.lo.max(0.0), q.hi);
        let rotation = Ivl::from(1.0) + q.sqrt() + Ivl::from(2.0) * q;
        let profile = (rotation * tangent.norm()).hi;
        let r = self.point_box(t) - self.origin.map(Ivl::from);
        let turn = (k.cross(r).norm()
            + (k * k.dot(r) - r).norm()
            + Ivl::from(self.rise_box.mag()) * q.sqrt())
        .hi;
        if !profile.is_finite() || !turn.is_finite() {
            return Err("pcurve derivative enclosure is not finite");
        }
        Ok([profile, turn])
    }
}

/// The pin's `screw_offset` tests (#14683), in scx's sign: `V = W x b`, the pin's `b x W`, so
/// each distance here is the pin's negated.
#[cfg(test)]
mod tests {
    use super::*;

    const LAMBDA: f64 = 2.5 / TAU;

    fn section(a: Point3, b: Point3, map: (f64, f64), d: f64) -> Option<LineSection> {
        LineSection::new((a, b), map, (Point3::ORIGIN, Vec3::Z, 2.5), d)
    }

    fn flank(d: f64) -> LineSection {
        section(
            Point3::new(8.6, 0.0, -0.3),
            Point3::new(10.0, 0.0, 0.5),
            (0.0, 1.0),
            d,
        )
        .unwrap()
    }

    fn run() -> (Budget, Stop) {
        (Budget::unlimited(), Stop::new())
    }

    /// The pin's `a_flank_moves_along_the_three_dimensional_normal`: the point is the line's
    /// moved by `d` along the screw's unit normal there, off the axial plane.
    #[test]
    fn a_flank_moves_along_the_three_dimensional_normal() {
        let (start, end) = (Point3::new(8.6, 0.0, -0.3), Point3::new(10.0, 0.0, 0.5));
        for d in [-0.1, 0.1] {
            let s = flank(d);
            for t in [0.0, 0.137, 0.5, 0.831, 1.0] {
                let p = start + (end - start) * t;
                let w = Vec3::new(-p.y, p.x, LAMBDA);
                let n = w.cross(end - start).normalized().unwrap().as_vec();
                let got = s.point(t).unwrap();
                assert!((got - p - n * d).length() < 1e-14);
                assert!(got.y.abs() > 1e-3);
                let box_ = s.point_box(Ivl::from(t));
                assert!(box_.x.lo <= got.x && got.x <= box_.x.hi);
            }
        }
    }

    /// The pin's `the_certificate_covers_interior_parameters_off_the_interpolation_net`: every
    /// chord is within its bound of the generator at parameters between its ends.
    #[test]
    fn the_certificate_covers_interior_parameters_off_the_chords() {
        let s = flank(0.1);
        let (mut b, stop) = run();
        let c = s.chords((0.0, 1.0), 1e-7, &mut b, &stop).unwrap();
        assert!(c.t.len() > 2);
        for (&[t0, t1], &[p, q]) in c.t.array_windows::<2>().zip(c.points.array_windows::<2>()) {
            let bound = s.chord_bound(Ivl::from(t0), Ivl::from(t1), p, q);
            assert!(bound <= 1e-7);
            for f in [0.113, 0.381, 0.719, 0.937] {
                let along = p + (q - p) * f;
                let exact = s.point(t0 + (t1 - t0) * f).unwrap();
                assert!((exact - along).length() <= bound);
            }
        }
    }

    /// The pin's `singular_and_noninvariant_inputs_are_refused` (the radial law part is
    /// `as_screw`'s: a screw with a law is not offset this way): a line of no length has no
    /// section, and a line on the axis has no normal anywhere, so no chord is made.
    #[test]
    fn singular_inputs_are_refused() {
        assert!(section(Point3::ORIGIN, Point3::ORIGIN, (0.0, 1.0), 0.1).is_none());
        let axial = section(Point3::ORIGIN, Point3::new(0.0, 0.0, 1.0), (0.0, 1.0), 0.1).unwrap();
        assert!(axial.point(0.5).is_none());
        let (mut b, stop) = run();
        assert!(matches!(
            axial.chords((0.0, 1.0), 1e-6, &mut b, &stop),
            Err(ScrewedError::NotRegular)
        ));
    }

    /// The pin's `a_cylindrical_section_refuses_an_inward_offset_past_its_radius` (its fold is
    /// [`super::super::regular`]'s, tested in `tests/screwed.rs`): a line along the axis at
    /// radius 2 moved 1 inward (`V` points outward here) is one chord, its ends the radius-1 line's exactly.
    #[test]
    fn a_cylindrical_section_is_one_chord() {
        let s = section(
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 5.0),
            (0.0, 1.0),
            -1.0,
        )
        .unwrap();
        let (mut b, stop) = run();
        let c = s.chords((0.0, 1.0), 1e-7, &mut b, &stop).unwrap();
        assert_eq!(
            c.points,
            [Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 5.0)]
        );
    }

    /// The pin's `a_continued_profile_keeps_its_source_coordinates`: the line on `v` in
    /// `[2, 4]`, fitted over `[1, 5]`, keeps `v` (the fit at each `v` is within the bound of the
    /// generator at that `v`), and a stored point moved by 0.01 is certified at least that far.
    #[test]
    fn a_continued_profile_keeps_its_source_coordinates() {
        let s = section(
            Point3::new(8.6, 0.0, -0.3),
            Point3::new(10.0, 0.0, 0.5),
            (2.0, 4.0),
            -0.1,
        )
        .unwrap();
        let (mut b, stop) = run();
        let (curve, bound) = s
            .fit(Extent1d::new(1.0, 5.0).unwrap(), 1e-5, &mut b, &stop)
            .unwrap();
        assert!(bound <= 1e-5);
        assert_eq!(curve.domain(), Extent1d::new(1.0, 5.0).unwrap());
        for v in [1.0, 1.371, 2.719, 3.237, 4.813, 5.0] {
            let exact = s.point((v - 2.0) / 2.0).unwrap();
            let got = Point3::from_array(curve.point(v, scx_nurbs::Approach::Above).unwrap());
            assert!((exact - got).length() <= bound, "{v}");
        }
        let mut pts = curve.points().to_vec();
        pts[0][1] += 0.01;
        let moved = NurbsCurve::new(curve.knot_vector().clone(), pts, None).unwrap();
        assert!(s.certify(&moved).unwrap() >= 0.0099);
    }
}
