// Written for solidcorex. Apache-2.0.
//! The angle between a surface's normals over a uv box and a direction, proved
//! ([`Surface::normal_angle_over`]): the pin's normal-angle interval (#23138 and its review).
//!
//! The box is cut into pieces. On each piece a cone is proved to hold every normal
//! `S_u x S_v` ([`Surface::normal_over`], a certified box `N`): its axis `a` is the middle
//! of `N`, and with `m` the least `N . a` and `P` the largest `|N x a|` over the box, every
//! normal of the piece lies within `h = atan(P / m)` of `a` when `m > 0` (the tangent of the
//! angle between a normal and `a` is `|N x a| / N . a`). A sphere's piece also has the cone
//! of the radial directions to the piece's certified 3D box ([`Surface::box_over`]): every
//! point of a ball of radius `rho` is seen from the centre within `asin(rho / |m - c|)`, a
//! cone that holds at a pole, where `S_u x S_v` vanishes. A round kind's piece also has the
//! closed-form range of its own normals ([`round_normal_range`]), as wide as they are but for
//! rounding, so a round wall along the direction reads a quarter turn, not a quarter turn and
//! [`FINE_ANGLE`]. The piece's angle interval is the
//! angle `theta` between its axis and the direction, less and plus `h`, with the rounding of
//! `theta` (`gamma_8` relative and absolute) added outward; the answer is the hull over the
//! pieces, less those the caller proves outside (a face's trim). A piece is split while it has no cone, or while its cone is wider than
//! [`FINE_ANGLE`] and its interval would widen the hull so far, [`ANGLE_SPLITS`] times at
//! most.
//!
//! Deviations from the pin: one implementation for every kind (the pin reads a ball cone
//! for the analytic kinds and a Bezier net's cone for B-splines); the sense is the caller's
//! (it negates the direction), where the pin reads it from a sampled outward normal; and a
//! whole tube or sphere is proved (`[0, pi]` and the like), where the pin's one ball over
//! the face refuses a cone a quarter turn wide.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::certified::{above, gamma};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis, SideOrigin};

use crate::error::SurfaceError;
use crate::normal_range::round_normal_range;
use crate::surface::Surface;

/// The half angle (radians) below which a piece is not split further: its cone is then
/// within this of the piece's own normals (the pin's `FINE_ANGLE`).
pub const FINE_ANGLE: f64 = 0.02;

/// The most times a piece is split (the pin's `ANGLE_SPLITS`): a piece is then `1 / 256` of
/// the box (or of its knot span) across.
pub const ANGLE_SPLITS: usize = 8;

/// The least `N . a` a cone is read from, `N` scaled to its largest magnitude in `[1, 2)`:
/// below it the bounds are near the subnormal range, where relative rounding does not hold
/// (the pin's `LEAST_ALONG`).
const LEAST_ALONG: f64 = f64::MIN_POSITIVE / f64::EPSILON;

/// The scale a net is brought into before its normals are boxed: `2^-64..2^64` holds a
/// product of two partials and its rounding far from both ends of the range.
const NET_SCALE: (f64, f64) = (5.421_010_862_427_522e-20, 1.844_674_407_370_955_2e19);

impl Surface {
    /// A proved interval `[lo, hi]` (radians, within `0..=PI`) of the angle between
    /// `direction` and the normal ([`Surface::normal`]'s sense, `S_u x S_v`) at every point
    /// of the surface over `uv` but the pieces `outside` proves hold none of the points asked
    /// about (a face's trim: a piece outside its region); for the opposite sense pass
    /// `-direction`. Built from the
    /// pieces' normal cones (module docs), so `hi - lo` is at most the true spread plus about
    /// `2 FINE_ANGLE` where the pieces were not split down to their own width.
    ///
    /// `None` for a direction of no length or not finite, a `uv` not finite, or a piece not
    /// outside, split [`ANGLE_SPLITS`] times, without a cone: a normal that vanishes there (a cone's
    /// apex, a net's collapsed edge or pole), or that `normal_over` cannot enclose (a
    /// procedural surface other than an exact net). A sphere's pole has a cone.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Exhausted`] when `budget` (one unit per piece) runs out,
    /// [`SurfaceError::Stopped`] when `stop` is set.
    pub fn normal_angle_over(
        &self,
        uv: Extent2d,
        direction: Vec3,
        outside: &mut dyn FnMut(Extent2d) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[f64; 2]>, SurfaceError> {
        let Some(d) = scaled(direction) else {
            return Ok(None);
        };
        let (lo, hi) = (uv.min(), uv.max());
        if !(lo.x.is_finite() && lo.y.is_finite() && hi.x.is_finite() && hi.y.is_finite()) {
            return Ok(None);
        }
        // a net far from unit size is scaled about the origin (exact, directions kept),
        // so that `S_u x S_v` neither underflows nor overflows
        let rescaled = match self {
            Self::Nurbs(n) => rescale(n),
            Self::Procedural(p) => p.exact_net().and_then(rescale),
            _ => None,
        };
        let surface = rescaled.as_ref().unwrap_or(self);
        let net = match surface {
            Self::Nurbs(n) => Some(&**n),
            Self::Procedural(p) => p.exact_net(),
            _ => None,
        };
        // the normal of a plane, a cylinder or a cone does not change along `v`
        let split_v = !matches!(self, Self::Plane(_) | Self::Cylinder(_) | Self::Cone(_));
        let mut stack: Vec<(Extent2d, usize)> = Vec::new();
        for x in cuts(lo.x, hi.x, net.map(|n| n.knots(ParamAxis::U))) {
            for y in cuts(lo.y, hi.y, net.map(|n| n.knots(ParamAxis::V))) {
                if let Some(r) = Extent2d::from_bounds(x[0], y[0], x[1], y[1]) {
                    stack.push((r, 0));
                }
            }
        }
        if stack.is_empty() {
            return Ok(None);
        }
        // a cone's normals all lie on one circle about its axis (the pin's
        // `ConeNormalCircle::interval`): the pieces' hull is cut down to it, and stands in for
        // a hull the pieces do not prove
        let circle = match self {
            Self::Cone(c) => cone_circle_interval(c, [lo.y, hi.y], d),
            _ => None,
        };
        let (mut lo, mut hi) = (PI, 0.0_f64);
        while let Some((r, depth)) = stack.pop() {
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            if outside(r) {
                continue;
            }
            let last = depth >= ANGLE_SPLITS;
            match surface.piece_range(r, d) {
                Some((down, up, h)) => {
                    if !(down.is_finite() && up.is_finite()) {
                        return Ok(circle);
                    }
                    // a piece that can widen neither end is not split
                    if last || h <= FINE_ANGLE || (up <= hi && down >= lo) {
                        hi = hi.max(up);
                        lo = lo.min(down);
                    } else {
                        stack.extend(splits(r, split_v).into_iter().map(|q| (q, depth + 1)));
                    }
                }
                None if last => return Ok(circle),
                None => stack.extend(splits(r, split_v).into_iter().map(|q| (q, depth + 1))),
            }
        }
        let hull = [lo.max(0.0), hi.min(PI)];
        Ok(match circle {
            // both are proved: their meet (the pin's `intersect_intervals`)
            Some([a, b]) => {
                let (lo, hi) = (hull[0].max(a), hull[1].min(b));
                (lo <= hi).then_some([lo, hi])
            }
            None => Some(hull),
        })
    }

    /// Which way every normal ([`Surface::normal`]'s sense) over `uv` faces about `direction`:
    /// `Some(true)` where each is proved within a quarter turn of it, `Some(false)` where each
    /// is proved within one of `-direction`. A piece whose cone lies on one side is not split
    /// further, so where only the side is asked this takes far fewer pieces than
    /// [`Surface::normal_angle_over`], whose cones are narrowed to [`FINE_ANGLE`] (row
    /// `PF5994`).
    ///
    /// `None` for a direction of no length or not finite, a `uv` not finite, two pieces facing
    /// two ways, or a piece split [`ANGLE_SPLITS`] times whose cone is not proved on one side
    /// (or that has none).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Exhausted`] when `budget` (one unit per piece) runs out,
    /// [`SurfaceError::Stopped`] when `stop` is set.
    pub fn normal_side_over(
        &self,
        uv: Extent2d,
        direction: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, SurfaceError> {
        let Some(d) = scaled(direction) else {
            return Ok(None);
        };
        let (lo, hi) = (uv.min(), uv.max());
        if !(lo.x.is_finite() && lo.y.is_finite() && hi.x.is_finite() && hi.y.is_finite()) {
            return Ok(None);
        }
        let rescaled = match self {
            Self::Nurbs(n) => rescale(n),
            Self::Procedural(p) => p.exact_net().and_then(rescale),
            _ => None,
        };
        let surface = rescaled.as_ref().unwrap_or(self);
        let net = match surface {
            Self::Nurbs(n) => Some(&**n),
            Self::Procedural(p) => p.exact_net(),
            _ => None,
        };
        let split_v = !matches!(self, Self::Plane(_) | Self::Cylinder(_) | Self::Cone(_));
        let mut stack: Vec<(Extent2d, usize)> = Vec::new();
        for x in cuts(lo.x, hi.x, net.map(|n| n.knots(ParamAxis::U))) {
            for y in cuts(lo.y, hi.y, net.map(|n| n.knots(ParamAxis::V))) {
                if let Some(r) = Extent2d::from_bounds(x[0], y[0], x[1], y[1]) {
                    stack.push((r, 0));
                }
            }
        }
        let mut way = None;
        while let Some((r, depth)) = stack.pop() {
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            let here = surface.piece_cone(r).and_then(|(a, h)| {
                let theta = fmath::atan2(a.cross(d).length(), a.dot(d));
                let up = theta * (1.0 + gamma(8)) + gamma(8) + h;
                let down = theta * (1.0 - gamma(8)) - gamma(8) - h;
                if up < FRAC_PI_2 {
                    Some(true)
                } else if down > FRAC_PI_2 {
                    Some(false)
                } else {
                    None
                }
            });
            match here {
                Some(w) if way.is_none_or(|x| x == w) => way = Some(w),
                Some(_) => return Ok(None),
                None if depth >= ANGLE_SPLITS => return Ok(None),
                None => stack.extend(splits(r, split_v).into_iter().map(|q| (q, depth + 1))),
            }
        }
        Ok(way)
    }

    /// Whether the normal `S_u x S_v` is proved nonzero at every point of the surface over
    /// `uv` but the pieces `outside` proves need none: the box is cut at a net's knot lines
    /// and each piece has a cone ([`Surface::normal_cone_over`]'s), a piece with none split,
    /// [`ANGLE_SPLITS`] times at most. `false` where a piece so split still has none: a normal
    /// that vanishes there (a pole, a collapsed edge, a cusp of a continued net) or that
    /// cannot be enclosed (as [`Surface::normal_angle_over`]'s `None`), and for a `uv` not
    /// finite. Unlike [`Surface::normal_angle_over`] a piece with a cone is not split
    /// further: it asks only whether the normal exists (row PF2933).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Exhausted`] when `budget` (one unit per piece) runs out,
    /// [`SurfaceError::Stopped`] when `stop` is set.
    pub fn normal_proved_over(
        &self,
        uv: Extent2d,
        outside: &mut dyn FnMut(Extent2d) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SurfaceError> {
        Ok(self
            .normal_unproved_in(uv, outside, budget, stop)?
            .is_none())
    }

    /// The first piece of [`Surface::normal_proved_over`]'s search that still has no cone
    /// after [`ANGLE_SPLITS`] splits: where the normal is not proved nonzero over `uv` (row
    /// PF3139, to name it); `None` where it is proved at every point but the pieces `outside`
    /// proves need none. A `uv` not finite is its own piece.
    ///
    /// # Errors
    ///
    /// As [`Surface::normal_proved_over`].
    pub fn normal_unproved_in(
        &self,
        uv: Extent2d,
        outside: &mut dyn FnMut(Extent2d) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent2d>, SurfaceError> {
        let (lo, hi) = (uv.min(), uv.max());
        if !(lo.x.is_finite() && lo.y.is_finite() && hi.x.is_finite() && hi.y.is_finite()) {
            return Ok(Some(uv));
        }
        let rescaled = match self {
            Self::Nurbs(n) => rescale(n),
            Self::Procedural(p) => p.exact_net().and_then(rescale),
            _ => None,
        };
        let surface = rescaled.as_ref().unwrap_or(self);
        let net = match surface {
            Self::Nurbs(n) => Some(&**n),
            Self::Procedural(p) => p.exact_net(),
            _ => None,
        };
        let split_v = !matches!(self, Self::Plane(_) | Self::Cylinder(_) | Self::Cone(_));
        let mut stack: Vec<(Extent2d, usize)> = Vec::new();
        for x in cuts(lo.x, hi.x, net.map(|n| n.knots(ParamAxis::U))) {
            for y in cuts(lo.y, hi.y, net.map(|n| n.knots(ParamAxis::V))) {
                if let Some(r) = Extent2d::from_bounds(x[0], y[0], x[1], y[1]) {
                    stack.push((r, 0));
                }
            }
        }
        while let Some((r, depth)) = stack.pop() {
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            if outside(r) || surface.piece_cone(r).is_some() {
                continue;
            }
            if depth >= ANGLE_SPLITS {
                return Ok(Some(r));
            }
            stack.extend(splits(r, split_v).into_iter().map(|q| (q, depth + 1)));
        }
        Ok(None)
    }

    /// A cone proved to hold the normal ([`Surface::normal`]'s sense) at every point over
    /// `uv`, at once, without splitting: `(axis, half angle)`, the half angle below a quarter
    /// turn with its rounding (module docs). `None` where no one cone holds them: the box
    /// holds a point with no normal (a cone's apex, a horn torus's pole) or normals a quarter
    /// turn apart. A sphere's pole line has one (the radial cone).
    #[must_use]
    pub fn normal_cone_over(&self, uv: Extent2d) -> Option<(Vec3, f64)> {
        self.piece_cone(uv)
    }

    /// The proved range of the angle between `d` and the normals over `r`, at once: its two
    /// ends, not yet held within `0..=PI`, and half its width. Its cone's, met with a round
    /// kind's own ([`round_normal_range`]).
    pub(crate) fn piece_range(&self, r: Extent2d, d: Vec3) -> Option<(f64, f64, f64)> {
        let cone = self.piece_cone(r).map(|(a, h)| {
            let theta = fmath::atan2(a.cross(d).length(), a.dot(d));
            let up = theta * (1.0 + gamma(8)) + gamma(8) + h;
            let down = theta * (1.0 - gamma(8)) - gamma(8) - h;
            (down, up, h)
        });
        match (cone, round_normal_range(self, r, d)) {
            (Some((a, b, _)), Some([lo, hi])) => Some((a.max(lo), b.min(hi), 0.5 * (hi - lo))),
            (None, Some([lo, hi])) => Some((lo, hi, 0.5 * (hi - lo))),
            (cone, None) => cone,
        }
    }

    /// The narrowest cone proved to hold the normal of every point over `r`: `(axis, half
    /// angle)`, the half angle below a quarter turn with its rounding (module docs).
    fn piece_cone(&self, r: Extent2d) -> Option<(Vec3, f64)> {
        let boxed = match self {
            // The direction of a cylinder's or a cone's normal does not change along `v` (a
            // cone's domain stops at its apex, where it vanishes), so the box on either end's
            // iso line holds every normal of the piece; the box over the whole piece mixes the
            // normal's lengths along `v` (a cone's radius) and widens its cone for nothing.
            Self::Cylinder(_) | Self::Cone(_) => {
                let (lo, hi) = (r.min(), r.max());
                [lo.y, hi.y]
                    .into_iter()
                    .filter_map(|v| Extent2d::from_bounds(lo.x, v, hi.x, v))
                    .filter_map(|q| self.normal_over(q).and_then(box_cone))
                    .min_by(|a, b| a.1.total_cmp(&b.1))
            }
            _ => self.normal_over(r).and_then(box_cone),
        };
        let radial = match self {
            Self::Sphere(s) => {
                let b = self.box_over(r)?;
                let c = s.frame().origin().to_vec();
                let m = b.mid().to_vec();
                let rho = 0.5 * b.size().length() * (1.0 + gamma(4));
                let e = gamma(16) * (m.length() + c.length());
                let v = (m - c) * s.sense().sign();
                seen_within(rho, v.length(), e).map(|h| (v, h))
            }
            _ => None,
        };
        match (boxed, radial) {
            (Some(x), Some(y)) => Some(if y.1 < x.1 { y } else { x }),
            (x, y) => x.or(y),
        }
    }
}

/// The angles between `d` and the normals `S_u x S_v` of cone `c` over `v` in `vs`, closed
/// form (the pin's `ConeNormalCircle::interval`, `solidcore-kernel` `query/face_normal_angle.rs`):
/// on one nappe every normal makes the angle `beta = pi/2 - |a|` with the axis turned toward
/// it, so from a `d` at `theta` to that axis the normals' angles run from `|theta - beta|` to
/// `pi - |pi - theta - beta|`, widened by the pin's `gamma(16) pi` for rounding. `None` where
/// `vs` reaches the apex (no one nappe, or a point with no normal) or a number is not finite.
fn cone_circle_interval(c: &crate::Cone, vs: [f64; 2], d: Vec3) -> Option<[f64; 2]> {
    let (r, k) = (c.radius().mm(), c.slope());
    let [rho0, rho1] = vs.map(|v| r + k * v);
    // the radius is affine in `v`: one strict sign at both ends keeps the box on one nappe
    if !(rho0.is_finite() && rho1.is_finite() && rho0 * rho1 > 0.0) {
        return None;
    }
    // `S_u x S_v` is `(s D - k z) cos(a) sign(rho)` ([`crate::Cone::normal`]): its part along
    // the frame's z is `-sin(a) sign(rho)`, so the normals lean toward `-z sign(a rho)`
    let a = c.half_angle();
    let toward = if (a > 0.0) == (rho0 > 0.0) { -1.0 } else { 1.0 };
    let axis = *c.frame().z() * toward;
    let theta = fmath::atan2(axis.cross(d).length(), axis.dot(d));
    let beta = FRAC_PI_2 - a.abs();
    // the pin's rounding allowance for this bound
    let roundoff = gamma(16) * PI;
    let lo = ((theta - beta).abs() - roundoff).max(0.0);
    let hi = (PI - (PI - (theta + beta)).abs() + roundoff).min(PI);
    (theta.is_finite() && beta.is_finite()).then_some([lo, hi])
}

/// The cone of the normal box `n` about its middle (module docs); `None` where it holds a
/// normal square to the middle or zero, or is not finite.
fn box_cone(n: Vec3<Ivl>) -> Option<(Vec3, f64)> {
    let top = n.x.mag().max(n.y.mag()).max(n.z.mag());
    if !(top.is_finite() && above(top, 0.0)) {
        return None;
    }
    let s = pow2_below(top)?;
    let n = n.map(|c| Ivl::new(c.lo * s, c.hi * s));
    let a = Vec3::new(n.x.mid(), n.y.mid(), n.z.mid());
    let ai = a.map(Ivl::from);
    let least = n.dot(ai).lo;
    let across = n.cross(ai).norm().hi;
    if !(least.is_finite() && across.is_finite() && above(least, LEAST_ALONG)) {
        return None;
    }
    let ratio = (Ivl::from(across) / Ivl::from(least)).hi;
    let h = fmath::atan(ratio) * (1.0 + gamma(8)) + gamma(8);
    (h.is_finite() && above(FRAC_PI_2, h)).then_some((a, h))
}

/// The angle within which every point of a ball of radius `rho` is seen from a point at the
/// distance `len` (read to `e`) of its centre, rounding included; `None` where the ball
/// reaches that point or a number is not finite (the pin's `seen_within`).
fn seen_within(rho: f64, len: f64, e: f64) -> Option<f64> {
    let (num, den) = (rho + 2.0 * e, len - e);
    if !(num.is_finite() && den.is_finite() && num >= 0.0 && den > 0.0 && num < den) {
        return None;
    }
    let half = fmath::asin(num / den) * (1.0 + gamma(8)) + gamma(8);
    (half.is_finite() && half < FRAC_PI_2).then_some(half)
}

/// `2^-e` for `x` in `[2^e, 2^(e + 1))`, a normal positive number: `x` times it is in
/// `[1, 2)`, exactly. `None` for a subnormal, zero, infinite or NaN `x`, or one whose
/// reciprocal power is not normal.
fn pow2_below(x: f64) -> Option<f64> {
    let biased = (x.to_bits() >> 52) & 0x7ff;
    (x.is_finite() && x > 0.0 && (1..=2045).contains(&biased))
        .then(|| f64::from_bits((2046 - biased) << 52))
}

/// `direction` scaled by a power of two to its largest component in `[1, 2)`; `None` for
/// one of no length or not finite.
pub(crate) fn scaled(direction: Vec3) -> Option<Vec3> {
    let top = direction
        .x
        .abs()
        .max(direction.y.abs())
        .max(direction.z.abs());
    if !(direction.x.is_finite() && direction.y.is_finite() && direction.z.is_finite()) {
        return None;
    }
    if top == 0.0 {
        return None;
    }
    // a subnormal direction is first brought up by `2^64`, exactly, and one at the top of the
    // floats, whose power's reciprocal is subnormal, down by 2 (a part this makes subnormal is
    // nothing beside the largest)
    let (d, top) = if top < f64::MIN_POSITIVE {
        let up = NET_SCALE.1;
        (direction * up, top * up)
    } else if top >= f64::MAX / 2.0 {
        (direction * 0.5, top * 0.5)
    } else {
        (direction, top)
    };
    Some(d * pow2_below(top)?)
}

/// `n` scaled about the origin by a power of two to its largest coordinate in `[1, 2)`, and a
/// rational net's weights by another to the largest in `[1, 2)` (the same surface), when
/// either is outside [`NET_SCALE`]: the same surface's normals, in direction and sense, of a
/// size whose products neither underflow nor overflow. Exact: the homogeneous net the
/// enclosures read is scaled by powers of two. `None` when no scaling is needed or the
/// scaled net is refused.
pub(crate) fn rescale(n: &NurbsSurface<3>) -> Option<Surface> {
    let largest = |xs: &mut dyn Iterator<Item = f64>| xs.fold(0.0_f64, |m, x| m.max(x.abs()));
    let top = largest(&mut n.points().points().iter().flatten().copied());
    let weight = n
        .weights()
        .map_or(1.0, |w| largest(&mut w.points().iter().copied()));
    let within = |x: f64| (NET_SCALE.0..=NET_SCALE.1).contains(&x);
    if within(top) && within(weight) {
        return None;
    }
    let (sp, sw) = (pow2_below(top)?, pow2_below(weight)?);
    let (u, v) = (
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
    );
    let sides = n.side_origins().map(|side| match side {
        SideOrigin::Point(a) => SideOrigin::Point(a.map(|x| x * sp)),
        other => other,
    });
    let scaled = match (n.weighted_points(), n.weights()) {
        (Some(wp), Some(w)) => NurbsSurface::remade_homogeneous(
            u,
            v,
            wp.map(|p| p.map(|x| x * sw * sp)),
            w.map(|x| x * sw),
            sides,
        ),
        _ => NurbsSurface::remade(u, v, n.points().map(|p| p.map(|x| x * sp)), None, sides),
    };
    scaled
        .ok()
        .map(|net| Surface::Nurbs(std::sync::Arc::new(net)))
}

/// `[lo, hi]` cut at the `breaks` strictly inside it (a net's knots), in order.
pub(crate) fn cuts(lo: f64, hi: f64, breaks: Option<&[f64]>) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    let mut at = lo;
    for &b in breaks.unwrap_or(&[]) {
        if b > at && b < hi {
            out.push([at, b]);
            at = b;
        }
    }
    out.push([at, hi]);
    out
}

/// `r` quartered, or halved across `u` when the normal does not depend on `v`.
pub(crate) fn splits(r: Extent2d, split_v: bool) -> Vec<Extent2d> {
    let (lo, hi, m) = (r.min(), r.max(), r.mid());
    let us = [[lo.x, m.x], [m.x, hi.x]];
    let vs: &[[f64; 2]] = if split_v {
        &[[lo.y, m.y], [m.y, hi.y]]
    } else {
        &[[lo.y, hi.y]]
    };
    let mut out = Vec::with_capacity(4);
    for x in us {
        for y in vs {
            if let Some(q) = Extent2d::from_bounds(x[0], y[0], x[1], y[1]) {
                out.push(q);
            }
        }
    }
    out
}

#[cfg(test)]
#[path = "normal_angle_tests.rs"]
mod tests;
