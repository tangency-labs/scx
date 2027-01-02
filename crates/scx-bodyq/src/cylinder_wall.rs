// Written for solidcorex. Apache-2.0.
//! The frame a profile wraps onto a cylindrical wall in, from a plane tangent to the wall
//! (research 74 §34, BW11).
//!
//! The wall's own normal points away from its axis outside (a convex wall) and towards it in a
//! bore. The wrapped profile's x then runs so that x, then the axis, turn about that normal:
//! the same handedness of a loop on either wall.
//!
//! | pin (`surface::cylinder_wall`) | here |
//! |---|---|
//! | `|n . axis| > 1e-8` leaves the plane "not parallel" | the plane is parallel to the axis when it leaves the axis within coincidence over the reach ([`Near`]) |
//! | touching within `10 tol` | within coincidence (the caller's `tol` was already the coincidence; the 10 is dropped) |
//! | `Option<WallFrame>` | [`Wrap`]: the two ways of not touching are named |
//! | arrays of `f64` | vectors, and the radius a length |
//! | `height_along`, `angle_about` | [`height_along`], [`angle_about`] |
//! | `line_along_axis`: `1e-7 (1 + len) + tol` | [`line_along_axis`]: the line's far end within coincidence of the axis's line through its near end |
//! | `circle_round_axis`: radius and centre to `1e-7 (1 + r)`, plane to `1e-9` | [`circle_round_axis`]: radius and centre within coincidence, the plane's tilt within coincidence over the radius |
//! | `ellipse_on_wall`: the map's off-rotation to `1e-6 r^2`, the centre to `1e-7 (1 + r)` | [`ellipse_on_wall`]: the ellipse's projection along the axis within coincidence of the wall's circle (its singular values), the centre within coincidence of the axis; a [`Wave`] |
//! | `wave_bounds`: at most eight extremes, any phase for a radius not above zero | [`Wave::bounds`]: every extreme in the span (a whole turn or more holds both); a wave has a radius above zero |
//!
//! The rest of PF114's wall reading (the pin's emboss wall outline) is the emboss's
//! (`scx_plastic::emboss`): these are the geometric tests it is made of.

use scx_curve::{Circle, Ellipse};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::BodyqError;
use crate::reach::{Near, positive, unit3};

/// The directions at the line where a plane touches a cylindrical wall.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallFrame {
    /// From the axis to the line of contact (unit).
    pub radial: Vec3,
    /// The direction a profile's x runs in on the wall (unit): the axis crossed with `radial`
    /// outside, `radial` crossed with the axis in a bore.
    pub tangent: Vec3,
}

/// Whether, and where, a plane touches a cylindrical wall.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Wrap {
    /// It touches along a line, and this is the wall's frame there.
    Frame(WallFrame),
    /// The plane is not parallel to the axis over the reach.
    NotParallel,
    /// The plane is parallel but not within coincidence of the wall (the wrong side of an
    /// outside wall, or clear of it).
    NotTouching,
}

/// The frame of the plane with `normal`, through the point `w` (the vector from a point of the
/// axis, direction `axis`, to a point of the plane), on the wall of radius `radius`. An
/// exterior wall (`convex`) needs the normal pointing away from the axis; a bore takes either
/// side. `near`'s reach is the wall's length along the axis.
///
/// # Errors
///
/// Refused for a vector that is not finite, a normal or axis of no length, or a radius not
/// above zero.
pub fn wall_frame(
    normal: Vec3,
    w: Vec3,
    axis: Vec3,
    radius: Length,
    convex: bool,
    near: &Near,
) -> Result<Wrap, BodyqError> {
    let (n, k) = (unit3(normal)?, unit3(axis)?);
    if !w.is_finite() {
        return Err(BodyqError::Refused(crate::error::BodyqRefusal::NotFinite));
    }
    let r = positive(radius)?;
    if !near.within(n.dot(k) * near.reach().mm()) {
        return Ok(Wrap::NotParallel);
    }
    let s = w.dot(n);
    let radial = if convex {
        if !near.within(s - r) {
            return Ok(Wrap::NotTouching);
        }
        n
    } else {
        if !near.within(s.abs() - r) {
            return Ok(Wrap::NotTouching);
        }
        if s < 0.0 { -n } else { n }
    };
    let radial = unit3(radial)?;
    let tangent = if convex {
        k.cross(radial)
    } else {
        radial.cross(k)
    };
    Ok(Wrap::Frame(WallFrame { radial, tangent }))
}

/// The height of `p` above the point `o` along the unit direction `axis`.
#[must_use]
pub fn height_along(p: Point3, o: Point3, axis: Vec3) -> f64 {
    (p - o).dot(axis)
}

/// The angle of `p` about the axis through `o` (unit direction `axis`), from `radial` towards
/// `tangent`, in `(-pi, pi]`; 0 for a point on the axis. The signs of zeros make no difference to
/// it ([`Vec2::angle`]).
#[must_use]
pub fn angle_about(p: Point3, o: Point3, axis: Vec3, radial: Vec3, tangent: Vec3) -> f64 {
    let w = p - o;
    let w = w - axis * w.dot(axis);
    Vec2::new(w.dot(radial), w.dot(tangent)).angle()
}

/// Whether the line from `a` to `b` runs along `axis`: `b` within coincidence of the line
/// through `a` along the axis.
///
/// # Errors
///
/// Refused for an axis of no length or not finite, or a point not finite.
pub fn line_along_axis(a: Point3, b: Point3, axis: Vec3, near: &Near) -> Result<bool, BodyqError> {
    let k = unit3(axis)?;
    let d = crate::reach::finite_point(b)? - crate::reach::finite_point(a)?;
    Ok(near.within(d.cross(k).length()))
}

/// Whether `circle` is a circle of the wall of radius `r` round the axis through `o`
/// (direction `axis`): its radius and centre within coincidence of the wall's, and its plane
/// square to the axis within coincidence over the radius.
#[must_use]
pub fn circle_round_axis(circle: &Circle, o: Point3, axis: Vec3, r: Length, near: &Near) -> bool {
    let (Ok(k), Ok(r)) = (unit3(axis), positive(r)) else {
        return false;
    };
    let f = circle.frame();
    let c = f.origin() - o;
    let off = c - k * c.dot(k);
    near.within(circle.radius().mm() - r)
        && near.within(Vec3::from(f.z()).cross(k).length() * r)
        && near.within(off.length())
}

/// The cosine a plane's cut across a cylindrical wall unrolls to: the height along the axis
/// `zc + p cos(x / r) + q sin(x / r)` at arc length `x` round the wall of radius `r`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Wave {
    /// The wall's radius (above zero).
    pub r: f64,
    /// The height of the cut's centre.
    pub zc: f64,
    /// The cosine's part.
    pub p: f64,
    /// The sine's part.
    pub q: f64,
}

impl Wave {
    /// The height at arc length `x`.
    #[must_use]
    pub fn height(&self, x: f64) -> f64 {
        let (s, c) = fmath::sin_cos(x / self.r);
        self.zc + self.p * c + self.q * s
    }

    /// The box `[x_low, x_high, y_low, y_high]` round the wave between `xa` and `xb` (either
    /// order): its heights at the ends and at every extreme in between, where its derivative
    /// is zero (a whole turn or more holds both extremes).
    #[must_use]
    pub fn bounds(&self, xa: f64, xb: f64) -> [f64; 4] {
        let (lo, hi) = (xa.min(xb), xa.max(xb));
        let (ya, yb) = (self.height(lo), self.height(hi));
        let (mut zl, mut zh) = (ya.min(yb), ya.max(yb));
        let amp = fmath::hypot(self.p, self.q);
        if hi - lo >= core::f64::consts::TAU * self.r {
            return [lo, hi, zl.min(self.zc - amp), zh.max(self.zc + amp)];
        }
        // The extremes are at `x / r = peak + k pi`, a crest for even `k`; less than a turn
        // holds at most three.
        let peak = fmath::atan2(self.q, self.p);
        let pi = core::f64::consts::PI;
        let mut k = ((lo / self.r - peak) / pi).ceil();
        while peak + k * pi <= hi / self.r {
            let z = if k.rem_euclid(2.0) < 0.5 {
                self.zc + amp
            } else {
                self.zc - amp
            };
            zl = zl.min(z);
            zh = zh.max(z);
            k += 1.0;
        }
        [lo, hi, zl, zh]
    }
}

/// The cosine that `ellipse` unrolls to on the wall of radius `r` round the axis through `o`
/// (direction `axis`), arc length measured from `radial` towards `tangent`. Such an ellipse
/// projects along the axis onto the wall's circle, so its parameter is
/// `cos t = (a xr cos phi + a xt sin phi) / r`, `sin t = (b yr cos phi + b yt sin phi) / r` (x, y
/// the ellipse's axes in the wall's `radial`, `tangent` directions, `phi` the angle round the
/// wall) and its height `zc + a xz cos t + b yz sin t` follows. `None` unless the centre is
/// within coincidence of the axis and the projection within coincidence of the circle: the
/// map `(cos t, sin t) -> ` the projected point has both singular values within coincidence
/// of `r`.
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn ellipse_on_wall(
    ellipse: &Ellipse,
    o: Point3,
    axis: Vec3,
    radial: Vec3,
    tangent: Vec3,
    r: Length,
    near: &Near,
) -> Option<Wave> {
    let (k, r) = (unit3(axis).ok()?, positive(r).ok()?);
    let f = ellipse.frame();
    let c = f.origin() - o;
    let zc = c.dot(k);
    if !near.within((c - k * zc).length()) {
        return None;
    }
    let (a, b) = (ellipse.semi_x().mm(), ellipse.semi_y().mm());
    let y = match ellipse.sense() {
        Sense::Forward => Vec3::from(f.y()),
        Sense::Reversed => -Vec3::from(f.y()),
    };
    let parts = |v: Vec3| (v.dot(radial), v.dot(tangent), v.dot(k));
    let ((xr, xt, xz), (yr, yt, yz)) = (parts(Vec3::from(f.x())), parts(y));
    let (m00, m01, m10, m11) = (a * xr, b * yr, a * xt, b * yt);
    // The singular values of the 2 x 2 map: half the sum and difference of the hypotenuses
    // of its rotation and reflection parts.
    let e = fmath::hypot(m00 + m11, m10 - m01);
    let h = fmath::hypot(m00 - m11, m10 + m01);
    let (s1, s2) = (0.5 * (e + h), 0.5 * (e - h).abs());
    if !(near.within(s1 - r) && near.within(s2 - r)) {
        return None;
    }
    Some(Wave {
        r,
        zc,
        p: (a * a * xz * xr + b * b * yz * yr) / r,
        q: (a * a * xz * xt + b * b * yz * yt) / r,
    })
}
