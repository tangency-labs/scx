// Written for solidcorex. Apache-2.0.
//! Row `PF1982`: two cones of one quadratic form joined across a sharp side edge.
//!
//! Two links joined across a sharp side edge share one section ([`crate::trace`]'s cut
//! of the second link at the first one's plane, row `PF1613`). For two equal chamfers on
//! cylinder walls of a plane (a plate whose outline turns `k` at `v` between arcs), each
//! chamfer is a cone, and the first's section, a ruling of its cone, is a chord of the
//! second cone that misses it by about `d k / 8` (`d` the chamfer's distance). The pin
//! builds a tolerant edge there; scx builds the exact one instead (ruled 12-07).
//!
//! **The common curve.** A cone about the unit axis `z` (its axes' `Z = s z`, `s` the
//! sense) of radius `r` at height 0 and slope `k` is `G(p) = |q|^2 - h^2 - (r + k h)^2 = 0`
//! for `q = p - o` and `h = q . Z`. Its quadratic part `|x|^2 - (1 + k^2) (x . z)^2` does
//! not see the sense. Two cones whose axes are parallel and whose slopes are equal up to
//! sign have the same quadratic part, so `G_A - G_B` is affine: both cones meet on the
//! plane `G_A - G_B = 0` ([`common_plane`]), and their common curve is that plane's section
//! of either cone, a conic. Both chamfers end on it: each rail where it crosses the plane
//! (the wall rails at `v - d z`, the top rails at their crossing on the bisector), and the
//! shared edge is the conic between them ([`conic_between`]), exact on both cones.
//!
//! **Which pairs.** The quadratic parts are compared at the joint: over a ball of radius
//! `reach` about it, the parts differ by at most `|dM| reach^2` (`dM` the difference of
//! their matrices, Frobenius norm), which puts the plane's points at most that over the
//! second cone's gradient (`2 R sqrt(1 + k^2)` at radius `R`) from it. The plane is taken
//! only where that is within the resolution; otherwise the run keeps the first link's
//! section (row `PF1613`). The built edge is checked anyway: its pcurve on each cone is the
//! curve through the cone's chart, which [`scx_surface::pcurve_of`] lifts within the
//! resolution or refuses.

use core::cmp::Ordering;

use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Cone;

/// A cone's implicit form read about a point `c`: `G(c + x) = value + grad . x + x^T M x`
/// with `M = I - (1 + k^2) z z^T`.
struct About {
    value: f64,
    grad: Vec3,
    /// The axis (the frame's `z`; the sense does not enter `M`).
    z: Vec3,
    /// `1 + k^2`.
    lift: f64,
    /// The cone's radius at `c`'s height, `r + k h`.
    radius: f64,
}

/// `cone`'s implicit form about `c` ([`About`]).
fn about(cone: &Cone, c: Point3) -> About {
    let f = cone.frame();
    let z = Vec3::from(f.z());
    let axis = z * cone.sense().sign();
    let k = cone.slope();
    let q = c - f.origin();
    let h = q.dot(axis);
    let radius = cone.radius().mm() + k * h;
    let flat = q - axis * h;
    let rho = flat.length();
    About {
        // `rho^2 - R^2` as a product, so a point near the cone reads its small value
        value: (rho - radius) * (rho + radius),
        grad: (flat - axis * (k * radius)) * 2.0,
        z,
        lift: 1.0 + k * k,
        radius,
    }
}

/// The Frobenius norm of `a z_a z_a^T - b z_b z_b^T`.
fn spread(a: f64, za: Vec3, b: f64, zb: Vec3) -> f64 {
    let (ua, ub) = ([za.x, za.y, za.z], [zb.x, zb.y, zb.z]);
    let mut sum = 0.0;
    for (&ai, &bi) in ua.iter().zip(&ub) {
        for (&aj, &bj) in ua.iter().zip(&ub) {
            let d = a * ai * aj - b * bi * bj;
            sum += d * d;
        }
    }
    sum.sqrt()
}

/// The plane two cones of one quadratic form meet on, as a frame (its `z` the plane's
/// normal, its origin the plane's point nearest `c`), where over the ball of radius `reach`
/// about `c` their quadratic parts put that plane's points within `res.approx()` of the
/// second cone (module docs). `None` for cones of different forms, for one cone twice (no
/// plane: the difference is constant), or where `b`'s radius may vanish inside the ball.
#[must_use]
fn common_plane(a: &Cone, b: &Cone, c: Point3, reach: f64, res: Resolution) -> Option<Frame> {
    let (fa, fb) = (about(a, c), about(b, c));
    let least = fb.radius.abs() - reach * (1.0 + b.slope().abs());
    if !(reach.is_finite() && reach > 0.0 && least > 0.0) {
        return None;
    }
    let off = spread(fa.lift, fa.z, fb.lift, fb.z) * reach * reach;
    let bound = res.approx().mm() * 2.0 * least * fb.lift.sqrt();
    if !matches!(
        off.partial_cmp(&bound),
        Some(Ordering::Less | Ordering::Equal)
    ) {
        return None;
    }
    let n = fa.grad - fb.grad;
    let nn = n.dot(n);
    if !(nn > 0.0 && nn.is_finite()) {
        return None;
    }
    let origin = c - n * ((fa.value - fb.value) / nn);
    let hint = if n.x.abs() <= n.y.abs() && n.x.abs() <= n.z.abs() {
        Vec3::X
    } else if n.y.abs() <= n.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    Frame::new(origin, n, n.cross(hint))
}

/// Two cones of one form that meet on a plane near a joint ([`meet`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Meet {
    /// The plane ([`common_plane`]).
    pub(crate) frame: Frame,
    /// The cone the conic is made on, exactly.
    on: Cone,
    /// The cone held to the plane, within the approximation tolerance over the ball.
    other: Cone,
    /// The ball: its centre and radius.
    ball: (Point3, f64),
}

/// The ball about the two rails' ends of both links at a joint: its centre their mean, its radius
/// to the furthest. The same to the bit whichever link comes first (the sums take each rail's two
/// ends together).
#[must_use]
pub(crate) fn ball([a, b]: [[Point3; 2]; 2]) -> (Point3, f64) {
    let c = a[0].midpoint(b[0]).midpoint(a[1].midpoint(b[1]));
    let far = |ends: [Point3; 2]| (ends[0] - c).length().max((ends[1] - c).length());
    (c, far(a).max(far(b)))
}

/// Where the cones `a` and `b` meet on a plane over the ball `ball` ([`common_plane`]). The
/// one held to the plane, by its least radius in the ball, is the wider at the ball's centre, and of
/// two as wide the one of the lesser slope, then the one further along in its place and axis: a rule
/// of the cones alone, so the answer is the same to the bit whichever comes first (row `PF12270`:
/// the narrow one's radius may vanish in a ball the wide one's stands clear of).
#[must_use]
pub(crate) fn meet(
    [a, b]: [&Cone; 2],
    ball @ (c, reach): (Point3, f64),
    res: Resolution,
) -> Option<Meet> {
    let key = |k: &Cone| {
        let (o, z) = (k.frame().origin(), Vec3::from(k.frame().z()));
        let wide = about(k, c).radius.abs();
        [wide, -k.slope().abs(), o.x, o.y, o.z, z.x, z.y, z.z]
    };
    let further = key(a)
        .iter()
        .zip(&key(b))
        .map(|(x, y)| x.total_cmp(y))
        .find(|o| o.is_ne());
    let (on, other) = if further == Some(Ordering::Greater) {
        (*b, *a)
    } else {
        (*a, *b)
    };
    let frame = common_plane(&on, &other, c, reach, res)?;
    Some(Meet {
        frame,
        on,
        other,
        ball,
    })
}

impl Meet {
    /// The common conic between `ends` ([`conic_between`]). It lies in the hull of its control
    /// points (its weights are positive), so where they stand in the ball the plane was held over,
    /// so does the conic. Where one stands further out the bound is asked again over the ball that
    /// holds them, and there is no conic where it fails there.
    #[must_use]
    pub(crate) fn conic(&self, ends: [Point3; 2], fine: f64, res: Resolution) -> Option<Conic> {
        let conic = conic_between(&self.on, &self.frame, ends, fine)?;
        let (c, reach) = self.ball;
        let far = conic
            .points
            .iter()
            .fold(0.0_f64, |m, &p| m.max((p - c).length()));
        let held = far <= reach || common_plane(&self.on, &self.other, c, far, res).is_some();
        held.then_some(conic)
    }
}

/// The arc of `cone`'s section by the plane `frame` from `ends[0]` to `ends[1]` (both on
/// the section), as one rational quadratic Bezier piece over `[0, 1]`: its middle point
/// where the section's tangents at the ends meet, its weight from the section's point on
/// the line from the chord's middle to that point (the shoulder, at parameter one half).
///
/// The tangents are the plane's normal crossed with the cone's gradient. The plane stands
/// close to tangent to both cones along the joint (their rulings there nearly agree), so
/// the arc is all but straight (its slopes off the chord about `1e-7` at `k` 0.02 degrees),
/// and the tangents' meeting is read in the chord's frame: each tangent's slope off the
/// chord, the meeting point at `x1 = -m2 L / (m0 - m2)` along it, `m0 x1` across, whose
/// rounding moves it along the chord, not off it. The shoulder is the root of the cone's
/// form along the line from the chord's middle to that point, a quadratic. Where the slopes
/// do not put the meeting point over the chord, or the form has no root on that line, the
/// arc's turn is below the rounding of the cone's form at its points and the chord is the
/// arc (the middle point the chord's, weight 1): the caller's pcurve lifts it onto both
/// cones within the resolution or refuses it. So too where the meeting point stands within
/// `fine` of the chord, which bounds the arc's own distance from it: there the shoulder's
/// root is the rounding of a form all but flat along that line. `None` for ends that are one point or a
/// tangent with no direction.
#[must_use]
fn conic_between(cone: &Cone, frame: &Frame, [p0, p2]: [Point3; 2], fine: f64) -> Option<Conic> {
    let n = Vec3::from(frame.z());
    let chord = p2 - p0;
    let l = chord.length();
    let u = *chord.normalized()?;
    let e = *n.cross(u).normalized()?;
    let slope = |p: Point3| {
        let t = n.cross(about(cone, p).grad);
        let along = t.dot(u);
        (along != 0.0).then(|| t.dot(e) / along)
    };
    let (m0, m2) = (slope(p0)?, slope(p2)?);
    let m = p0.midpoint(p2);
    let x1 = -m2 * l / (m0 - m2);
    // a meeting point within `fine` of the chord puts the whole arc there: the chord
    let meet = (x1 > 0.0 && x1 < l && (m0 * x1).abs() > fine).then(|| p0 + u * x1 + e * (m0 * x1));
    let (p1, weight) = match meet.and_then(|p1| shoulder(cone, m, p1 - m).map(|s| (p1, s))) {
        Some((p1, s)) => (p1, s / (1.0 - s)),
        None => (m, 1.0),
    };
    Some(Conic {
        points: [p0, p1, p2],
        weight,
    })
}

/// A rational quadratic Bezier arc ([`conic_between`]): its control points and its middle
/// weight (the end weights 1). Made once per joint and kept by both links' runs
/// ([`crate::trace::Run::cones_meet`]), so the two faces' pcurves lift one curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Conic {
    points: [Point3; 3],
    weight: f64,
}

impl Conic {
    /// The arc over `[0, 1]`, run from the end nearer `from`.
    #[must_use]
    pub(crate) fn curve(&self, from: Point3) -> Option<NurbsCurve<3>> {
        let [p0, p1, p2] = self.points;
        let ps = if (p2 - from).length() < (p0 - from).length() {
            [p2, p1, p0]
        } else {
            [p0, p1, p2]
        };
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?;
        let xyz = |p: Point3| [p.x, p.y, p.z];
        NurbsCurve::new(
            knots,
            ps.map(xyz).to_vec(),
            Some(vec![1.0, self.weight, 1.0]),
        )
        .ok()
    }
}

/// The root in `(0, 1)` of `cone`'s form along `m + s d` (a quadratic in `s`, its constant
/// term the form at `m` as a product, so a point near the cone reads its small value), the
/// one nearest one half where there are two; `None` where it has none there.
fn shoulder(cone: &Cone, m: Point3, d: Vec3) -> Option<f64> {
    let f = cone.frame();
    let axis = Vec3::from(f.z()) * cone.sense().sign();
    let k = cone.slope();
    let q = m - f.origin();
    let h = q.dot(axis);
    let radius = cone.radius().mm() + k * h;
    let flat = q - axis * h;
    let rho = flat.length();
    let dz = d.dot(axis);
    let dflat = d - axis * dz;
    let c0 = (rho - radius) * (rho + radius);
    let c1 = 2.0 * (flat.dot(dflat) - k * radius * dz);
    let c2 = dflat.dot(dflat) - k * k * dz * dz;
    let roots = if c2 == 0.0 {
        [-c0 / c1, f64::NAN]
    } else {
        let disc = c1 * c1 - 4.0 * c0 * c2;
        if disc.is_nan() || disc < 0.0 {
            return None;
        }
        let w = -0.5 * (c1 + c1.signum() * disc.sqrt());
        [w / c2, c0 / w]
    };
    roots
        .into_iter()
        .filter(|s| *s > 0.0 && *s < 1.0)
        .reduce(|x, y| {
            if (x - 0.5).abs() <= (y - 0.5).abs() {
                x
            } else {
                y
            }
        })
}

#[cfg(test)]
mod tests;
