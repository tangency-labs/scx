// Written for solidcorex. Apache-2.0.
//! Two walls of one screw (no law) whose profiles are lines in planes through the axis, in
//! closed form (row PF1572, the sweep/sweep part: coils whose turns meet). Beyond the pin,
//! whose SMLib general intersector traces these pairs on its nets.
//!
//! The screw moves every point rigidly: a point at signed radius `s` along a meridian
//! direction `e` at the height `z` goes, turned by `theta`, to the signed radius `s` along
//! `e` turned by `theta`, at `z + lambda theta` (`lambda` the pitch over `tau`). A line in the
//! plane through the axis and `e` is `s(v) = s0 + s1 v`, `z(v) = z0 + z1 v`, both affine. The
//! walls may be two sweeps of one screw motion (one axis line, one pitch), each read on its
//! own net's `u`.
//!
//! The first wall at the angle `theta` and the second at `theta + delta` meet where the
//! profiles' points are at one radius on one side of the axis (`s_a = s_b`, their meridians
//! at one angle) or on opposite sides (`s_a = -s_b`, their meridians half a turn apart), at
//! one height. With `alpha` the second meridian's angle from the first's, the angles agree
//! only for `delta = -alpha + pi [opposite] + tau j` (`j` whole), and then the heights agree
//! where `z_a(v) - z_b(w) = lambda delta`: a 2 x 2 linear system in `(v, w)` for each side and
//! each `j`, with no `theta` in it. A solution inside both generators is a point whose whole
//! path lies on both walls over the turns both windows share (`theta` in the first's window
//! and `theta + delta` in the second's): the path [`scx_surface::Screw::path`] of that
//! profile point, on the first's net `u`, exactly as [`super::screw_corner`]'s square pair
//! gives the crossing of two lines square to the axis (which is this with `z1 = 0`). A
//! solution within the proof's reach of a generator's end is that end's path (a corner the
//! walls share), its pcurves taken at the end with the move in their gaps, as the square pair
//! takes it.
//!
//! **On the axis.** A profile that ends on the axis sweeps the axis itself, where no angle is
//! read: two such walls meet along the axis segment both sweep, the second at `delta =
//! (z_a - z_b) / lambda` from the first (the ends' heights), over the turns both windows share
//! (the coordinator's 12-08 ruling). Off the axis the walls part as their rays from it do, at
//! the angle `psi` (the rays' angle about the axis at that phase): where `psi` is a whole or a
//! half turn to [`MIN_SINE`] the walls leave the axis tangent and part only quadratically (by
//! about `|p - q| r^2 / |lambda|` at the radius `r`, `p`, `q` the images' slopes), a
//! [`Contact::Tangent`]; else they cross along it. Near the axis the images say nothing (any
//! angle is near at a small radius), so the proofs below are made only at radii of at least
//! a core radius `rc`, solved in closed form so that every phase's images clear the bound
//! there, and the axis curve records `rc` as how far the true section may stand from it (its
//! `near`): the zone where the walls may lie within the tolerance of each other.
//!
//! Every `j` whose `delta` falls between the windows' differences is read. A system with no
//! solution inside both generators is apart, proved on the profiles' images in `(s, h)`
//! (`h = z - lambda angle`): two points within `eps` in space have radii within `eps` and,
//! at radii of at least `r`, angles within `pi eps / (2 r)` of a whole turn apart, so their
//! images lie within `eps (2 + |lambda| pi / (2 r))` of each other for one side and one `j`;
//! segments farther apart than that are apart in space. `r` is the least radius both
//! generators can share: the larger least radius less `eps`, or `rc` when both reach the axis
//! (the images cut to radii of at least `rc`). `None` (the general way) where the screws are
//! not one motion, the profiles are not lines in planes through the axis within a thousandth
//! of `tol`, a profile crosses the axis or runs along it, two images are near parallel and
//! not proved apart, a crossing lies near a generator's end without being within the reach
//! or clear of it, a window is shared by about the slack only, or more than [`MAX_TURNS`]
//! turns are read.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::{PI, TAU};

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Definition, Procedural, Screw};

use super::screw::{MAX_TURNS, MIN_SINE};
use super::screw_corner::{OnWall, given, screwed_line, side};
use super::{Contact, Intersection, IntersectionCurve};

/// One wall's profile in its meridian plane over its generator's window: `s(v) = s[0] + s[1]
/// v`, `z(v) = z[0] + z[1] v`, `v` in `[v0, v1]`, the meridian `e`, the window's angles.
struct Image {
    s: [f64; 2],
    z: [f64; 2],
    v: [f64; 2],
    e: Vec3,
    speed: f64,
    u: [f64; 2],
    theta: [f64; 2],
}

impl Image {
    /// The image point `(s, z)` at `v`.
    fn at(&self, v: f64) -> [f64; 2] {
        [self.s[0] + self.s[1] * v, self.z[0] + self.z[1] * v]
    }

    /// The least `|s|` over the window.
    fn least_radius(&self) -> f64 {
        let [a, b] = [self.at(self.v[0])[0], self.at(self.v[1])[0]];
        if (a > 0.0) == (b > 0.0) {
            a.abs().min(b.abs())
        } else {
            0.0
        }
    }

    /// Whether the window reaches the axis (within `eps`) at an end and leaves it to one
    /// side, or stays clear of it. `None` where it crosses the axis or runs along it.
    fn reach(&self, eps: f64) -> Option<Reach> {
        let [v0, v1] = self.v;
        let (s0, s1) = (self.at(v0)[0], self.at(v1)[0]);
        let side = |s: f64| if s > 0.0 { 1.0 } else { -1.0 };
        match (s0.abs() <= eps, s1.abs() <= eps) {
            (true, false) => Some(Reach::Axis {
                v: v0,
                side: side(s1),
            }),
            (false, true) => Some(Reach::Axis {
                v: v1,
                side: side(s0),
            }),
            (false, false) if (s0 > 0.0) == (s1 > 0.0) => Some(Reach::Clear),
            _ => None,
        }
    }

    /// The image segment cut to `|s|` of at least `r`, `sigma` flipping `s` and `lift`
    /// added to `z` (the second's image on the first's): `None` where nothing is left.
    fn cut(&self, r: f64, sigma: f64, lift: f64) -> Option<[[f64; 2]; 2]> {
        let mut v = self.v;
        if r > 0.0 {
            let s = [self.at(v[0])[0], self.at(v[1])[0]];
            // Only one end can be inside `r` (the profile stays on one side).
            let foot = (r.copysign(s[0] + s[1]) - self.s[0]) / self.s[1];
            if !foot.is_finite() {
                return None;
            }
            if s[0].abs() < r {
                v[0] = foot;
            }
            if s[1].abs() < r {
                v[1] = foot;
            }
            if !(v[0] <= v[1]) {
                return None;
            }
        }
        Some(v.map(|w| {
            let [s, z] = self.at(w);
            [sigma * s, z + lift]
        }))
    }
}

/// How a profile's window stands to the axis ([`Image::reach`]).
#[derive(Clone, Copy)]
enum Reach {
    /// Farther than `eps` from it.
    Clear,
    /// Ending on it at the generator's `v`, the rest on the `side` (`1` or `-1`) of it.
    Axis { v: f64, side: f64 },
}

/// The distance between the plane segments `[p0, p1]` and `[q0, q1]`: zero where they cross,
/// else the least of the ends' distances to the other.
fn segments_apart(p: [[f64; 2]; 2], q: [[f64; 2]; 2]) -> f64 {
    let sub = |a: [f64; 2], b: [f64; 2]| [a[0] - b[0], a[1] - b[1]];
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    let to_segment = |x: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        let [x, a, b] = [x, a, b].map(Point2::from_array);
        scx_num::line::distance_to_segment_2d(x, a, b)
    };
    let (dp, dq) = (sub(p[1], p[0]), sub(q[1], q[0]));
    let den = cross(dp, dq);
    if den != 0.0 {
        let w = sub(q[0], p[0]);
        let s = cross(w, dq) / den;
        let t = cross(w, dp) / den;
        if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
            return 0.0;
        }
    }
    to_segment(p[0], q[0], q[1])
        .min(to_segment(p[1], q[0], q[1]))
        .min(to_segment(q[0], p[0], p[1]))
        .min(to_segment(q[1], p[0], p[1]))
}

/// Whether two screws are one motion: one axis line (the second's origin on the first's
/// axis to the rounding), one pitch. Their nets' `u` may differ (each wall is read on its own).
fn one_motion(ma: &Screw, mb: &Screw) -> bool {
    if ma.axis() != mb.axis() || ma.pitch() != mb.pitch() {
        return false;
    }
    let k = ma.axis().as_vec();
    let size = |p: Point3| (p - Point3::ORIGIN).length();
    let eps = 32.0 * f64::EPSILON * (size(ma.origin()) + size(mb.origin()));
    (mb.origin() - ma.origin()).cross(k).length() <= eps
}

/// The least radius `r` at which an image pair `j` apart in height `dh` at the axis, parting
/// at the rate `rate` (slope difference) off it, clears `eps (2 + |lambda| pi / r)` (the
/// bound at radius `r / 2`, so at least `r - eps` for `r` of at least `2 eps`) measured
/// square to the second's line (`slant` its `sqrt(1 + q^2)`): the positive root of
/// `rate r^2 + (dh - 2 eps slant) r - eps slant |lambda| pi`. Infinite where none.
fn clearing(dh: f64, rate: f64, eps: f64, slant: f64, lambda: f64) -> f64 {
    let (b, c) = (dh - 2.0 * eps * slant, eps * slant * lambda.abs() * PI);
    if rate > 0.0 {
        (-b + (b * b + 4.0 * rate * c).sqrt()) / (2.0 * rate)
    } else if b > 0.0 {
        c / b
    } else {
        f64::INFINITY
    }
}

/// Two walls of one screw of lines in meridian planes, `x` over `ae` and `y` over `be`
/// (module docs): the paths of their profiles' meeting points, each over the turns both
/// windows share, and the axis segment where both profiles end on the axis.
/// [`Intersection::Empty`] where nothing lies inside both and every image pair is proved
/// apart. `None` where the module's cases do not hold (the general method answers those).
// perf: a pair decided here that the check refused before is now scored along its curves:
// the 281-turn lead screw coil's last pair (its corner path) costs +5.3% instructions (PF1572).
#[allow(clippy::too_many_lines)]
pub(super) fn meridian_pair(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let ((ma, ao, ad), (mb, bo, bd)) = (screwed_line(x)?, screwed_line(y)?);
    if !(tol > 0.0) || !one_motion(ma, mb) {
        return None;
    }
    let (Definition::Sweep(sa), Definition::Sweep(sb)) = (x.definition(), y.definition()) else {
        return None;
    };
    let (o, k) = (ma.origin(), ma.axis().as_vec());
    let lambda = ma.pitch() / TAU;
    if !(lambda.abs() > 0.0) {
        return None;
    }
    let flat = |v: Vec3| v - k * v.dot(k);
    // A profile in its meridian plane, within `lean` of it over its window, on its own screw.
    let image = |m: &Screw, e: &Extent2d, r: Extent1d, po: Point3, d: Vec3| {
        let turn = m.turn();
        let (v0, v1) = (e.min().y.max(r.min()), e.max().y.min(r.max()));
        let (u0, u1) = (e.min().x.max(turn.min()), e.max().x.min(turn.max()));
        if !(v0 < v1 && u0 < u1) {
            return None;
        }
        let (fo, fd) = (flat(po - o), flat(d));
        let lead = if fd.length() * (v1 - v0) > fo.length() {
            fd
        } else {
            fo
        };
        let len = lead.length();
        if !(len > 0.0) {
            return None;
        }
        let e = lead / len;
        let across = k.cross(e);
        let lean = (fo + fd * v0)
            .dot(across)
            .abs()
            .max((fo + fd * v1).dot(across).abs());
        let im = Image {
            s: [fo.dot(e), fd.dot(e)],
            z: [(po - o).dot(k), d.dot(k)],
            v: [v0, v1],
            e,
            speed: d.length(),
            u: [u0, u1],
            theta: [m.turn_at(u0), m.turn_at(u1)],
        };
        Some((im, lean))
    };
    let (a, lean_a) = image(ma, ae, sa.range(), ao, ad)?;
    let (b, lean_b) = image(mb, be, sb.range(), bo, bd)?;
    if !(lean_a <= 1e-3 * tol && lean_b <= 1e-3 * tol) {
        return None;
    }
    let reach = |i: &Image| {
        let [p, q] = [i.at(i.v[0]), i.at(i.v[1])];
        p[0].abs().max(q[0].abs()) + p[1].abs().max(q[1].abs())
    };
    let rounding = 64.0 * f64::EPSILON * (reach(&a) + reach(&b));
    let base = lean_a + lean_b + rounding + x.bound().max(y.bound());
    if !(base <= tol) {
        return None;
    }
    let eps = tol + base;
    // The second's meridian at `alpha` from the first's.
    let alpha = scx_num::fmath::atan2(b.e.dot(k.cross(a.e)), b.e.dot(a.e));
    let (la, lb) = (
        scx_num::fmath::hypot(a.s[1], a.z[1]),
        scx_num::fmath::hypot(b.s[1], b.z[1]),
    );
    // Each phase read: `(opposite, delta)` for every `j` whose `delta` the windows' turns
    // (widened by the slack at the least radius `slow`) can hold.
    let phases = |slow: f64| -> Option<(f64, Vec<(bool, f64)>)> {
        let slack = PI * eps / (2.0 * slow) + eps / lambda.abs();
        let (dlo, dhi) = (
            b.theta[0] - a.theta[1] - slack,
            b.theta[1] - a.theta[0] + slack,
        );
        let mut out = Vec::new();
        for opposite in [false, true] {
            let phase = -alpha + if opposite { PI } else { 0.0 };
            let first = ((dlo - phase) / TAU).ceil();
            let last = ((dhi - phase) / TAU).floor();
            if !(first.is_finite() && last.is_finite() && last - first <= MAX_TURNS) {
                return None;
            }
            let mut j = first;
            while j <= last {
                out.push((opposite, phase + TAU * j));
                j += 1.0;
            }
        }
        Some((slack, out))
    };
    // The least radius two points within `eps` can share, and the axis piece where both
    // profiles end on the axis (module docs, "On the axis").
    let mut curves = Vec::new();
    let r = match (a.reach(eps)?, b.reach(eps)?) {
        (Reach::Clear, Reach::Clear) => a.least_radius().max(b.least_radius()) - eps,
        (Reach::Axis { .. }, Reach::Clear) => b.least_radius() - eps,
        (Reach::Clear, Reach::Axis { .. }) => a.least_radius() - eps,
        (Reach::Axis { v: va, side: ga }, Reach::Axis { v: wb, side: gb }) => {
            // The core radius: every phase's images (cut there) clear the bound, the
            // images' heights at the axis `dh` apart and parting at the slopes' difference.
            let (p, q) = (a.z[1] / a.s[1], b.z[1] / b.s[1]);
            let slant = scx_num::fmath::hypot(1.0, q);
            let (_, all) = phases(eps)?;
            let mut rc = 4.0 * eps;
            for &(opposite, delta) in &all {
                let sigma = if opposite { -1.0 } else { 1.0 };
                let need = if ga == sigma * gb {
                    // One side: `h_a - h_b = dh + (p - q sigma) s`, `s = ga rho`.
                    let dh = a.at(va)[1] - b.at(wb)[1] - lambda * delta;
                    let rate = (p - sigma * q) * ga;
                    if dh * rate < 0.0 {
                        // They cross at `rho = -dh / rate` (read below), clear elsewhere.
                        continue;
                    }
                    clearing(dh.abs(), rate.abs(), eps, slant, lambda)
                } else {
                    // Opposite sides: at least `2 rho` apart.
                    clearing(0.0, 2.0, eps, 1.0, lambda)
                };
                rc = rc.max(1.25 * need);
            }
            if !(rc.is_finite() && rc < 0.5 * reach(&a).min(reach(&b))) {
                return None;
            }
            // The axis segment: the second at `delta` from the first, over both windows.
            let delta = (a.at(va)[1] - b.at(wb)[1]) / lambda;
            let slack = eps / lambda.abs();
            let (th0, th1) = (
                a.theta[0].max(b.theta[0] - delta),
                a.theta[1].min(b.theta[1] - delta),
            );
            if !(th1 - th0 < -slack) {
                if !(th1 - th0 > slack) {
                    return None;
                }
                let u0 = if th0 == a.theta[0] {
                    a.u[0]
                } else {
                    ma.param_at(th0)
                };
                let u1 = if th1 == a.theta[1] {
                    a.u[1]
                } else {
                    ma.param_at(th1)
                };
                // The rays' angle about the axis at that phase.
                let ray = |i: &Image, g: f64| i.e * g;
                let (ra, rb) = (ray(&a, ga), ray(&b, gb));
                let psi = delta + scx_num::fmath::atan2(rb.dot(k.cross(ra)), rb.dot(ra));
                let tangent = scx_num::fmath::sin(psi).abs() <= MIN_SINE;
                // The profiles' own ends (within `eps` of the axis): the path is the
                // first's net row there, and `given` holds the second's apart.
                let (at_a, at_b) = (ao + ad * va, bo + bd * wb);
                curves.push(piece(
                    [ma, mb],
                    [x, y],
                    [(&a, at_a, va), (&b, at_b, wb)],
                    [u0, u1],
                    delta,
                    tangent,
                    Length::from_mm(rc),
                    [tol, rounding],
                )?);
            }
            rc - eps
        }
    };
    if !(r > 0.0) {
        return None;
    }
    let core = if r > a.least_radius().max(b.least_radius()) - eps {
        r + eps
    } else {
        0.0
    };
    let apart = eps * (2.0 + lambda.abs() * PI / (2.0 * r));
    let (slack, all) = phases(r)?;
    let pa = a.cut(core, 1.0, 0.0)?;
    for (opposite, delta) in all {
        let sigma = if opposite { -1.0 } else { 1.0 };
        // The second's image on the first's: `(sigma s_b, z_b + lambda delta)`.
        let pb = b.cut(core, sigma, lambda * delta)?;
        // `s_a(v) = sigma s_b(w)`, `z_a(v) = z_b(w) + lambda delta`.
        let (m11, m12, m21, m22) = (a.s[1], -sigma * b.s[1], a.z[1], -b.z[1]);
        let (r1, r2) = (sigma * b.s[0] - a.s[0], b.z[0] + lambda * delta - a.z[0]);
        let det = m11 * m22 - m12 * m21;
        let sine = det.abs() / (la * lb);
        if !(sine > MIN_SINE) {
            if segments_apart(pa, pb) > apart {
                continue;
            }
            return None;
        }
        let v = (r1 * m22 - m12 * r2) / det;
        let w = (m11 * r2 - r1 * m21) / det;
        // A crossing inside the core is the axis piece's (its `near` holds it).
        if core > 0.0 && a.at(v)[0].abs() < core {
            continue;
        }
        // A crossing within `apart` (in the image) of a generator's end is that end's path.
        let (ta, tb) = (apart / la, apart / lb);
        let inside_a = v >= a.v[0] - ta && v <= a.v[1] + ta;
        let inside_b = w >= b.v[0] - tb && w <= b.v[1] + tb;
        if !(inside_a && inside_b) {
            // The lines cross outside a generator: apart where the segments are.
            if segments_apart(pa, pb) > apart {
                continue;
            }
            return None;
        }
        // The turns both windows share: the first at `theta`, the second at
        // `theta + delta`; a window shared by less than the slack is not decided.
        let (th0, th1) = (
            a.theta[0].max(b.theta[0] - delta),
            a.theta[1].min(b.theta[1] - delta),
        );
        if th1 - th0 < -slack {
            continue;
        }
        if !(th1 - th0 > slack) {
            return None;
        }
        let u0 = if th0 == a.theta[0] {
            a.u[0]
        } else {
            ma.param_at(th0)
        };
        let u1 = if th1 == a.theta[1] {
            a.u[1]
        } else {
            ma.param_at(th1)
        };
        curves.push(piece(
            [ma, mb],
            [x, y],
            [(&a, ao + ad * v, v), (&b, bo + bd * w, w)],
            [u0, u1],
            delta,
            false,
            Length::ZERO,
            [tol, rounding],
        )?);
    }
    if curves.is_empty() {
        return Some(Intersection::Empty);
    }
    Some(Intersection::Pieces {
        curves,
        points: Vec::new(),
    })
}

/// The path of the first's profile point `at` (generator parameter `v`, the second's `w`)
/// over the first's net `u` in `[u0, u1]`, the second at `delta` from the first: read along
/// `n_first x n_second` (forward where a tangent contact gives no direction), with both
/// pcurves ([`given`]). `None` where the direction is not decided or a pcurve is not given.
#[allow(clippy::too_many_arguments)]
fn piece(
    [ma, mb]: [&Screw; 2],
    [x, y]: [&Procedural; 2],
    [(a, at_a, v), (b, at_b, w)]: [(&Image, Point3, f64); 2],
    [u0, u1]: [f64; 2],
    delta: f64,
    tangent: bool,
    near: Length,
    [tol, rounding]: [f64; 2],
) -> Option<IntersectionCurve> {
    if !(u0 < u1) {
        return None;
    }
    let path = ma.path(at_a).ok()?;
    let forward = if tangent {
        1.0
    } else {
        let (o, k) = (ma.origin(), ma.axis().as_vec());
        let lambda = ma.pitch() / TAU;
        let mid = 0.5 * (u0 + u1);
        let at = Point3::from_array(path.point(mid, Approach::Above).ok()?);
        let off = at - o;
        let tangent = k.cross(off - k * off.dot(k)) + k * lambda;
        let vc = v.clamp(a.v[0], a.v[1]);
        let na = x
            .normal(
                Point2::new(mid, vc),
                [Approach::Above, side(v, a.v[0], a.v[1])],
            )?
            .as_vec();
        let mid_b = mb.param_at(ma.turn_at(mid) + delta);
        let wc = w.clamp(b.v[0], b.v[1]);
        let nb = y
            .normal(
                Point2::new(mid_b, wc),
                [Approach::Above, side(w, b.v[0], b.v[1])],
            )?
            .as_vec();
        tangent.dot(na.cross(nb))
    };
    if !(forward.abs() > 0.0) {
        return None;
    }
    let (curve, span) = if forward > 0.0 {
        (path, Extent1d::new(u0, u1)?)
    } else {
        (path.reversed(), Extent1d::new(-u1, -u0)?)
    };
    let [on_x, on_y] = given(
        [ma, mb],
        &OnWall {
            wall: x,
            at: at_a,
            v,
            speed: a.speed,
        },
        &OnWall {
            wall: y,
            at: at_b,
            v: w,
            speed: b.speed,
        },
        forward > 0.0,
        span,
        tol,
        rounding,
    )?;
    let contact = if tangent {
        Contact::Tangent
    } else {
        Contact::Transversal
    };
    Some(IntersectionCurve {
        near,
        pcurves: [Some(on_x), Some(on_y)],
        ..IntersectionCurve::new(Curve::Nurbs(curve.into()), span, contact)
    })
}
