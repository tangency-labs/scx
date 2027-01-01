// Written for solidcorex. Apache-2.0.
//! Two coplanar circles' arcs run along each other, decided in closed form: the pin's
//! coplanar-circle certificate (`CoplanarCircles::arcs_within` and its `curve_runs_along`
//! loop, `solidcore::intersect::curve_class::p3`, its #18065), ported for scx's exact
//! circles.
//!
//! The pin proves the NURBs its circles evaluate: each point within a radial band about its
//! circle (`CircleNurbSegments::radial_deviation`) and inside its piece's control hull. An
//! scx circle is the circle itself, so the band is empty (`in = out = 0`) and a piece's
//! hull is the arc's own: its end points and, for each stretch of at most a quarter turn,
//! the meeting point of the tangents at the stretch's ends, each enclosed in intervals
//! ([`arc_hull`]). The rest is the pin's, step for step ([`CoplanarCircles::arcs_within`]).

use core::cmp::Ordering;
use core::f64::consts::{FRAC_PI_2, PI};

use scx_curve::{Circle, Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig as _;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::wrap_angle;

/// The most pieces the pin's loop halves a run into before it gives up (its
/// `RUN_ALONG_PIECES`).
const RUN_ALONG_PIECES: usize = 1024;

/// The unit roundoff `2^-53` (the pin's `ROUNDOFF`).
const ROUNDOFF: f64 = f64::EPSILON / 2.0;

/// The bound the pin's measured angles are within (its `ATAN2_ERR`, `64 u`); scx's
/// [`fmath::atan2`] is correctly rounded, well inside it.
const ATAN2_ERR: f64 = 64.0 * ROUNDOFF;

/// The double nearest `√3`, below it (the pin's `SQRT_3`).
const SQRT_3: f64 = 1.732_050_807_568_877_2;

/// Whether the arc of the circle `a` over `[t0, t1]` runs along the stretch of `edge` (the
/// circle `b`) between `s0` and `s1` within `tol`: the pin's `curve_runs_along` with the
/// coplanar-circle certificate alone. A piece not decided by
/// [`CoplanarCircles::arcs_within`] is halved, its middle dropped on the edge's stretch, up
/// to [`RUN_ALONG_PIECES`]. `false` proves nothing: the circles not in one plane, a drop
/// outside its stretch, or the pieces used up.
///
/// # Errors
///
/// The drops' ([`Curve::invert_within`]), and [`CurveError::Stopped`] between pieces.
#[expect(clippy::too_many_arguments, reason = "the pin's loop's inputs")]
pub(crate) fn arcs_run_along(
    a: &Circle,
    [t0, t1]: [f64; 2],
    b: &Circle,
    edge: &Curve,
    [s0, s1]: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    let Some(pair) = CoplanarCircles::prepare(a, b, tol) else {
        return Ok(false);
    };
    let mut pending = vec![(t0, t1, s0, s1)];
    let mut bounded = 0_usize;
    while let Some((t0, t1, s0, s1)) = pending.pop() {
        stop.check()?;
        if pair.arcs_within(a, [t0, t1], b, [s0, s1], tol) {
            continue;
        }
        bounded += 1;
        let tm = 0.5 * (t0 + t1);
        if bounded > RUN_ALONG_PIECES || !(t0 < tm && tm < t1) {
            return Ok(false);
        }
        let (lo, hi) = (s0.min(s1), s0.max(s1));
        let Some(stretch) = Extent1d::new(lo, hi) else {
            return Ok(false);
        };
        let sm = edge
            .invert_within(a.point(tm), Some(&stretch), budget, stop)?
            .foot()
            .at;
        if !(lo < sm && sm < hi) {
            return Ok(false);
        }
        pending.push((tm, t1, sm, s1));
        pending.push((t0, tm, s0, sm));
    }
    Ok(true)
}

/// The pin's `coordinate_resolution`: the distance `√3 ulp(m)` to which two points whose
/// coordinates are at most `m` in magnitude are fixed by their doubles, an acceptance
/// allowance spent once, in the gap's final decision. `None` for a magnitude not finite and
/// positive or whose unit is not normal.
fn coordinate_resolution(m: f64) -> Option<f64> {
    if !(m.is_finite() && m > 0.0) {
        return None;
    }
    let ulp = m.next_up() - m;
    (ulp.is_normal() && (ulp * 2.0).is_finite()).then_some(ulp * SQRT_3)
}

/// `a · (b × c)`, exactly.
fn det3(a: Vec3, b: Vec3, c: Vec3) -> Expansion {
    let e = Expansion::of;
    let minor = |p: f64, q: f64, r: f64, s: f64| e(p).mul(&e(q)).sub(&e(r).mul(&e(s)));
    e(a.x)
        .mul(&minor(b.y, c.z, b.z, c.y))
        .sub(&e(a.y).mul(&minor(b.x, c.z, b.z, c.x)))
        .add(&e(a.z).mul(&minor(b.x, c.y, b.y, c.x)))
}

/// Whether `b × c` has a component not exactly zero.
fn spans(b: Vec3, c: Vec3) -> bool {
    let e = Expansion::of;
    let minor = |p: f64, q: f64, r: f64, s: f64| e(p).mul(&e(q)).sub(&e(r).mul(&e(s)));
    [
        minor(b.y, c.z, b.z, c.y),
        minor(b.z, c.x, b.x, c.z),
        minor(b.x, c.y, b.y, c.x),
    ]
    .iter()
    .any(|m| m.sign() != 0)
}

/// An angle and radius of `p - c` in a circle plane's frame ([`PlaneFrame::polar`]), with a
/// bound of the angle's error (the pin's `Polar`).
#[derive(Debug, Clone, Copy)]
struct Polar {
    angle: f64,
    radius: f64,
    angle_err: f64,
}

/// The two axis vectors of a circle's plane the angles are measured in (the pin's
/// `PlaneFrame`): the angle of `v` is `atan2(v · y, v · x)`.
#[derive(Debug, Clone, Copy)]
struct PlaneFrame {
    x: Vec3,
    y: Vec3,
    /// The larger 1-norm of `x` and `y`.
    l1: f64,
    /// A bound of how far `x`, `y` are from orthonormal, with its rounding.
    skew: f64,
}

impl PlaneFrame {
    /// The frame of `x`, `y`; `None` when they are farther than `2^-30` from orthonormal.
    fn new(x: Vec3, y: Vec3) -> Option<Self> {
        let n1 = |v: Vec3| v.x.abs() + v.y.abs() + v.z.abs();
        let l1 = n1(x).max(n1(y));
        let skew = x.dot(y).abs()
            + (x.dot(x) - 1.0).abs()
            + (y.dot(y) - 1.0).abs()
            + 32.0 * ROUNDOFF * (l1 * l1 + 1.0);
        (skew <= 1.0 / 1_073_741_824.0).then_some(Self { x, y, l1, skew })
    }

    /// The angle and radius of the projection of `p - c` onto the plane, the pin's error
    /// bound with it: `p - c` and the two products rounded move the coordinates by at most
    /// `ε = 8 u |v|∞ l1`, so at a radius above `4 ε` the angle by `3 ε / r`, plus
    /// [`ATAN2_ERR`] and `4` times the frame's skew. `None` at a radius not above `4 ε` or a
    /// value not finite.
    fn polar(&self, p: Point3, c: Point3) -> Option<Polar> {
        let v = p - c;
        let (x, y) = (v.dot(self.x), v.dot(self.y));
        let size = v.x.abs().max(v.y.abs()).max(v.z.abs());
        let eps = 8.0 * ROUNDOFF * size * self.l1;
        let radius = (x * x + y * y).sqrt();
        if x == 0.0 && y == 0.0 {
            return None;
        }
        let angle = fmath::atan2(y, x);
        if !(radius > 4.0 * eps && radius.is_finite() && angle.is_finite()) {
            return None;
        }
        Some(Polar {
            angle,
            radius,
            angle_err: 3.0 * eps / radius + ATAN2_ERR + 4.0 * self.skew,
        })
    }
}

/// A lower bound of `cos x` for `0 ≤ x < π/2` (the pin's `cos_lower`): scx's correctly
/// rounded cosine, one unit down. `None` outside that range or for a NaN.
fn cos_lower(x: f64) -> Option<f64> {
    if !(0.0..FRAC_PI_2).contains(&x) {
        return None;
    }
    Some(fmath::cos(x).next_down().max(0.0))
}

/// The angles about `centre`, measured in `frame`, of points each within its slack of a
/// vertex of a convex hull, lifted against `reference`, with their largest error (the pin's
/// `hull_angles`).
fn hull_angles(
    frame: &PlaneFrame,
    points: &[(Point3, f64)],
    centre: Point3,
    reference: f64,
) -> Option<(Vec<f64>, f64)> {
    let mut angles = Vec::with_capacity(points.len());
    let mut err = 0.0_f64;
    for &(p, slack) in points {
        let polar = frame.polar(p, centre)?;
        // a point within `slack` of `p` is at an angle within `2 slack / r` of it
        if !(polar.radius > 4.0 * slack && slack.is_finite()) {
            return None;
        }
        err = err.max(polar.angle_err + 2.0 * slack / polar.radius);
        angles.push(wrap_angle(polar.angle - reference));
    }
    Some((angles, err))
}

/// A point enclosed in `p`, as its middle and a distance every point of the box is within.
fn centred(p: Point3<Ivl>) -> (Point3, f64) {
    let mid = |c: Ivl| 0.5 * c.lo + 0.5 * c.hi;
    let m = Point3 {
        x: mid(p.x),
        y: mid(p.y),
        z: mid(p.z),
    };
    let half = |c: Ivl, at: f64| (c.hi - at).max(at - c.lo).next_up();
    let (hx, hy, hz) = (half(p.x, m.x), half(p.y, m.y), half(p.z, m.z));
    let slack = (hx * hx + hy * hy + hz * hz).sqrt() * (1.0 + 4.0 * ROUNDOFF);
    (m, slack.next_up())
}

/// The vertices of a convex hull of the arc of `c` over `[t0, t1]`, each within its slack
/// (the pin's `piece_hull_points` of its circle's NURB piece): the arc cut into stretches of
/// at most a quarter turn, their ends and the meeting point of the tangents at each
/// stretch's ends, `c0 + (C(m) - c0) / cos h` (`m` the stretch's middle, `h` its half
/// width), all in intervals. The first and last are the arc's ends. `None` for an empty
/// arc or a value not finite.
fn arc_hull(c: &Circle, [t0, t1]: [f64; 2]) -> Option<Vec<(Point3, f64)>> {
    let width = t1 - t0;
    if !(width > 0.0 && width.is_finite()) {
        return None;
    }
    let n = (width / FRAC_PI_2).ceil().max(1.0);
    if n > 8.0 {
        return None;
    }
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "1..=8"
    )]
    let n = n as usize;
    let cut = |i: usize| {
        if i == n {
            t1
        } else {
            #[expect(clippy::cast_precision_loss, reason = "at most 8")]
            let s = i as f64 / n as f64;
            t0 + width * s
        }
    };
    let o = c.frame().origin();
    let lift = |v: f64| Ivl::from(v);
    let mut out = Vec::with_capacity(2 * n + 1);
    out.push(centred(c.point_over(lift(t0))));
    for i in 0..n {
        let (u, v) = (cut(i), cut(i + 1));
        let m = (lift(u) + lift(v)) * lift(0.5);
        let h = (lift(v) - lift(u)) * lift(0.5);
        let (_, cos_h) = h.sin_cos();
        if cos_h.lo <= 0.0 {
            return None;
        }
        let pm = c.point_over(m);
        let apex = Point3 {
            x: lift(o.x) + (pm.x - lift(o.x)) / cos_h,
            y: lift(o.y) + (pm.y - lift(o.y)) / cos_h,
            z: lift(o.z) + (pm.z - lift(o.z)) / cos_h,
        };
        out.push(centred(apex));
        out.push(centred(c.point_over(lift(v))));
    }
    out.iter()
        .all(|(p, s)| p.x.is_finite() && p.y.is_finite() && p.z.is_finite() && s.is_finite())
        .then_some(out)
}

/// Two circles in exactly one plane, with what the pin's certificate reads of them once per
/// pair (its `CoplanarCircles`): the frame, the coordinates' resolution, and the centres'
/// offset, rounded and exactly squared.
pub(crate) struct CoplanarCircles {
    a0: Point3,
    ra: f64,
    e0: Point3,
    re: f64,
    frame: PlaneFrame,
    allowance: f64,
    concentric: bool,
    offset_len: f64,
    offset2: Expansion,
}

impl CoplanarCircles {
    /// The pair, where `b`'s axes span a plane that holds `a`'s axes and the offset of
    /// their centres, decided on exact expansions (the pin's `prepare`). `None` otherwise,
    /// or for a `tol` not finite and positive.
    pub(crate) fn prepare(a: &Circle, b: &Circle, tol: f64) -> Option<Self> {
        if !(tol > 0.0 && tol.is_finite()) {
            return None;
        }
        let (fa, fb) = (a.frame(), b.frame());
        let (a0, ra, xa, ya) = (
            fa.origin(),
            a.radius().mm(),
            fa.x().as_vec(),
            fa.y().as_vec(),
        );
        let (e0, re, xe, ye) = (
            fb.origin(),
            b.radius().mm(),
            fb.x().as_vec(),
            fb.y().as_vec(),
        );
        let in_plane = |v: Vec3| det3(xe, ye, v).sign() == 0;
        let offset_in_plane = det3(xe, ye, a0.to_vec())
            .sub(&det3(xe, ye, e0.to_vec()))
            .sign()
            == 0;
        let frame = PlaneFrame::new(xe, ye)?;
        if !(spans(xe, ye) && in_plane(xa) && in_plane(ya) && offset_in_plane) {
            return None;
        }
        let size = |v: Point3| v.x.abs().max(v.y.abs()).max(v.z.abs());
        let allowance =
            coordinate_resolution((size(a0) + ra).next_up().max((size(e0) + re).next_up()))?;
        let offset2 = [(a0.x, e0.x), (a0.y, e0.y), (a0.z, e0.z)].into_iter().fold(
            Expansion::default(),
            |acc, (p, q)| {
                let d = Expansion::difference(p, q);
                acc.add(&d.mul(&d))
            },
        );
        Some(Self {
            a0,
            ra,
            e0,
            re,
            frame,
            allowance,
            concentric: a0 == e0,
            offset_len: (a0 - e0).length(),
            offset2,
        })
    }

    /// Whether the arc of `a` over `[t0, t1]` and the arc of `b` between `s0` and `s1` lie
    /// within `tol` of each other as wholes, plus the coordinates' resolution: the pin's
    /// `arcs_within` (its derivation, `curve_class::p3`: angles from both hulls about `b`'s
    /// centre within less than `π`, the gap `Δ` between the ranges, the radii bounded from
    /// above by the apex and from below by the hull's widest angle from the offset, then the
    /// apex term decided on expansions). An scx circle has no radial band, so the pin's
    /// `in`/`out` deviations are zero.
    pub(crate) fn arcs_within(
        &self,
        a: &Circle,
        [t0, t1]: [f64; 2],
        b: &Circle,
        [s0, s1]: [f64; 2],
        tol: f64,
    ) -> bool {
        let (u0, u1) = (s0.min(s1), s0.max(s1));
        if !(t0 < t1 && u0 < u1) {
            return false;
        }
        let (Some(hp), Some(hq)) = (arc_hull(a, [t0, t1]), arc_hull(b, [u0, u1])) else {
            return false;
        };
        let Some(&(p_first, _)) = hp.first() else {
            return false;
        };
        let Some(reference) = self.frame.polar(p_first, self.e0).map(|p| p.angle) else {
            return false;
        };
        let (Some((ap, err_p)), Some((aq, err_q))) = (
            hull_angles(&self.frame, &hp, self.e0, reference),
            hull_angles(&self.frame, &hq, self.e0, reference),
        ) else {
            return false;
        };
        let err = err_p.max(err_q);
        if err.partial_cmp(&(1.0 / 1_048_576.0)) != Some(Ordering::Less) {
            return false;
        }
        let range = |a: &[f64]| {
            a.iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &x| {
                    (l.min(x), h.max(x))
                })
        };
        let ends = |a: &[f64]| match (a.first(), a.last()) {
            (Some(&f), Some(&l)) => (f.min(l), f.max(l)),
            _ => (f64::NAN, f64::NAN),
        };
        let ((pl, ph), (ql, qh)) = (range(&ap), range(&aq));
        let ((pel, peh), (qel, qeh)) = (ends(&ap), ends(&aq));
        if !(pl.min(ql) > -PI && ph.max(qh) - pl.min(ql) < PI - 8.0 * err) {
            return false;
        }
        let excess = |(l, h): (f64, f64), (el, eh): (f64, f64)| (el - l).max(h - eh).max(0.0);
        let gap = excess((pl, ph), (qel, qeh)).max(excess((ql, qh), (pel, peh)));
        let delta = (gap + 2.0 * err + 64.0 * ROUNDOFF) * (1.0 + 4.0 * ROUNDOFF);
        if delta.partial_cmp(&FRAC_PI_2) != Some(Ordering::Less) {
            return false;
        }
        let s_lo = self.ra * (1.0 - 2.0 * ROUNDOFF);
        if s_lo.partial_cmp(&0.0) != Some(Ordering::Greater) {
            return false;
        }
        let rho_lo = if self.concentric {
            s_lo
        } else {
            let Some(pd) = self.frame.polar(self.a0, self.e0) else {
                return false;
            };
            let mut widest = 0.0_f64;
            for &(p, slack) in &hp {
                let Some(polar) = self.frame.polar(p, self.a0) else {
                    return false;
                };
                if polar.radius.partial_cmp(&(4.0 * slack)) != Some(Ordering::Greater) {
                    return false;
                }
                let e = polar.angle_err + 2.0 * slack / polar.radius + pd.angle_err;
                let gamma = wrap_angle(polar.angle - pd.angle).abs() + e + 16.0 * ROUNDOFF;
                if gamma.partial_cmp(&FRAC_PI_2) != Some(Ordering::Less) {
                    return false;
                }
                widest = widest.max(gamma);
            }
            let Some(cos_lo) = cos_lower(widest) else {
                return false;
            };
            let d_lo = self.offset_len * (1.0 - 4.0 * ROUNDOFF);
            let sq =
                (d_lo * d_lo + s_lo * s_lo + 2.0 * s_lo * d_lo * cos_lo) * (1.0 - 8.0 * ROUNDOFF);
            sq.sqrt() * (1.0 - 4.0 * ROUNDOFF)
        };
        let rho_hi = (self.offset_len + self.ra) * (1.0 + 8.0 * ROUNDOFF);
        let re_hi = self.re * (1.0 + 2.0 * ROUNDOFF);
        let x = rho_hi * re_hi * delta * delta * (1.0 + 8.0 * ROUNDOFF);
        let y = x / tol * (1.0 + 4.0 * ROUNDOFF);
        if !(y < tol && y.is_finite() && rho_lo.is_finite()) {
            return false;
        }
        let e = Expansion::of;
        let band = e(tol).add(&e(self.allowance)).sub(&e(y));
        let w = e(self.re).sub(&e(self.ra)).add(&band);
        let apex_within = w.sign() >= 0 && w.mul(&w).sub(&self.offset2).sign() >= 0;
        let ends_within = e(self.re).sub(&e(rho_lo)).sub(&band).sign() <= 0;
        apex_within && ends_within
    }
}

#[cfg(test)]
#[path = "coplanar_circles_tests.rs"]
mod tests;
