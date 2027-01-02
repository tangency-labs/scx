// Written for solidcorex. Apache-2.0.
//! Whether the foot of a lying piece on a surface of revolution runs along a parallel circle
//! of it, in closed form (PF2549).
//!
//! A stage-2 span proved lying within coincidence of an analytic face is placed on that face
//! by its samples' feet (ruled 12-09 (a), `faceface::on_face`): a foot within the reach of a
//! rim edge is on the boundary, and a piece whose every sample is runs along that edge. The
//! samples only read it; [`foot_along`] proves it for the whole piece: every point's foot on
//! the surface is within `reach` of the edge.
//!
//! **Why the meridian decides.** On a cylinder, cone, sphere or torus, a point's foot lies in
//! its meridian half-plane (the half-plane through the axis that holds the point), at the foot
//! of its meridian coordinates `(rho, h)` (distance from the axis, height along it) on the
//! profile: a line for a cylinder or cone, a circle for a sphere or torus. A circle about the
//! axis (a parallel) meets that half-plane in one point, at `(rho0, h0)`. So the distance from
//! a point's foot to the parallel is the distance in the plane between the two profile feet,
//! a function of `(rho, h)` alone:
//!
//! - line profile: the difference of the two feet's places along the line, affine in
//!   `(rho, h)`;
//! - circle profile: the chord between the two feet, increasing with the difference of their
//!   angles about the profile circle's centre, which is monotone in each coordinate where the
//!   box of `(rho, h)` does not hold the centre.
//!
//! Over a box of `(rho, h)` both are greatest at a corner. A line piece's box is exact: its
//! height is affine, its distance from the axis convex (greatest at an end, least at the
//! segment's nearest point to the axis). A circle piece about the axis has one `(rho, h)`; a
//! slightly tilted or shifted one is boxed by its tilt and shift.
//!
//! **The edge.** The edge's circle is put on the parallel through its own centre's height and
//! radius, `E(t)` against `P(t)` at the same angle in the parallel's frame turned to the
//! edge's x axis: `|E(t) - P(t)|` is bounded by the centre's distance from the axis and the
//! two frames' axis differences. An arc edge needs the piece's angles about the axis inside its
//! interval; a point past an end by `eps` radians is within `rho0 eps` of that end's point.
//! The parallel's own distance from the surface is added too.
//!
//! The bound, with its rounding, is compared with `reach`; nothing is sampled. The kinds decide
//! up front whether this proof applies ([`foot_along`] gives `None` before reading a number):
//! a revolved analytic surface (a ring torus only), a circle edge, a line piece, or a circle
//! piece against a closed edge.

use scx_curve::{Circle, Curve, Line};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

/// A meridian profile, in the `(rho, h)` plane.
#[derive(Debug, Clone, Copy)]
enum Profile {
    /// The line through `at` along the unit `dir` (a cylinder's ruling, a cone's generator);
    /// a foot is valid where its `rho` is above zero (on the nappe).
    Line { at: (f64, f64), dir: (f64, f64) },
    /// The circle about `centre` of `radius` (a sphere's meridian, a torus's tube).
    Circle { centre: (f64, f64), radius: f64 },
}

/// The surface's axis (a point and a unit direction) and meridian profile; for a sphere the
/// axis is the line through its centre along `along`.
fn revolved(s: &Surface, along: Vec3) -> Option<(Point3, Vec3, Profile)> {
    match s {
        Surface::Cylinder(c) => {
            let f = c.frame();
            let r = c.radius().mm();
            Some((
                f.origin(),
                *f.z(),
                Profile::Line {
                    at: (r, 0.0),
                    dir: (0.0, 1.0),
                },
            ))
        }
        Surface::Cone(c) => {
            // the height runs along the frame's z turned by the sense, as the radius
            // `r + k v` grows
            let f = c.frame();
            let (r, k) = (c.radius().mm(), c.slope());
            let n = fmath::hypot(k, 1.0);
            Some((
                f.origin(),
                *f.z() * c.sense().sign(),
                Profile::Line {
                    at: (r, 0.0),
                    dir: (k / n, 1.0 / n),
                },
            ))
        }
        Surface::Sphere(sp) => {
            let z = *along.normalized()?;
            Some((
                sp.frame().origin(),
                z,
                Profile::Circle {
                    centre: (0.0, 0.0),
                    radius: sp.radius().mm(),
                },
            ))
        }
        Surface::Torus(t) if t.minor().mm() < t.major().mm() => {
            let f = t.frame();
            Some((
                f.origin(),
                *f.z(),
                Profile::Circle {
                    centre: (t.major().mm(), 0.0),
                    radius: t.minor().mm(),
                },
            ))
        }
        _ => None,
    }
}

/// `p`'s meridian coordinates about the axis through `o` along the unit `z`, and its offset
/// square to the axis.
fn meridian(o: Point3, z: Vec3, p: Point3) -> (f64, f64, Vec3) {
    let d = p - o;
    let h = d.dot(z);
    let off = d - z * h;
    (off.length(), h, off)
}

/// The place of `(rho, h)`'s foot on `profile`: its signed length along a line, or its angle
/// about a circle's centre; `None` where a line's foot is off the nappe.
fn place(profile: Profile, (rho, h): (f64, f64)) -> Option<f64> {
    match profile {
        Profile::Line { at, dir } => {
            let s = (rho - at.0) * dir.0 + (h - at.1) * dir.1;
            (at.0 + s * dir.0 > 0.0).then_some(s)
        }
        Profile::Circle { centre, .. } => Some(fmath::atan2(h - centre.1, rho - centre.0)),
    }
}

/// The distance in the plane between two feet on `profile` at places `a` and `b`.
fn apart(profile: Profile, a: f64, b: f64) -> f64 {
    match profile {
        Profile::Line { .. } => (a - b).abs(),
        Profile::Circle { radius, .. } => 2.0 * radius * fmath::sin(((a - b) / 2.0).abs()),
    }
}

/// The distance from `(rho, h)` to `profile` (where the point's foot is the profile's).
fn off_profile(profile: Profile, (rho, h): (f64, f64)) -> f64 {
    match profile {
        Profile::Line { at, dir } => ((rho - at.0) * dir.1 - (h - at.1) * dir.0).abs(),
        Profile::Circle { centre, radius } => {
            (fmath::hypot(rho - centre.0, h - centre.1) - radius).abs()
        }
    }
}

/// The parallel an edge circle is read on: its frame square to the axis (`x` turned from the
/// edge's x axis, `y` the way the edge runs), its meridian place `(rho0, h0)`, and the bound
/// `off` on `|E(t) - P(t)|` between the edge's point and the parallel's at one angle.
#[derive(Debug, Clone, Copy)]
struct Parallel {
    x: Vec3,
    y: Vec3,
    rho0: f64,
    h0: f64,
    off: f64,
}

/// `e` read as a parallel about the axis through `o` along `z` (module docs), `None` where
/// its x axis lies along the axis.
fn parallel(o: Point3, z: Vec3, e: &Circle) -> Option<Parallel> {
    let ef = e.frame();
    let re = e.radius().mm();
    let (de, h0, _) = meridian(o, z, ef.origin());
    let ex = *ef.x();
    let ey = *ef.y() * e.sense().sign();
    let x = *(ex - z * ex.dot(z)).normalized()?;
    let y = {
        let y = z.cross(x);
        if y.dot(ey) < 0.0 { -y } else { y }
    };
    // |E(t) - P(t)| <= de + re (|ex - x| + |ey - y|)
    let off = de + re * ((ex - x).length() + (ey - y).length());
    Some(Parallel {
        x,
        y,
        rho0: re,
        h0,
        off,
    })
}

/// Whether every foot on `surface` of the piece of `piece` over `t` is within `reach` of the
/// circle `edge` over `interval` (`closed`: all the way round), proved in closed form (module
/// docs). `None` where this proof does not apply, decided from the kinds and the placement
/// before the bound is read: a surface that is not a cylinder, cone, sphere or ring torus; an
/// edge that is not a circle, or not a parallel of the surface within `reach` (its centre on
/// the axis, its plane square to it: a torus's meridian circle is not); a piece that is not a
/// line or a circle; a circle piece against an arc edge or not about the axis within `reach`.
/// `Some(false)` proves nothing.
pub(crate) fn foot_along(
    surface: &Surface,
    piece: &Curve,
    t: Extent1d,
    edge: &Curve,
    interval: Extent1d,
    closed: bool,
    reach: f64,
) -> Option<bool> {
    let Curve::Circle(e) = edge else {
        return None;
    };
    let (o, z, profile) = revolved(surface, *e.frame().z())?;
    let par = parallel(o, z, e).filter(|p| p.off <= reach)?;
    match piece {
        Curve::Line(_) => {}
        Curve::Circle(c) if closed => {
            let (dc, _, _) = meridian(o, z, c.frame().origin());
            let tilt = c.frame().z().cross(z).length();
            if dc + c.radius().mm() * tilt > reach {
                return None;
            }
        }
        _ => return None,
    }
    Some(proved(
        o, z, profile, piece, t, e, par, interval, closed, reach,
    ))
}

/// Whether every foot on the plane `plane` of the piece of `piece` over `t` is within `reach`
/// of the straight edge `edge` over `interval`, proved in closed form (PF4075). `None` where
/// the piece is not a line or a circle. `Some(false)` proves nothing.
///
/// A point's foot on a plane drops its height along the normal `n` alone, so its distance
/// across the edge's line in the plane, `(p - l0) . m` with `m` the unit `n x d` (`d` the
/// edge's direction with its tilt out of the plane taken off), is the point's own: affine in
/// the point, and its place along the line, `(p - l0) . d / |d|^2`, too. Over a line piece
/// both are greatest at an end; over a circle's arc, `c + A cos t + B sin t`, at an end or at
/// the arc's turning angle `atan2(B, A)` (the most) or that angle plus a half turn (the
/// least) where the arc holds it. The foot is then within the distance across, plus how far
/// its place runs past the edge's interval, of the edge's line laid on the plane, which is
/// within the edge's ends' heights off the plane (affine along it) of the edge itself.
pub(crate) fn plane_foot_along(
    plane: &Plane,
    piece: &Curve,
    t: Extent1d,
    edge: &Line,
    interval: Extent1d,
    reach: f64,
) -> Option<bool> {
    let frame = plane.frame();
    let (o, n) = (frame.origin(), frame.z().as_vec());
    let l0 = edge.origin();
    let tilted = edge.direction();
    let d = tilted - n * tilted.dot(n);
    let dd = d.dot(d);
    let Some(m) = n.cross(d).normalized() else {
        return Some(false);
    };
    let m = m.as_vec();
    // each read's least and most over the piece
    let (across, along, size) = match piece {
        Curve::Line(l) => {
            let (p, q) = (l.point(t.min()), l.point(t.max()));
            let f = |v: Vec3| [(p - l0).dot(v), (q - l0).dot(v)];
            let [a0, a1] = f(m);
            let [s0, s1] = f(d);
            let size = p.to_vec().length().max(q.to_vec().length());
            ((a0.min(a1), a0.max(a1)), (s0.min(s1), s0.max(s1)), size)
        }
        Curve::Circle(c) => {
            let cf = c.frame();
            let r = c.radius().mm();
            let (x, y) = (
                cf.x().as_vec() * r,
                cf.y().as_vec() * (r * c.sense().sign()),
            );
            let range = |v: Vec3| {
                let (c0, a, b) = ((cf.origin() - l0).dot(v), x.dot(v), y.dot(v));
                let at = |u: f64| c0 + a * fmath::cos(u) + b * fmath::sin(u);
                let (mut lo, mut hi) = (at(t.min()).min(at(t.max())), at(t.min()).max(at(t.max())));
                let top = fmath::atan2(b, a);
                let amp = fmath::hypot(a, b);
                for (u, v) in [(top, c0 + amp), (top + core::f64::consts::PI, c0 - amp)] {
                    if beyond(u, u, t) == 0.0 {
                        lo = lo.min(v);
                        hi = hi.max(v);
                    }
                }
                (lo, hi)
            };
            (range(m), range(d), cf.origin().to_vec().length() + r)
        }
        _ => return None,
    };
    let farthest = across.0.abs().max(across.1.abs());
    // the place's run past the interval, as a length along the line
    let past = (interval.min() * dd - along.0)
        .max(along.1 - interval.max() * dd)
        .max(0.0)
        / dd.sqrt();
    let height = |s: f64| (edge.point(s) - o).dot(n).abs();
    let off = height(interval.min()).max(height(interval.max()));
    let size = size
        + l0.to_vec().length()
        + o.to_vec().length()
        + tilted.length() * interval.min().abs().max(interval.max().abs());
    // written so that a NaN refuses
    let bound = (farthest + past + off) * (1.0 + gamma(16)) + gamma(16) * size;
    Some(bound <= reach)
}

/// The parameter on the straight edge `edge` over `interval` of the foot of `p` on the plane
/// `plane`, where that foot is proved within `reach` of the edge, as [`plane_foot_along`]
/// reads a piece's (a point of a weld's curve beside the edge, PF4075). `None` otherwise.
pub(crate) fn plane_point_along(
    plane: &Plane,
    p: Point3,
    edge: &Line,
    interval: Extent1d,
    reach: f64,
) -> Option<f64> {
    let frame = plane.frame();
    let (o, n) = (frame.origin(), frame.z().as_vec());
    let (l0, tilted) = (edge.origin(), edge.direction());
    let d = tilted - n * tilted.dot(n);
    let dd = d.dot(d);
    let m = n.cross(d).normalized()?.as_vec();
    let s = (p - l0).dot(d) / dd;
    let past = (interval.min() - s).max(s - interval.max()).max(0.0) * dd.sqrt();
    let height = |u: f64| (edge.point(u) - o).dot(n).abs();
    let off = height(interval.min()).max(height(interval.max()));
    let size = p.to_vec().length()
        + l0.to_vec().length()
        + o.to_vec().length()
        + tilted.length() * interval.min().abs().max(interval.max().abs());
    let bound = ((p - l0).dot(m).abs() + past + off) * (1.0 + gamma(16)) + gamma(16) * size;
    (bound <= reach).then_some(s.clamp(interval.min(), interval.max()))
}

/// [`foot_along`]'s bound against `reach`, the kinds and the parallel already checked.
#[expect(clippy::too_many_arguments, reason = "the proof's parts")]
fn proved(
    o: Point3,
    z: Vec3,
    profile: Profile,
    piece: &Curve,
    t: Extent1d,
    e: &Circle,
    par: Parallel,
    interval: Extent1d,
    closed: bool,
    reach: f64,
) -> bool {
    let Parallel {
        x: px,
        y: py,
        rho0,
        h0,
        off: edge_off,
    } = par;
    let ef = e.frame();
    let re = e.radius().mm();
    let Some(s0) = place(profile, (rho0, h0)).filter(|s| s.is_finite()) else {
        return false;
    };
    let parallel_off = off_profile(profile, (rho0, h0));
    // the piece's box in (rho, h), and where its angles about the axis run past an arc edge
    let (rho, h, past) = match piece {
        Curve::Line(l) => {
            let (p, q) = (l.point(t.min()), l.point(t.max()));
            let (rp, hp, vp) = meridian(o, z, p);
            let (rq, hq, vq) = meridian(o, z, q);
            // the segment's nearest distance to the axis, square to it
            let near =
                scx_num::line::distance_to_segment(Point3::ORIGIN, vp.to_point(), vq.to_point());
            let past = if closed {
                0.0
            } else {
                let angle = |v: Vec3| fmath::atan2(v.dot(py), v.dot(px));
                let a = angle(vp);
                // the line sweeps less than a half turn about an axis it does not meet
                let sweep = fmath::atan2(vp.cross(vq).dot(px.cross(py)), vp.dot(vq));
                let (lo, hi) = if sweep < 0.0 {
                    (a + sweep, a)
                } else {
                    (a, a + sweep)
                };
                if !(lo.is_finite() && hi.is_finite()) {
                    return false;
                }
                beyond(lo, hi, interval)
            };
            ((near, rp.max(rq)), (hp.min(hq), hp.max(hq)), past)
        }
        Curve::Circle(c) => {
            let cf = c.frame();
            let r = c.radius().mm();
            let (dc, hc, _) = meridian(o, z, cf.origin());
            let tilt = cf.z().cross(z).length();
            let lean = (1.0 - tilt * tilt).max(0.0).sqrt();
            (
                ((r * lean - dc).max(0.0), r + dc),
                (hc - r * tilt, hc + r * tilt),
                0.0,
            )
        }
        _ => return false,
    };
    // written so that a NaN refuses
    if rho.0.is_nan() || rho.0 <= 0.0 {
        return false;
    }
    if let Profile::Circle { centre, .. } = profile
        && rho.0 <= centre.0
        && centre.0 <= rho.1
        && h.0 <= centre.1
        && centre.1 <= h.1
    {
        return false;
    }
    let mut farthest = 0.0_f64;
    for corner in [(rho.0, h.0), (rho.0, h.1), (rho.1, h.0), (rho.1, h.1)] {
        let Some(s) = place(profile, corner).filter(|s| s.is_finite()) else {
            return false;
        };
        farthest = farthest.max(apart(profile, s, s0));
    }
    // a circle profile's chord grows with the angle up to a half turn
    if let Profile::Circle { radius, .. } = profile
        && farthest >= radius
    {
        return false;
    }
    let size =
        o.to_vec().length() + ef.origin().to_vec().length() + re + rho.1 + h.0.abs().max(h.1.abs());
    let bound =
        (farthest + parallel_off + edge_off + rho0 * past) * (1.0 + gamma(16)) + gamma(16) * size;
    bound <= reach
}

/// How far (in radians) the angles `lo..=hi` about the axis run past `interval`, taken a whole
/// turn either way where that is nearer.
fn beyond(lo: f64, hi: f64, interval: Extent1d) -> f64 {
    let tau = core::f64::consts::TAU;
    [-tau, 0.0, tau]
        .into_iter()
        .map(|k| {
            (interval.min() - (lo + k))
                .max((hi + k) - interval.max())
                .max(0.0)
        })
        .fold(f64::INFINITY, f64::min)
}

#[cfg(test)]
mod tests {
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cone, Cylinder, Sphere, Torus};

    use super::*;

    fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    }

    fn circle(o: [f64; 3], r: f64) -> Circle {
        Circle::new(
            frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap()
    }

    fn sphere(r: f64) -> Surface {
        Surface::Sphere(
            Sphere::new(
                frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                Length::from_mm(r),
                Sense::Forward,
            )
            .unwrap(),
        )
    }

    const TURN: f64 = core::f64::consts::TAU;

    fn turn() -> Extent1d {
        Extent1d::new(0.0, TURN).unwrap()
    }

    /// pt-25c28c24: a bore's bottom rim of radius `8 - 1.25e-5` at z = -6 lies on the sphere
    /// of radius 10 (1e-5 inside it); its foot is the parallel 7.5e-6 along the sphere from the
    /// sphere's rim of radius 8 (`10 * 6 * 1.25e-5 / 100`), within the reach 1e-5, though the
    /// two circles stand 1.25e-5 apart in space. At the reach 7e-6 it is not proved.
    #[test]
    fn a_rim_inside_a_sphere_runs_along_its_parallel_by_the_foot() {
        let s = sphere(10.0);
        let rim: Curve = circle([0.0, 0.0, -6.0], 8.0).into();
        let bore: Curve = circle([0.0, 0.0, -6.0], 8.0 - 1.25e-5).into();
        assert_eq!(
            foot_along(&s, &bore, turn(), &rim, turn(), true, 1e-5),
            Some(true)
        );
        assert_eq!(
            foot_along(&s, &bore, turn(), &rim, turn(), true, 7e-6),
            Some(false)
        );
        // the foot's true distance, 7.5e-6, is under the bound's margin
        assert_eq!(
            foot_along(&s, &bore, turn(), &rim, turn(), true, 7.6e-6),
            Some(true)
        );
    }

    /// A circle on the sphere's parallel at another height is as far as the chord between
    /// the two: not along.
    #[test]
    fn a_parallel_at_another_height_is_not_along() {
        let s = sphere(10.0);
        let rim: Curve = circle([0.0, 0.0, -6.0], 8.0).into();
        let z = -6.0 + 2e-5;
        let other: Curve = circle([0.0, 0.0, z], (100.0 - z * z).sqrt()).into();
        assert_eq!(
            foot_along(&s, &other, turn(), &rim, turn(), true, 1e-5),
            Some(false)
        );
    }

    /// pt-668ff33a: a line tangent to a fillet's rim arc in the rim's plane, 0.01 long, its
    /// far end 2.5e-5 off the cylinder; its foot is an arc of the rim itself, inside the arc
    /// edge's interval. Raised above the rim's plane by 2e-5 it is not along; run past the
    /// arc's end by 0.02 rad (0.04 along the arc) it is not either.
    #[test]
    fn a_line_tangent_to_a_fillet_rim_runs_along_it_by_the_foot() {
        let cy = Surface::Cylinder(
            Cylinder::new(
                frame([2.01, 28.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let rim: Curve = Circle::new(
            frame([2.01, 28.0, 10.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap()
        .into();
        let quarter = Extent1d::new(0.0, TURN / 4.0).unwrap();
        let line = |z: f64| -> Curve {
            Line::new(Point3::new(0.0, 30.0, z), Vec3::new(40.0, 0.0, 0.0))
                .unwrap()
                .into()
        };
        let t = Extent1d::new(0.05, 0.05025).unwrap();
        assert_eq!(
            foot_along(&cy, &line(10.0), t, &rim, quarter, false, 1e-5),
            Some(true)
        );
        assert_eq!(
            foot_along(&cy, &line(10.0 + 2e-5), t, &rim, quarter, false, 1e-5),
            Some(false)
        );
        // past the arc's start: x from 2.01 to 2.05, angles down to -0.02
        let past = Extent1d::new(0.05025, 0.05125).unwrap();
        assert_eq!(
            foot_along(&cy, &line(10.0), past, &rim, quarter, false, 1e-5),
            Some(false)
        );
    }

    /// pt-08fb8142: the rim arc's frame runs against the cylinder's axis, so its angles run
    /// the other way about it; the line tangent at the arc's end (`t = pi/2`, at (38, 0, 10))
    /// runs back along it. Run past that end by 0.025 rad it is not along.
    #[test]
    fn an_arc_running_against_the_axis_reads_its_angles_its_own_way() {
        let cy = Surface::Cylinder(
            Cylinder::new(
                frame([38.0, 2.0, -5.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let rim: Curve = Circle::new(
            frame([38.0, 2.0, 10.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap()
        .into();
        let quarter = Extent1d::new(0.0, TURN / 4.0).unwrap();
        let line: Curve = Line::new(Point3::new(38.0, 0.0, 10.0), Vec3::new(1.0, 0.0, 0.0))
            .unwrap()
            .into();
        let on = Extent1d::new(0.0, 0.01).unwrap();
        assert_eq!(
            foot_along(&cy, &line, on, &rim, quarter, false, 1e-5),
            Some(true)
        );
        let past = Extent1d::new(-0.05, 0.0).unwrap();
        assert_eq!(
            foot_along(&cy, &line, past, &rim, quarter, false, 1e-5),
            Some(false)
        );
    }

    /// pt-0702a96a: a cone of sense reversed grows its radius along its frame's -z; a circle
    /// on it at radius 2.1 (0.5 down that axis from the radius 1.6) runs along the rim there.
    /// One 2e-5 wider is 1.41e-5 along the generator from it: not along.
    #[test]
    fn a_reversed_cone_measures_its_height_along_its_sense() {
        let cone = Surface::Cone(
            Cone::new(
                frame([-3.0, -19.5, 12.8], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
                Length::from_mm(1.6),
                core::f64::consts::FRAC_PI_4,
                Sense::Reversed,
            )
            .unwrap(),
        );
        let ring = |r: f64, z: [f64; 3]| -> Curve {
            Circle::new(
                frame([-3.0, -20.0, 12.8], z, [1.0, 0.0, 0.0]),
                Length::from_mm(r),
                Sense::Forward,
            )
            .unwrap()
            .into()
        };
        let rim = ring(2.1, [0.0, -1.0, 0.0]);
        assert_eq!(
            foot_along(
                &cone,
                &ring(2.1, [0.0, 1.0, 0.0]),
                turn(),
                &rim,
                turn(),
                true,
                1e-5
            ),
            Some(true)
        );
        assert_eq!(
            foot_along(
                &cone,
                &ring(2.1 + 2e-5, [0.0, 1.0, 0.0]),
                turn(),
                &rim,
                turn(),
                true,
                1e-5
            ),
            Some(false)
        );
    }

    /// 3897-sweep-ring: a torus's tube circle (a meridian, not a parallel) is not this proof's
    /// edge, though it is a circle on the surface.
    #[test]
    fn a_tube_circle_of_a_torus_is_not_a_parallel() {
        let torus = Surface::Torus(
            Torus::new(
                frame([94.815, 0.0, 0.0], [0.0, -1.0, 0.0], [-1.0, 0.0, 0.0]),
                Length::from_mm(94.815),
                Length::from_mm(79.815),
                Sense::Reversed,
            )
            .unwrap(),
        );
        let tube: Curve = circle([0.0; 3], 79.815).into();
        assert_eq!(
            foot_along(&torus, &tube, turn(), &tube, turn(), true, 1e-5),
            None
        );
    }

    /// The kinds decide up front: a plane, a line edge or a circle piece against an arc edge
    /// are not this proof's.
    #[test]
    fn other_kinds_are_not_this_proof() {
        let s = sphere(10.0);
        let rim: Curve = circle([0.0, 0.0, -6.0], 8.0).into();
        let bore: Curve = circle([0.0, 0.0, -6.0], 8.0).into();
        let arc = Extent1d::new(0.0, 1.0).unwrap();
        assert_eq!(foot_along(&s, &bore, turn(), &rim, arc, false, 1e-5), None);
        let line: Curve = Line::new(Point3::new(8.0, 0.0, -6.0), Vec3::new(0.0, 1.0, 0.0))
            .unwrap()
            .into();
        assert_eq!(foot_along(&s, &bore, turn(), &line, arc, false, 1e-5), None);
    }

    /// A block's side face `x = 10` and its top edge, the line `x = 10, z = 0` along y over
    /// `[-10, 10]`, and a weld's side arc beside it (PF4075): a circle of radius 5 in the plane
    /// `x = 10 + 7e-6`, its lowest point `h` over the edge's height, over `±0.002` rad about
    /// it. Its feet rise at most `5 (1 - cos 0.002) = 1e-5` over that point.
    fn side_arc(h: f64) -> Curve {
        Circle::new(
            frame(
                [10.0 + 7e-6, 0.0, 5.0 + h],
                [1.0, 0.0, 0.0],
                [0.0, 0.0, -1.0],
            ),
            Length::from_mm(5.0),
            Sense::Forward,
        )
        .unwrap()
        .into()
    }

    fn side_face() -> Plane {
        Plane::new(frame([10.0, 0.0, -5.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]))
    }

    fn top_edge() -> (Line, Extent1d) {
        (
            Line::new(Point3::new(10.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap(),
            Extent1d::new(-10.0, 10.0).unwrap(),
        )
    }

    /// PF4075: the side arc's feet on the side face are within the zone of its top edge,
    /// wherever the arc stands off the face; 3e-6 higher they reach past 1.3e-5 and are not
    /// proved within 1.2e-5. A line piece likewise, and not where it runs past the edge's end.
    #[test]
    fn a_weld_arc_beside_a_block_edge_runs_along_it_by_its_feet() {
        let (edge, interval) = top_edge();
        let t = Extent1d::new(-0.002, 0.002).unwrap();
        let face = side_face();
        assert_eq!(
            plane_foot_along(&face, &side_arc(0.0), t, &edge, interval, 1.2e-5),
            Some(true)
        );
        assert_eq!(
            plane_foot_along(&face, &side_arc(3e-6), t, &edge, interval, 1.2e-5),
            Some(false)
        );
        // the arc's lowest point, the least, is inside the span: below the edge as far
        assert_eq!(
            plane_foot_along(&face, &side_arc(-1e-5), t, &edge, interval, 1.2e-5),
            Some(true)
        );
        let line = |a: f64, b: f64| -> Curve {
            Line::new(
                Point3::new(10.0 + 7e-6, a, 4e-6),
                Vec3::new(0.0, b - a, 0.0),
            )
            .unwrap()
            .into()
        };
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        assert_eq!(
            plane_foot_along(&face, &line(-1.0, 1.0), unit, &edge, interval, 1e-5),
            Some(true)
        );
        assert_eq!(
            plane_foot_along(&face, &line(9.0, 10.1), unit, &edge, interval, 1e-5),
            Some(false)
        );
    }

    /// PF4075: a weld curve's point beside the edge is put on it at its foot's place; one
    /// past the reach off it, or past the edge's end, is not.
    #[test]
    fn a_weld_point_beside_a_block_edge_is_on_it_at_its_foot() {
        let (edge, interval) = top_edge();
        let face = side_face();
        let t = plane_point_along(
            &face,
            Point3::new(10.0 + 7e-6, 0.25, 2.7e-6),
            &edge,
            interval,
            1e-5,
        );
        assert_eq!(t, Some(0.25));
        assert_eq!(
            plane_point_along(&face, Point3::new(10.0, 0.25, 2e-5), &edge, interval, 1e-5),
            None
        );
        assert_eq!(
            plane_point_along(&face, Point3::new(10.0, 10.1, 0.0), &edge, interval, 1e-5),
            None
        );
    }
}
