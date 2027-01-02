// Written for solidcorex. Apache-2.0.
//! The one circle two balls cross in, and what of either ball is near the other without meeting it
//! (PF6889).
//!
//! Two balls of radius 5 sunk 1e-5 into each other cross in a circle of radius 7.1e-3, and inside it
//! neither stands past 1e-5 from the other. A seam or a pole there is no place of the shape: the
//! ball is smooth across it, and it is on the other ball only where the two balls meet, on that
//! circle. A seam within the reach of the other ball from one side of the circle to the other was read
//! as touching it in the middle and lying on it to both sides, which gave the lens an edge of four
//! fins, and a pole in the middle as a corner on it, which was refused.
//!
//! A plane cuts a ball in one circle as well, and a seam the circle passes by a little more than
//! the reach was read as touching the plane once, wherever it dips no deeper than the reach
//! (PF8530): the vertex then stood off the circle by more than the reach. The same goes for the
//! seams of a ring (PF8672), whose section with the plane is no circle. [`seam_at_plane`] asks
//! instead whether the circles `reach` to either side of the seam on the surface meet the plane.

use core::f64::consts::{PI, TAU};

use scx_bodyq::{Along, Sides};
use scx_brep::{Brep, Edge, Face, FaceSide};
use scx_curve::{Circle, Curve};
use scx_num::certified::gamma;
use scx_num::expansion::{Expansion as Exact, cross3, difference3, dot3, vec3};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::wrap_angle;
use scx_nurbs::Approach;
use scx_ssi::analytic::{BallAtPlane, ball_at_plane};
use scx_surface::{Plane, Sphere, Surface};

use crate::contact::bend_bound;

/// How far `q` stands over the plane `p`, enclosed ([`Exact::height`]).
fn height(p: &Plane, q: Point3) -> Ivl {
    Exact::height(p.frame().origin(), p.frame().z().as_vec(), q)
}

/// From `p` to `q`, both as stored, enclosed.
fn between(p: Point3, q: Point3) -> Vec3<Ivl> {
    q.map(Ivl::from) - p.map(Ivl::from)
}

/// The circle two balls, or a ball and a plane (PF7694), cross in, enclosed: every length is read
/// from the differences of the stored origins, so where the pair stands adds nothing to its bounds.
pub(crate) struct Ring {
    /// The one ball's centre.
    from: Point3,
    /// From it to the other's, or the plane's normal: square to the circle.
    to: Vec3<Ivl>,
    /// How long `to` is.
    apart: Ivl,
    /// How far along `to` the circle's centre is.
    along: Ivl,
    radius: Ivl,
}

impl Ring {
    /// The circle `k` and `s` cross in, where the pair's own section is that circle
    /// ([`scx_ssi::analytic::spheres_cross`], the one decision of what is a touch) and its radius
    /// is proved positive. `None` for a touch, which has no circle, for one ball, and for two
    /// that are apart.
    pub(crate) fn of(k: &Sphere, s: &Sphere, reach: f64, zone: f64) -> Option<Self> {
        if !scx_ssi::analytic::spheres_cross(k, s, reach, zone) {
            return None;
        }
        let from = k.frame().origin();
        let to = between(from, s.frame().origin());
        let (r, q, d) = (
            Ivl::from(k.radius().mm()),
            Ivl::from(s.radius().mm()),
            to.norm(),
        );
        // the lens and the two crescents: a circle only where each is proved wider than nothing
        let gaps = [r + q - d, d + q - r, d + r - q];
        if !(d.is_positive() && gaps.iter().all(|g| g.is_positive())) {
            return None;
        }
        let [lens, x, y] = gaps;
        let two = d * Ivl::from(2.0);
        Some(Self {
            from,
            to,
            apart: d,
            along: (d * d + (r - q) * (r + q)) / two,
            radius: (lens * x * y * (d + r + q)).sqrt() / two,
        })
    }

    /// The circle the ball `k` and the plane `p` cross in, where the pair's own section is that
    /// circle ([`scx_ssi::analytic::ball_at_plane`], the one decision of what is a touch) and its
    /// radius is proved positive.
    pub(crate) fn on_plane(k: &Sphere, p: &Plane, reach: f64, zone: f64) -> Option<Self> {
        let BallAtPlane::Crosses { along, radius } = ball_at_plane(k, p, reach, zone) else {
            return None;
        };
        let to = p.frame().z().as_vec().map(Ivl::from);
        let apart = to.norm();
        (apart.is_positive() && radius.is_positive()).then(|| Self {
            from: k.frame().origin(),
            to,
            apart,
            along,
            radius,
        })
    }

    /// The circle the ball `k` crosses `s` in, a ball ([`Ring::of`]) or a plane
    /// ([`Ring::on_plane`]); `None` for any other surface.
    pub(crate) fn with(k: &Sphere, s: &Surface, reach: f64, zone: f64) -> Option<Self> {
        match s {
            Surface::Sphere(s) => Self::of(k, s, reach, zone),
            Surface::Plane(p) => Self::on_plane(k, p, reach, zone),
            _ => None,
        }
    }

    /// Whether the plane the circle lies in runs into the ball on the left of the circle at its
    /// point `p`, the circle run along `dir` and the plane seen from the side its normal `z` points
    /// to; `None` where the rounding of `p` leaves that open. However shallow the cap, the disk
    /// inside the circle is in the ball.
    fn disk_is_left(&self, p: Point3, dir: Vec3, z: Vec3) -> Option<bool> {
        let left = z.map(Ivl::from).cross(dir.map(Ivl::from));
        let on = left.dot(between(p, self.from));
        (on.is_positive() || on.hi < 0.0).then(|| on.is_positive())
    }

    /// Whether the first ball's surface runs into the other ball, or to the side the plane's normal
    /// points to, on the left of the circle at its
    /// point `p`, the circle run along `dir` and the surface seen from outside; `None` where the
    /// rounding of `p` leaves that open. Past the circle's plane towards the other's centre every
    /// point of the one is in the other, however shallow the lens, so no depth is asked.
    fn left_is_in(&self, p: Point3, dir: Vec3) -> Option<bool> {
        let (n, d) = (between(self.from, p), dir.map(Ivl::from));
        let left = Vec3::new(
            n.y * d.z - n.z * d.y,
            n.z * d.x - n.x * d.z,
            n.x * d.y - n.y * d.x,
        );
        let on = left.dot(self.to);
        (on.is_positive() || on.hi < 0.0).then(|| on.is_positive())
    }

    /// How far `p` is from the circle, enclosed.
    fn away(&self, p: Point3) -> Ivl {
        let w = between(self.from, p);
        let unit = self.to.map(|x| x / self.apart);
        let up = w.dot(unit);
        let square = (w - unit.map(|x| x * up)).norm();
        ((up - self.along).square() + (square - self.radius).square()).sqrt()
    }

    /// Whether `p` is proved farther than `reach` from the circle.
    pub(crate) fn clear_of(&self, p: Point3, reach: f64) -> bool {
        self.away(p).lo > reach
    }

    /// Whether the arc of `c` over `t`, a circle of the ball `k`, is proved to stand farther than `reach`
    /// from the circle `k` and the plane `p` cross in ([`Ring::on_plane`]), all of it on one side of `p`.
    ///
    /// Every length is read from the ball's centre off the numbers as stored, and no place of the arc is
    /// made: far from the origin a place rounds by more than what the two distances differ by. A place `h`
    /// over the plane has its square distance from the ball's axis square to it off the circle's by
    /// `e - h (2 a + h)`, `a` how high the circle is over the centre and `e` by how much the place's square
    /// distance from the centre passes the ball's radius squared.
    pub(crate) fn clear_of_stretch(
        &self,
        k: &Sphere,
        (c, t): (&Circle, Extent1d),
        p: &Plane,
        reach: f64,
    ) -> bool {
        if t.length() > 2.0 * TAU {
            return false;
        }
        let course = Course::of(c, p);
        let long = course.square.enclosure().sqrt();
        let [a, x, y] = [&course.a, &course.x, &course.y].map(|v| v.enclosure() / long);
        let most = (x.square() + y.square()).sqrt();
        let past = past_the_ball(k, c);
        let (two, whole) = (Ivl::from(2.0), Ivl::from(k.radius().mm()).square());
        // Four parts, each under half a turn, so that its two ends tell what turns in it.
        let ends = [0.0, 0.25, 0.5, 0.75, 1.0].map(|part| {
            let at = if part == 1.0 {
                t.max()
            } else {
                t.min() + t.length() * part
            };
            let (sin, cos) = Trig::sin_cos(Ivl::from(at));
            (cos, sin)
        });
        ends.windows(2).all(|w| {
            let [(c0, s0), (c1, s1)] = *w else {
                return false;
            };
            // the arc's highest place over the plane is at the angle of `(x, y)`, the lowest across from it
            let (after, before) = (c0 * y - s0 * x, x * s1 - y * c1);
            let mut over = (a + x * c0 + y * s0).hull(a + x * c1 + y * s1);
            if after.hi >= 0.0 && before.hi >= 0.0 {
                over = over.hull(a + most);
            }
            if after.lo <= 0.0 && before.lo <= 0.0 {
                over = over.hull(a - most);
            }
            if !(over.is_positive() || over.hi < 0.0) {
                return false;
            }
            let out = (whole + past - (self.along + over).square()).sqrt();
            let square = past - over * (self.along * two + over);
            let wide = square / (out + self.radius);
            (over.square() + wide.square()).sqrt().lo > reach
        })
    }

    /// Whether `p` is proved within `reach` of the circle: not the opposite of
    /// [`Self::clear_of`], as neither may be proved.
    pub(crate) fn holds(&self, p: Point3, reach: f64) -> bool {
        self.away(p).hi <= reach
    }

    /// Whether a face of the plane `p` is proved to meet the ball beside its straight edge `e` alone:
    /// the circle ([`Ring::on_plane`]) runs no farther than `reach` past the edge into the face, which
    /// has the edge in the sense `run`. The arc there and the edge are then one place. Where the
    /// circle's middle is on the face's side of the edge the ball covers more of the face, and the
    /// sliver of its disk past the edge is no part of the face, however thin.
    pub(crate) fn ends_at(&self, p: &Plane, (e, run): (&Curve, Sense), reach: f64) -> bool {
        let Curve::Line(l) = e else {
            return false;
        };
        let d = match run {
            Sense::Forward => l.direction(),
            Sense::Reversed => -l.direction(),
        };
        // A loop keeps its face on the left, seen from the side the normal points to. The circle's
        // middle stands off the ball's centre along that normal, so both are as far into the face:
        // an exact sum, which an origin of the line far along it does not widen.
        let into = cross3(&vec3(p.frame().z().as_vec()), &vec3(d));
        let far = dot3(&difference3(self.from, l.origin()), &into).enclosure();
        let off = far / dot3(&into, &into).enclosure().sqrt();
        (self.radius + off).hi <= reach
    }

    /// Whether the circle is proved to run farther than `reach` past the plane of `c` on both
    /// sides, in its own plane.
    fn passes(&self, c: &Circle, reach: f64) -> bool {
        let n = c.frame().z().as_vec().map(Ivl::from);
        let t = self.to.map(|x| x / self.apart);
        let sin = n.cross(t).norm();
        let centre = between(c.frame().origin(), self.from) + t.map(|x| x * self.along);
        (self.radius * sin).lo - n.dot(centre).mag() > reach
    }
}

/// The two parameters, in the turn about `near`, at which the circle `e` crosses the sphere `s`, the
/// shorter arc of `e` between them: the circle's plane cuts the ball in a disk, and the two circles
/// cross at two places farther apart than `reach`. The shorter arc is the one nearest the disk's
/// centre, inside the ball (a lens, or the larger ball's seam in a crescent), or the one farthest
/// from it, outside (the smaller ball's seam in a crescent). `None` where no such pair is proved.
fn short_arc(e: &Circle, s: &Sphere, near: f64, reach: f64) -> Option<[f64; 2]> {
    let (f, r, k) = (e.frame(), e.radius().mm(), s.radius().mm());
    let w = between(f.origin(), s.frame().origin());
    let n = f.z().as_vec().map(Ivl::from);
    let up = n.dot(w) / n.dot(n);
    let d = (w - n.map(|x| x * up)).norm();
    if !d.is_positive() {
        return None;
    }
    let (ri, ki) = (Ivl::from(r), Ivl::from(k));
    // how far the chord is from the circle's centre, towards the disk's
    let chord = (w.dot(w) + ri * ri - ki * ki) / (d * Ivl::from(2.0));
    let half = ri * ri - chord * chord;
    let within = chord.is_positive();
    if !((within || chord.hi < 0.0) && half.is_positive()) || half.sqrt().lo * 2.0 <= reach {
        return None;
    }
    let to = s.frame().origin() - f.origin();
    let to = if within { to } else { to * -1.0 };
    let mid = fmath::atan2(
        to.dot(f.y().as_vec()) * e.sense().sign(),
        to.dot(f.x().as_vec()),
    );
    let span = fmath::atan2(half.sqrt().mid(), chord.mid().abs());
    lifted(mid, (span, 0.0), near, r, reach)
}

/// Where the seam `ed` of a ball of `body`, on the circle `c`, crosses the ball `s` about the
/// parameter `near` ([`short_arc`]). A seam has its ball on both sides, so it meets `s` where
/// the two balls' circle does ([`Ring`]). `None` for any other edge, and where that circle turns
/// back within `reach` of the seam's plane: the two run along each other there.
pub(crate) fn seam_dip(
    body: &Brep,
    ed: Edge<'_>,
    c: &Circle,
    s: &Sphere,
    near: f64,
    (reach, zone): (f64, f64),
) -> Option<[f64; 2]> {
    let Surface::Sphere(k) = seam_surface(body, ed)? else {
        return None;
    };
    if !Ring::of(k, s, reach, zone)?.passes(c, reach) {
        return None;
    }
    short_arc(c, s, near, reach)
}

/// How a seam of a ball or of a ring that comes near a plane stands to the plane's section of it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum SeamAtPlane {
    /// The section passes the seam by more than the reach: the seam's two crossings with the plane.
    Crosses([f64; 2]),
    /// The section stays farther than the reach from the seam, which meets the plane nowhere.
    Apart,
}

/// A circle over a plane: how high its centre stands, and how far it runs up and down from there.
type Heights = [Ivl; 2];

/// The two circles of the ball or the ring `k` beside its seam `c`, `reach` from it along the
/// surface on either side where the seam comes nearest the plane `p`: their heights over `p`.
/// A ball's are in planes along the seam's own; a ring's are those of its tube, turned about the
/// axis, or round the axis, turned on the tube, as the seam is. `None` where `c` is not proved to be such
/// a circle of `k` within `reach`, and for any other surface.
fn beside(k: &Surface, c: &Circle, p: &Plane, reach: f64) -> Option<[Heights; 2]> {
    let unit = |v: Vec3| {
        let v = v.map(Ivl::from);
        let long = v.norm();
        long.is_positive().then(|| v.map(|x| x / long))
    };
    let n = unit(p.frame().z().as_vec())?;
    let (own, r) = (unit(c.frame().z().as_vec())?, Ivl::from(c.radius().mm()));
    let over = |q| height(p, q);
    let both = |at: &dyn Fn(Ivl) -> Option<Heights>, x: Ivl| Some([at(-x)?, at(x)?]);
    // the cosine of a small turn, by its sine
    let cos = |sin: Ivl| {
        let left = Ivl::from(1.0) - sin.square();
        left.is_positive().then(|| left.sqrt())
    };
    let reach_of = Ivl::from(reach);
    match k {
        Surface::Sphere(k) => {
            let o = k.frame().origin();
            let level = between(o, c.frame().origin()).dot(own);
            let (up, along, out) = (over(o), n.dot(own), n.cross(own).norm());
            let whole = Ivl::from(k.radius().mm()).square();
            let at = |x: Ivl| {
                let level = level + x;
                let left = whole - level.square();
                left.is_positive()
                    .then(|| [up + level * along, left.sqrt() * out])
            };
            both(&at, reach_of)
        }
        Surface::Torus(k) => {
            let near = |x: Ivl| x.mag() <= reach;
            let (o, z) = (k.frame().origin(), unit(k.frame().z().as_vec())?);
            let (major, minor) = (Ivl::from(k.major().mm()), Ivl::from(k.minor().mm()));
            let from = between(o, c.frame().origin());
            let level = from.dot(z);
            let out = from - z.map(|x| x * level);
            let far = out.norm();
            let (up, rise) = (over(o), n.dot(z));
            if near(far) && near(r * own.cross(z).norm()) {
                // round the axis: the place on the tube, by the tube's own radius
                let wide = r - major;
                if !near((wide.square() + level.square()).sqrt() - minor) {
                    return None;
                }
                let (cv, sv, across) = (wide / minor, level / minor, n.cross(z).norm());
                let at = |sin: Ivl| {
                    let cos = cos(sin)?;
                    let (cv, sv) = (cv * cos - sv * sin, sv * cos + cv * sin);
                    Some([up + minor * sv * rise, (major + minor * cv) * across])
                };
                return both(&at, reach_of / minor);
            }
            if !far.is_positive() {
                return None;
            }
            // round the tube, about the direction `d` from the axis
            let d = out.map(|x| x / far);
            let square = [own.dot(z), own.dot(d)];
            if !(near(far - major)
                && near(level)
                && near(r - minor)
                && square.into_iter().all(|x| near(r * x)))
            {
                return None;
            }
            let (to, side) = (n.dot(d), n.dot(z.cross(d)));
            let steep = (to.square() + rise.square()).sqrt();
            let centre = up + major * to;
            if !steep.is_positive() || centre.mig() <= 0.0 {
                return None;
            }
            // how far from the axis the tube's circle comes nearest the plane
            let toward = if centre.is_positive() { -to } else { to };
            let arm = major + minor * toward / steep;
            if !arm.is_positive() {
                return None;
            }
            let at = |sin: Ivl| {
                let to = to * cos(sin)? + side * sin;
                Some([
                    up + major * to,
                    minor * (to.square() + rise.square()).sqrt(),
                ])
            };
            both(&at, reach_of / arm)
        }
        _ => None,
    }
}

/// Whether the ball or the ring `k` comes nowhere within `reach` of its point `p` to the plane
/// `plane` (PF8672), by more than the rounding of the coordinates and than the face stands `off` `k`.
/// Asked at the one place, of nothing beside it: a seam may cross the plane farther on and `p` still
/// be on it. `false` where that is not proved ([`left_over`]).
// perf: one closed form in intervals.
pub(crate) fn passes_by((k, off): (&Surface, f64), p: Point3, plane: &Plane, reach: f64) -> bool {
    let size = [p, plane.frame().origin()]
        .iter()
        .flat_map(|q| [q.x, q.y, q.z])
        .fold(0.0, |m: f64, x| m.max(x.abs()));
    left_over(k, p, plane, reach).is_some_and(|left| left > rounding_of_copies(size).mm() + off)
}

/// A lower bound of the height over the plane `plane`, on the side `p` is on, of every point of the
/// ball or the ring `k` within `reach` of `p`. `None` for any other surface, and where `k` is
/// square to the plane's normal at `p`, or bends within an eighth of its radius over the reach.
///
/// With `p` taken to its foot on `k` (`d` off, which `reach` grows and the height falls by), `n` the
/// unit normal of the plane towards `p`, and `a` the reach:
///
/// - A ball: a point `q` of it is `T - no |q - p|^2 / 2r` from `p`, `T` along the tangent plane and
///   no longer than `a`, `no` the ball's normal. Its height falls by at most `a |n x no|` and
///   `a^2 (n . no) / 2r` where that is a fall.
/// - A ring of radii `R`, `r`, `p` at the angle `v` on the tube and `rho = R + r cos v` from the axis:
///   the point turned by `x` about the axis and by `y` on the tube has, with
///   `Y = 2 r sin(y / 2)` and `X = 2 (rho rho')^(1/2) sin(x / 2)`, `|q - p|^2 = X^2 + Y^2` exactly,
///   and by the parts of `n` round the axis (`np`), along the tube (`nt`), out from the axis (`nr`)
///   and along the ring's normal (`nn`) its height changes by
///   `np X + nt Y - nn Y^2 / 2r - nr X^2 / 2rho - np sin v X Y / 2rho`, and terms of the third
///   order no greater than `a^3 (|nt| / 4r^2 + |np| (1 / 2r rho + 1 / rho^2))`.
///   With `s = |(np, nt)|` the linear part at `T` is `|T - T*|^2 s / 2a - s a` at least, `T*` the
///   steepest step of `a`, and the quadratic part falls from its value at `T*` by at most
///   `2 a m |T - T*|`, `m` its norm: together no lower than `T*`'s value less `2 m^2 a^3 / s`.
fn left_over(k: &Surface, p: Point3, plane: &Plane, reach: f64) -> Option<f64> {
    let num = |x: f64| Ivl::from(x);
    let z = plane.frame().z().as_vec().map(Ivl::from);
    let long = z.norm();
    if !long.is_positive() {
        return None;
    }
    let up = between(plane.frame().origin(), p).dot(z) / long;
    let side = num(if up.mid() < 0.0 { -1.0 } else { 1.0 });
    let (n, h) = (z.map(|x| x * side / long), up * side);
    let (d, falls) = match k {
        Surface::Sphere(k) => {
            let (from, r) = (between(k.frame().origin(), p), num(k.radius().mm()));
            let far = from.norm();
            if !far.is_positive() {
                return None;
            }
            let own = from.map(|x| x / far);
            let nn = n.dot(own);
            let d = (far - r).mag();
            let a = num(reach) + num(d);
            let along = (n - own.map(|x| x * nn)).norm();
            (
                d,
                along * a + num(nn.hi.max(0.0)) * a.square() / (num(2.0) * r),
            )
        }
        Surface::Torus(k) => {
            let z = k.frame().z().as_vec().map(Ivl::from);
            let long = z.norm();
            if !long.is_positive() {
                return None;
            }
            let z = z.map(|x| x / long);
            let (major, r) = (num(k.major().mm()), num(k.minor().mm()));
            let from = between(k.frame().origin(), p);
            let level = from.dot(z);
            let out = from - z.map(|x| x * level);
            let far = out.norm();
            if !far.is_positive() {
                return None;
            }
            let out = out.map(|x| x / far);
            let wide = far - major;
            let tube = (wide.square() + level.square()).sqrt();
            if !tube.is_positive() {
                return None;
            }
            let (cv, sv) = (wide / tube, level / tube);
            let rho = major + r * cv;
            let d = (tube - r).mag();
            let a = num(reach) + num(d);
            if !(r - num(8.0) * a).is_positive() || !(rho - num(8.0) * a).is_positive() {
                return None;
            }
            let (nr, np, nz) = (n.dot(out), n.dot(z.cross(out)), n.dot(z));
            let (nt, nn) = (nz * cv - nr * sv, nr * cv + nz * sv);
            let steep = np.square() + nt.square();
            let s = steep.sqrt();
            if !s.is_positive() {
                return None;
            }
            let (two, size) = (num(2.0), |x: Ivl| num(x.mag()));
            let bent = nn * nt.square() / (two * r) + np.square() * (nr + nt * sv) / (two * rho);
            let m = size(nn) / (two * r) + size(nr) / (two * rho) + size(np) / (num(4.0) * rho);
            let third = size(nt) / (num(4.0) * r.square())
                + size(np) * (num(1.0) / (two * r * rho) + num(1.0) / rho.square());
            let cube = a.square() * a;
            let falls =
                s * a + a.square() * bent / steep + two * m.square() * cube / s + third * cube;
            (d, falls)
        }
        _ => return None,
    };
    let left = (h - num(d) - falls).lo;
    left.is_finite().then_some(left)
}

/// The least and the greatest weight a rational curve is read by here: the products its evaluation
/// takes of them with its basis functions and its coordinates keep their digits. A cautious gate on
/// what is read at all, no error bound.
const WEIGHTS: [f64; 2] = [1e-200, 1e200];

/// The most the curve `q` is off the plane `p` anywhere, with the rounding of its coordinates: by a
/// circle's own terms, or by the control points of a NURBS curve, a rational one's as its
/// evaluation takes them, the stored products `w P` over `w`, which need not be the points it was made
/// with (review 1288Q). `None` for any other curve, and for a weight outside [`WEIGHTS`].
fn off_plane(q: &Curve, p: &Plane) -> Option<f64> {
    let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
    let from = [o.x, o.y, o.z].map(Ivl::from);
    let square = [n.x, n.y, n.z].map(Ivl::from);
    // how far a point is off the plane, and its largest coordinate
    let read = |at: [Ivl; 3]| {
        let mut up = Ivl::from(0.0);
        for ((x, o), n) in at.into_iter().zip(from).zip(square) {
            up = up + (x - o) * n;
        }
        (
            up.mag(),
            at.into_iter().fold(0.0_f64, |m, x| m.max(x.mag())),
        )
    };
    let far = |(most, size): (f64, f64), at: [Ivl; 3]| {
        let (up, own) = read(at);
        (most.max(up), size.max(own))
    };
    let (most, size) = match q {
        Curve::Circle(c) => {
            let (f, r) = (c.frame(), c.radius().mm());
            let run = fmath::hypot(f.x().as_vec().dot(n), f.y().as_vec().dot(n));
            let mid = f.origin();
            let (up, size) = read([mid.x, mid.y, mid.z].map(Ivl::from));
            (up + r * run, size + r)
        }
        Curve::Nurbs(c) => match (c.weights(), c.weighted_points()) {
            (None, _) => c
                .points()
                .iter()
                .fold((0.0, 0.0), |most, at| far(most, at.map(Ivl::from))),
            (Some(weights), Some(products)) => {
                let [least, greatest] = WEIGHTS;
                if !weights.iter().all(|w| (least..=greatest).contains(w)) {
                    return None;
                }
                weights
                    .iter()
                    .zip(products)
                    .fold((0.0, 0.0), |most, (&w, at)| {
                        far(most, at.map(|x| Ivl::from(x) / Ivl::from(w)))
                    })
            }
            (Some(_), None) => return None,
        },
        _ => return None,
    };
    let size = size.max((o - Point3::ORIGIN).length());
    let most = most + rounding_of_copies(size).mm();
    most.is_finite().then_some(most)
}

/// Whether the arc `t` of the seam's circle `c`, between the seam's crossings `dip` with the plane `p`
/// ([`seam_at_plane`]), has no point in common with the curve `q` but within `zone` of an end of the arc:
/// `q` is nowhere farther off the plane than [`off_plane`], and the arc farther off it than that all
/// along but beside the crossings, where it ends.
pub(crate) fn dip_clears(
    (c, t): (&Circle, Extent1d),
    dip: [f64; 2],
    p: &Plane,
    q: &Curve,
    zone: f64,
) -> bool {
    let Some(most) = off_plane(q, p) else {
        return false;
    };
    let (f, n, r) = (c.frame(), p.frame().z().as_vec(), c.radius().mm());
    let level = (f.origin() - p.frame().origin()).dot(n).abs();
    let far = r * fmath::hypot(f.x().as_vec().dot(n), f.y().as_vec().dot(n));
    let size = (f.origin() - Point3::ORIGIN).length() + r;
    // past the plane by `far cos w - level` at the angle `w` from the dip's middle
    let cos = (level + most + rounding_of_copies(size).mm()) / far;
    if cos.is_nan() || cos >= 1.0 {
        return false;
    }
    let (half, mid) = (fmath::acos(cos), f64::midpoint(dip[0], dip[1]));
    // the middle was lifted to the arc's turn ([`lifted`]), and is known no nearer than that: what it
    // may be off is taken out of the zone (review 1288Q)
    let off = lift_error(mid.abs() + PI, mid);
    [t.min(), t.max()]
        .into_iter()
        .all(|t| r * ((t - mid).abs() + off - half) <= zone)
}

/// Where a seam of the ball or the ring `k` ([`seam_surface`]), on the circle `c`, meets the plane
/// `p` about the parameter `near`. The surface goes on across its seam, so what lies between the
/// seam and the plane's section is a piece of it as wide as the section runs past the seam, not as
/// deep as the seam dips through the plane: only a piece no wider than `reach` is a touch. The
/// section passes the seam by more where both circles that far beside the seam ([`beside`]) still
/// meet the plane, and stops short of it by more where neither does.
///
/// The seam's curve is stored apart from the surface, off it by its accuracy, so where it meets the
/// plane is asked of `c` itself too ([`met_by`]) and the two have to agree: a circle a hair
/// inside the ball may miss a plane the ball's section passes the seam at. The faces may stand
/// off `k` and `p` by the distance beside each. `None` for a touch, and where either is not
/// proved.
///
/// PF7694: a ball's seam that runs through the cap's deepest point leaves the plane at no slope
/// across it, and the plane is no farther from the seam than the reach anywhere in a cap the zone
/// deep. There the pair's own circle ([`Ring::on_plane`]) says that they cross: a seam it passes to
/// both sides by more than the reach crosses the plane where the circle does.
pub(crate) fn seam_at_plane(
    (k, off): (&Surface, f64),
    c: &Circle,
    (p, gap): (&Plane, f64),
    near: f64,
    (reach, zone): (f64, f64),
) -> Option<SeamAtPlane> {
    let ringed = match k {
        Surface::Sphere(k) if off + gap <= 0.0 => {
            Ring::on_plane(k, p, reach, zone).is_some_and(|ring| ring.passes(c, reach))
        }
        _ => false,
    };
    if ringed && met_by(c, (p, gap), reach) == Some(true) {
        return dip(c, p, near, reach);
    }
    // how far each of the two runs past the plane at its nearest, below 0 where it stops short
    let [x, y] = beside(k, c, p, reach)?.map(|[h, a]| a - h.square().sqrt());
    // The surface leaves the plane at a slope of `steep` across the seam. It bends by `bend` at
    // most, so it goes on to both sides for `steep^2 / 2 bend` at least, square to the plane: where
    // that is not over the reach the plane may only touch it here, and there is no section.
    let bend = bend_bound(k, c.frame().origin(), 0.0)?;
    let steep = Ivl::from((x - y).mig()) / (Ivl::from(reach) * Ivl::from(2.0));
    let room = steep.square()
        - Ivl::from(2.0 * bend) * (Ivl::from(reach) + Ivl::from(x.mag().max(y.mag())));
    let loose = off + gap;
    let (least, most) = (x.lo.min(y.lo), x.hi.max(y.hi));
    let meets = met_by(c, (p, gap), reach)?;
    if !room.is_positive() {
        return None;
    }
    if most < -loose && !meets {
        return Some(SeamAtPlane::Apart);
    }
    if least <= loose || !meets {
        return None;
    }
    dip(c, p, near, reach)
}

/// [`seam_at_plane`] of the ball `k`'s seam over `interval` of `c`, asked where no place of the seam in
/// the face asked of is a touch: the circle comes nearest the plane within `reach` of it, and that may be
/// past the face's rim with a crossing still in the face. The crossings are told in the turn about the
/// seam's own middle, however many turns on it is stored.
pub(crate) fn seam_past_rim(
    k: &Surface,
    (c, interval): (&Circle, Extent1d),
    (p, gap): (&Plane, f64),
    (reach, zone): (f64, f64),
) -> Option<SeamAtPlane> {
    (matches!(k, Surface::Sphere(_)) && Course::of(c, p).near(reach))
        .then(|| seam_at_plane((k, 0.0), c, (p, gap), interval.mid(), (reach, zone)))?
}

/// By how much the square of a place's distance from the centre of `k`, anywhere on the circle `c`,
/// passes the square of the radius: 0 for a circle of the ball stored without a rounding.
fn past_the_ball(k: &Sphere, c: &Circle) -> Ivl {
    let f = c.frame();
    let from = difference3(f.origin(), k.frame().origin());
    let [x, y] = [f.x(), f.y()].map(|v| vec3(v.as_vec()));
    let (r, own) = (Exact::of(c.radius().mm()), Exact::of(k.radius().mm()));
    let square = r.mul(&r);
    let base = dot3(&from, &from).sub(&own.mul(&own));
    let along = |v| base.add(&square.mul(&dot3(v, v))).enclosure();
    // what the angle turns: the centre off the ball's, and axes not quite square to each other
    let two = r.add(&r);
    let turns = [
        two.mul(&dot3(&from, &x)),
        two.mul(&dot3(&from, &y)),
        square.mul(&dot3(&x, &y)),
    ];
    let turns = (turns.iter()).fold(Ivl::from(0.0), |sum, v| {
        sum + Ivl::from(v.enclosure().mag())
    });
    along(&x).hull(along(&y)) + (-turns).hull(turns)
}

/// How a circle runs over a plane: `a + x cos t + y sin t` at its parameter `t`, the height there times
/// the length of the plane's normal as stored. Each number is an exact sum of products of the stored
/// ones, all three with that one normal, so nothing is lost where they cancel: a circle that only just
/// passes the plane has its crossings where `x^2 + y^2 - a^2` puts them, far below the rounding of
/// either square.
struct Course {
    a: Exact,
    x: Exact,
    y: Exact,
    /// The normal's length squared.
    square: Exact,
}

impl Course {
    fn of(c: &Circle, p: &Plane) -> Self {
        let f = c.frame();
        let n = vec3(p.frame().z().as_vec());
        let r = Exact::of(c.radius().mm());
        let run = |v: Vec3| dot3(&vec3(v), &n).mul(&r);
        Self {
            a: dot3(&difference3(f.origin(), p.frame().origin()), &n),
            x: run(f.x().as_vec()),
            y: run(f.y().as_vec() * c.sense().sign()),
            square: dot3(&n, &n),
        }
    }

    /// `x^2 + y^2 - a^2`: above 0 where the circle crosses the plane.
    // perf: products of long sums, formed only for a circle that comes near the plane.
    fn past(&self) -> Exact {
        let run = self.x.mul(&self.x).add(&self.y.mul(&self.y));
        run.sub(&self.a.mul(&self.a))
    }

    /// `a`, `x` and `y`, each rounded once.
    fn nearest(&self) -> [f64; 3] {
        [&self.a, &self.x, &self.y].map(once)
    }

    /// Whether the circle, wider than `reach` over the plane, comes nearest it in passing within
    /// `reach` of it.
    fn near(&self, reach: f64) -> bool {
        let [a, x, y] = self.nearest();
        let (far, reach) = (fmath::hypot(x, y), reach * once(&self.square).sqrt());
        far > reach && (a.abs() - far).abs() <= reach
    }

    /// The shorter arc past the plane: its middle, the circle's point farthest past the plane from its
    /// centre, half its length, and how far off each of its ends may be by the rounding of both. `None`
    /// where the circle does not cross.
    fn arc(&self) -> Option<[f64; 3]> {
        let past = self.past();
        if past.sign() <= 0 {
            return None;
        }
        let [a, x, y] = self.nearest();
        let half = fmath::atan2(once(&past).sqrt(), a.abs());
        let to = if a > 0.0 { -1.0 } else { 1.0 };
        let mid = fmath::atan2(to * y, to * x);
        // a rounding allowance under scx-num's arithmetic assumptions: every number read is right to a
        // few units in its last place, so both angles are
        Some([mid, half, gamma(8) * (mid.abs() + half)])
    }
}

/// The exact number `x`, rounded once.
fn once(x: &Exact) -> f64 {
    x.quotient(&Exact::of(1.0))
}

/// The two crossings of the circle `c` with the plane `p`, which it is proved to meet
/// ([`met_by`]), in the turn about `near`, the shorter arc between them ([`lifted`]).
fn dip(c: &Circle, p: &Plane, near: f64, reach: f64) -> Option<SeamAtPlane> {
    let [mid, half, off] = Course::of(c, p).arc()?;
    lifted(mid, (half, off), near, c.radius().mm(), reach).map(SeamAtPlane::Crosses)
}

/// The two places `half` either side of the angle `mid` on a circle of radius `r`, in the turn
/// about `near`, each known to `own` before it is lifted. `None` where the parameters there are too
/// coarse to put each place within `reach` of where it is, or to tell the two apart (review 1275G):
/// from about 1e9 on for `r` 11.
fn lifted(mid: f64, (half, own): (f64, f64), near: f64, r: f64, reach: f64) -> Option<[f64; 2]> {
    let mid = near + wrap_angle(mid - near);
    let at = [mid - half, mid + half];
    let off = own + lift_error(near, mid);
    (r * off <= reach && at[1] - at[0] > 2.0 * off).then_some(at)
}

/// How far off a middle lifted to `mid`, in the turn about `near`, may be: the sums' rounding, and a
/// turn's own over the turns up to `near`.
fn lift_error(near: f64, mid: f64) -> f64 {
    gamma(8) * (near.abs() + mid.abs() + TAU)
}

/// Whether the circle `c`, as stored, meets the plane `p`, which may stand `gap` off: `true` at
/// two places proved farther apart than `reach`, `false` nowhere, `None` where neither is proved.
fn met_by(c: &Circle, (p, gap): (&Plane, f64), reach: f64) -> Option<bool> {
    let course = Course::of(c, p);
    let square = course.square.enclosure();
    if !square.is_positive() {
        return None;
    }
    let a = course.a.enclosure() / square.sqrt();
    // what the plane's standing `gap` off may take from the height squared, or add to it
    let gap = Ivl::new(-gap, gap);
    let moved = a * Ivl::from(2.0) * gap + gap.square();
    // of the half chord over the plane, squared, as the circle's run up and down has it
    let left = course.past().enclosure() / square - moved;
    if left.hi < 0.0 {
        return Some(false);
    }
    let run = course.x.enclosure().square() + course.y.enclosure().square();
    let reached = (run / square).sqrt();
    if !(left.is_positive() && reached.is_positive()) {
        return None;
    }
    // half the chord between the two places
    let half = Ivl::from(c.radius().mm()) * left.sqrt() / reached;
    (half.lo * 2.0 > reach).then_some(true)
}

/// The surface `ed` is a seam of: the same one on both sides.
pub(crate) fn seam_surface<'b>(body: &'b Brep, ed: Edge<'b>) -> Option<&'b Surface> {
    let mut own = ed.fins().map(|fin| body.face(fin.face).map(Face::surface));
    match (own.next(), own.next(), own.next()) {
        (Some(Some(s)), Some(Some(t)), None) if s == t => Some(s),
        _ => None,
    }
}

/// The other body's region on each side of the ball's face `mine` along its section `along` with
/// the ball's face `theirs`, where the two balls cross in a circle ([`Ring`]), and the same of a
/// ball's face and a plane's, either of them `mine` (PF7694); `None` for any other pair. The crossing is the pair's own decision, so its depth is not asked again here:
/// [`scx_bodyq::sides_along`] asks it of the reach, which grows with the coordinates, and finds
/// no side on a lens the zone deep 10 m from the origin.
pub(crate) fn sides(
    mine: Face<'_>,
    theirs: Face<'_>,
    along: &Along<'_>,
    zone: f64,
) -> Option<Sides> {
    let reach = along.coincidence.mm();
    let t = along.span.mid();
    let at = along.curve.point(t);
    let dir = || Some(along.curve.tangent_dir(t, Approach::Above)?.as_vec());
    // of a ball: its inside, then its outside
    let of_ball = |s: &Sphere| match s.sense() {
        Sense::Forward => (FaceSide::Back, FaceSide::Front),
        Sense::Reversed => (FaceSide::Front, FaceSide::Back),
    };
    let (left_in, (within, beyond)) = match (mine.surface(), theirs.surface()) {
        (Surface::Sphere(k), s @ (Surface::Sphere(_) | Surface::Plane(_))) => {
            let out = Ring::with(k, s, reach, zone)?.left_is_in(at, dir()?)?;
            // seen from the face's front, which is the ball's inside where the surface is reversed
            let left_in = out == (k.sense() == Sense::Forward);
            let sides = match s {
                Surface::Sphere(s) => of_ball(s),
                _ => (FaceSide::Front, FaceSide::Back),
            };
            (left_in, sides)
        }
        (Surface::Plane(p), Surface::Sphere(k)) => {
            let ring = Ring::on_plane(k, p, reach, zone)?;
            let z = p.frame().z().as_vec();
            (ring.disk_is_left(at, dir()?, z)?, of_ball(k))
        }
        _ => return None,
    };
    let region = |side| theirs.shell(side).region().id();
    let (left, right) = if left_in {
        (within, beyond)
    } else {
        (beyond, within)
    };
    Some(Sides {
        left: region(left),
        right: region(right),
        clear: [true; 2],
    })
}

/// The parameter on `edge`, an edge along a circle, of the circle's own `t`; `None` where it is
/// off the edge. One no more than `slack` past an end is that end: a crossing at the edge's
/// vertex stays the edge's where its parameter comes out a rounding past it.
pub(crate) fn on_edge(t: f64, edge: Extent1d, slack: f64) -> Option<f64> {
    let turned = [t, t - TAU, t + TAU];
    let on = |slack| turned.into_iter().find(|&x| edge.contains_value(x, slack));
    on(0.0).or_else(|| on(slack).map(|x| x.clamp(edge.min(), edge.max())))
}

#[cfg(test)]
mod tests;
