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

use core::f64::consts::{PI, TAU};

use scx_bodyq::{Along, Sides};
use scx_brep::{Brep, Edge, Face, FaceSide};
use scx_curve::Circle;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Sphere, Surface};

/// The scalar product, enclosed.
fn dot(p: Vec3<Ivl>, q: Vec3<Ivl>) -> Ivl {
    p.x * q.x + p.y * q.y + p.z * q.z
}

/// The length, enclosed.
fn length(p: Vec3<Ivl>) -> Ivl {
    (p.x.square() + p.y.square() + p.z.square()).sqrt()
}

/// From `p` to `q`, both as stored, enclosed.
fn between(p: Point3, q: Point3) -> Vec3<Ivl> {
    q.map(Ivl::from) - p.map(Ivl::from)
}

/// The circle two balls cross in, enclosed: every length is read from the differences of the
/// stored centres, so where the pair stands adds nothing to its bounds.
pub(crate) struct Ring {
    /// The one ball's centre.
    from: Point3,
    /// From it to the other's, square to the circle.
    to: Vec3<Ivl>,
    /// How far apart the two centres are.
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
            length(to),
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

    /// Whether the first ball's surface runs into the other ball on the left of the circle at its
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
        let on = dot(left, self.to);
        (on.is_positive() || on.hi < 0.0).then(|| on.is_positive())
    }

    /// Whether `p` is proved farther than `reach` from the circle.
    pub(crate) fn clear_of(&self, p: Point3, reach: f64) -> bool {
        let w = between(self.from, p);
        let unit = self.to.map(|x| x / self.apart);
        let up = dot(w, unit);
        let square = length(w - unit.map(|x| x * up));
        let away = (up - self.along).square() + (square - self.radius).square();
        away.sqrt().lo > reach
    }

    /// Whether the circle is proved to run farther than `reach` past the plane of `c` on both
    /// sides, in its own plane.
    fn passes(&self, c: &Circle, reach: f64) -> bool {
        let n = c.frame().z().as_vec().map(Ivl::from);
        let t = self.to.map(|x| x / self.apart);
        let sin = length(Vec3::new(
            n.y * t.z - n.z * t.y,
            n.z * t.x - n.x * t.z,
            n.x * t.y - n.y * t.x,
        ));
        let centre = between(c.frame().origin(), self.from) + t.map(|x| x * self.along);
        (self.radius * sin).lo - dot(n, centre).mag() > reach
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
    let up = dot(n, w) / dot(n, n);
    let d = length(w - n.map(|x| x * up));
    if !d.is_positive() {
        return None;
    }
    let (ri, ki) = (Ivl::from(r), Ivl::from(k));
    // how far the chord is from the circle's centre, towards the disk's
    let chord = (dot(w, w) + ri * ri - ki * ki) / (d * Ivl::from(2.0));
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
    let mid = near + (mid - near + PI).rem_euclid(TAU) - PI;
    let span = fmath::atan2(half.sqrt().mid(), chord.mid().abs());
    Some([mid - span, mid + span])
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
    let mut own = ed.fins().map(|fin| body.face(fin.face).map(Face::surface));
    let (Some(Some(Surface::Sphere(k))), Some(Some(Surface::Sphere(l))), None) =
        (own.next(), own.next(), own.next())
    else {
        return None;
    };
    if k != l || !Ring::of(k, s, reach, zone)?.passes(c, reach) {
        return None;
    }
    short_arc(c, s, near, reach)
}

/// The other body's region on each side of the ball's face `mine` along its section `along` with
/// the ball's face `theirs`, where the two balls cross in a circle ([`Ring`]); `None` for any other
/// pair. The crossing is the pair's own decision, so its depth is not asked again here:
/// [`scx_bodyq::sides_along`] asks it of the reach, which grows with the coordinates, and finds
/// no side on a lens the zone deep 10 m from the origin.
pub(crate) fn sides(
    mine: Face<'_>,
    theirs: Face<'_>,
    along: &Along<'_>,
    zone: f64,
) -> Option<Sides> {
    let (Surface::Sphere(k), Surface::Sphere(s)) = (mine.surface(), theirs.surface()) else {
        return None;
    };
    let ring = Ring::of(k, s, along.coincidence.mm(), zone)?;
    let t = along.span.mid();
    let dir = along.curve.tangent_dir(t, Approach::Above)?.as_vec();
    let out = ring.left_is_in(along.curve.point(t), dir)?;
    // seen from the face's front, which is the ball's inside where the surface is reversed
    let left_in = out == (k.sense() == Sense::Forward);
    let (within, beyond) = match s.sense() {
        Sense::Forward => (FaceSide::Back, FaceSide::Front),
        Sense::Reversed => (FaceSide::Front, FaceSide::Back),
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
