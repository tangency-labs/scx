// Written for solidcorex. Apache-2.0.
//! The sphere pairs and the coaxial pairs (research 63 SS3; the table in [`super`]).
//!
//! Two surfaces of revolution on one axis meet in circles about it: each surface is its
//! meridian, a curve in the half-plane `(rho, h)` of the distance from the axis and the
//! height along it, and the circles stand on the points where the meridians meet. Every
//! meridian here is a line or a circle: a cylinder's is the line `rho = r`, a cone's the
//! ray `rho = r + k h` from its apex (its one nappe), a sphere's a circle about a point of
//! the axis and a torus's a circle about `(R, h0)`. So every pair is a line or a circle
//! against a line or a circle in the plane, each solved by distances: two circles by their
//! centres' distance (the radical line, the touch where the gaps close), a line and a
//! circle by the centre's distance from the line, two lines by their crossing. Two spheres
//! are always on one axis, the line through their centres.
//!
//! A pair is on one axis when the second's axis, moved onto the first's, moves no point of
//! its extent by more than the tolerance: that move's bound `delta` (the axis's offset and
//! tilt over the extent's reach) is the snap's slack. Projecting onto the meridian plane
//! moves no two points apart, so meridians more than `tol + delta` apart are surfaces more
//! than `tol` apart: that is the only `Empty` here, besides the extents' heights apart.
//! Between `tol` and `tol + delta` the answer is [`Closed::General`].
//!
//! A ball against a cylinder or a cone (a line and the ball's circle) is read as the pin
//! reads it (`Sphere::intersect_with_cone`, `line_coplanar_circle_intersect` with no contact
//! tolerance, PF3112): a line into the circle crosses it twice unless the two crossings lie
//! within the tolerance of each other. A ball a hair larger than a cone's inscribed ball
//! crosses its wall in two circles millimetres apart, not one touch: a shell less that ball
//! falls in two. The torus's tube keeps the contact reading (`revolved_contact_tol`, #15049):
//! a line no deeper than the tolerance into it is one touch.

use core::f64::consts::TAU;

use scx_num::certified::{above, gamma};
use scx_num::eft::{two_prod, two_sum, two_sum_error};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, round_up};
use scx_num::tol::zone_for_size;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Surface};

use super::Contact::{self, Tangent, Transversal};
use super::clip::{Axes, Clip, Part, Raw, Shape, step_bounds};
use super::overlap::{Map1, Span1, apart_angle, lifts, rectangles, spans};
use super::quadric::Told;
use super::{Intersection, Overlap, Places, ThinLens};

/// The reference radius, in mm, from which a cone's meridian starts at its extent instead
/// ([`Revolution::start`]): about a kilometre. A sum under it loses less than 2.4e-10 of a radius.
const FAR_REFERENCE: f64 = 1_048_576.0;

/// A surface of revolution's form, in its own axes (z times the sense).
#[derive(Clone, Copy, Debug)]
pub(super) enum Form {
    Cylinder { r: f64 },
    Cone { r: f64, k: f64 },
    Sphere { r: f64 },
    Torus { big: f64, small: f64 },
}

/// A surface of revolution over its extent.
#[derive(Clone, Copy, Debug)]
pub(super) struct Revolution {
    pub(super) axes: Axes,
    pub(super) form: Form,
    /// The extent's heights along its own axis (a sphere's and a torus's whole heights:
    /// wider than the extent's, never narrower).
    pub(super) heights: [f64; 2],
    /// The extent's angles about its own axis (STEP's `u`, from the frame's x to its y).
    pub(super) around: [f64; 2],
    /// The extent's STEP `v`: a height, a latitude or a tube angle.
    pub(super) along: [f64; 2],
    /// The farthest the extent reaches along and off its axis together (`max |h|` plus
    /// `max rho`): a tilt `w` of the axis moves no point by more than `w` times it.
    pub(super) reach: f64,
}

impl Revolution {
    /// `None` for a plane or a NURBS surface.
    pub(super) fn of(s: &Surface, e: &Extent2d) -> Option<Self> {
        let far = |[v0, v1]: [f64; 2]| v0.abs().max(v1.abs());
        Some(match s {
            Surface::Cylinder(k) => {
                let (u, v) = step_bounds(|p| k.to_step(p), e);
                let r = k.radius().mm();
                Self {
                    axes: Axes::new(k.frame(), k.sense()),
                    form: Form::Cylinder { r },
                    heights: v,
                    around: u,
                    along: v,
                    reach: far(v) + r,
                }
            }
            Surface::Cone(c) => {
                let (u, v) = step_bounds(|p| c.to_step(p), e);
                let (r, k) = (c.radius().mm(), fmath::tan(c.half_angle()));
                Self {
                    axes: Axes::new(c.frame(), c.sense()),
                    form: Form::Cone { r, k },
                    heights: v,
                    around: u,
                    along: v,
                    reach: far(v) + far(v.map(|h| r + k * h)),
                }
            }
            Surface::Sphere(k) => {
                let (u, v) = step_bounds(|p| k.to_step(p), e);
                let r = k.radius().mm();
                Self {
                    axes: Axes::new(k.frame(), k.sense()),
                    form: Form::Sphere { r },
                    // The axis may not be the sphere's own: its heights there are its whole.
                    heights: [-r, r],
                    around: u,
                    along: v,
                    reach: 2.0 * r,
                }
            }
            Surface::Torus(k) => {
                let (u, v) = step_bounds(|p| k.to_step(p), e);
                let (big, small) = (k.major().mm(), k.minor().mm());
                Self {
                    axes: Axes::new(k.frame(), k.sense()),
                    form: Form::Torus { big, small },
                    heights: [-small, small],
                    around: u,
                    along: v,
                    reach: big + 2.0 * small,
                }
            }
            _ => return None,
        })
    }

    /// Where the place at height `v` of `other`'s axis stands along this one and how far off it,
    /// enclosed from the axes as stored: an origin far from the walls leaves a height as large to take
    /// off, and at 2^33 the two rounded by themselves are 1.9e-6 off. How far off is
    /// [`Self::axis_off`].
    fn foot(&self, other: &Self, v: Ivl) -> [Ivl; 2] {
        let (o, c) = (self.axes.o, other.axes.o);
        let from = Vec3::new(
            Ivl::difference(c.x, o.x),
            Ivl::difference(c.y, o.y),
            Ivl::difference(c.z, o.z),
        );
        let (p, z) = (
            from + other.axes.z.map(Ivl::from) * v,
            self.axes.z.map(Ivl::from),
        );
        // (an axis is stored a unit vector to a rounding, which counts over the length)
        [p.dot(z) / z.norm_squared(), self.axis_off(other, v)]
    }

    /// [`axis_off`] of the place at height `v` of `other`'s axis from this one.
    fn axis_off(&self, other: &Self, v: Ivl) -> Ivl {
        axis_off((self.axes.o, self.axes.z), (other.axes.o, other.axes.z), v)
    }

    /// The heights of its extent that `other`'s axis runs along too, between the feet of `other`'s
    /// ends: those that surely are, and those that may be, which differ by what the feet round.
    /// `None` where none surely is, or where the two do not run along each other.
    fn shared_heights(&self, other: &Self) -> Option<[[f64; 2]; 2]> {
        let along = other.axes.z.dot(self.axes.z);
        if along.abs() < 0.5 {
            return None;
        }
        let [v, w] = other.heights.map(|v| self.foot(other, Ivl::from(v))[0]);
        let (low, high) = if along < 0.0 { (w, v) } else { (v, w) };
        let [p, q] = self.heights;
        let sure = [p.max(low.hi), q.min(high.lo)];
        (sure[0] < sure[1]).then_some([sure, [p.max(low.lo), q.min(high.hi)]])
    }

    /// A cylinder of radius `r` over the heights `on` and `room` past them, as far as it goes.
    fn cut_to(&self, on: [f64; 2], room: f64, r: f64) -> Self {
        let [p, q] = self.heights;
        let heights = [p.max(on[0] - room), q.min(on[1] + room)];
        Self {
            heights,
            along: heights,
            reach: heights[0].abs().max(heights[1].abs()) + r,
            ..*self
        }
    }

    /// The point `(rho, height)` a cone's meridian is read from: where its reference radius `r`
    /// is, but the narrow end of its extent where `r` is large ([`FAR_REFERENCE`]). A flat cone
    /// far from its reference circle has walls of ordinary size, and a crossing there read from
    /// that circle is `r` less a number as large: at 1e11 it was 3.6e-5 off. The radius at the end
    /// is formed without that loss.
    fn start(&self, r: f64, k: f64) -> [f64; 2] {
        if r < FAR_REFERENCE {
            return [r, 0.0];
        }
        let rho = |h: f64| {
            let (fall, lost) = two_prod(k, h);
            let (sum, rest) = two_sum(r, fall);
            [sum + (rest + lost), h]
        };
        let [p, q] = self.heights.map(rho);
        let narrow = if q[0].abs() < p[0].abs() { q } else { p };
        if narrow[0].abs() < r {
            narrow
        } else {
            [r, 0.0]
        }
    }

    /// Its meridian in an axis's half-plane, its own axis at height `h0` there and running
    /// `dir` (`+-1`) times that axis.
    fn meridian(&self, h0: f64, dir: f64) -> Meridian {
        let [t0, t1] = self.heights.map(|t| h0 + dir * t);
        let heights = [t0.min(t1), t0.max(t1)];
        match self.form {
            Form::Cylinder { r } => Meridian::Line {
                p: Point2::new(r, h0),
                u: Vec2::new(0.0, 1.0),
                apex: None,
                heights,
            },
            Form::Cone { r, k } => {
                // rho = r + k dir (h - h0), run towards rho growing.
                let ks = k * dir;
                let n = fmath::hypot(1.0, ks);
                let [rho, h] = self.start(r, k);
                Meridian::Line {
                    p: Point2::new(rho, h0 + dir * h),
                    u: Vec2::new(ks.abs() / n, ks.signum() / n),
                    apex: Some(Point2::new(0.0, h0 - r / ks)),
                    heights,
                }
            }
            Form::Sphere { r } => Meridian::Circle {
                c: Point2::new(0.0, h0),
                r,
                contact: false,
            },
            Form::Torus { big, small } => Meridian::Circle {
                c: Point2::new(big, h0),
                r: small,
                contact: true,
            },
        }
    }
}

/// A meridian in the half-plane `(rho, h)`, a line with its extent's heights.
#[derive(Clone, Copy, Debug)]
enum Meridian {
    /// The line through `p` along the unit `u` (`rho` growing along it); a cone's is the
    /// ray from its apex.
    Line {
        p: Point2,
        u: Vec2,
        apex: Option<Point2>,
        heights: [f64; 2],
    },
    /// The circle about `c` of radius `r`: a ball's (`contact` false) or a torus's tube
    /// (`contact` true, module docs).
    Circle { c: Point2, r: f64, contact: bool },
}

impl Meridian {
    /// How far the point `q` stands off it, at most, with what storing it rounds: not a number
    /// where that is not bounded.
    fn off(&self, q: Point2) -> f64 {
        let from = |p: Point2| [Ivl::difference(q.x, p.x), Ivl::difference(q.y, p.y)];
        let size = |p: Point2| p.x.abs() + p.y.abs();
        match *self {
            Self::Line { p, u, .. } => {
                let [x, y] = from(p);
                // `u` is a unit vector to a few roundings, which count over the length from `p`
                (y.times_point(u.x) - x.times_point(u.y)).mag()
                    + 8.0 * f64::EPSILON * (x.mag() + y.mag())
                    + f64::EPSILON * size(p)
            }
            Self::Circle { c, r, .. } => {
                let [x, y] = from(c);
                ((x.square() + y.square()).sqrt() - Ivl::from(r)).mag() + f64::EPSILON * size(c)
            }
        }
    }
}

/// Where two meridians meet.
pub(super) enum Meet {
    /// They are one, within the tolerance.
    Coincident,
    /// At these points of the half-plane (none: apart by more than the slack).
    Points(Vec<(Point2, Contact)>),
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// The meeting of two meridians within `tol`; `None` for an answer between `tol` and
/// `slack` (module docs).
fn meet(m1: &Meridian, m2: &Meridian, tol: f64, slack: f64, depth: Depth) -> Option<Meet> {
    match (*m1, *m2) {
        (
            Meridian::Line {
                p: p1,
                u: u1,
                apex: a1,
                heights: h1,
            },
            Meridian::Line {
                p: p2,
                u: u2,
                apex: a2,
                heights: h2,
            },
        ) => lines([p1, p2], [u1, u2], [a1, a2], [h1, h2], tol, slack),
        (Meridian::Line { p, u, apex, .. }, Meridian::Circle { c, r, contact })
        | (Meridian::Circle { c, r, contact }, Meridian::Line { p, u, apex, .. }) => {
            line_circle(p, u, apex, c, r, contact, tol, slack)
        }
        (Meridian::Circle { c: c1, r: r1, .. }, Meridian::Circle { c: c2, r: r2, .. }) => {
            circles(c1, r1, c2, r2, tol, slack, depth).map(|m| match m {
                // Two spheres' meridians are mirror images across the axis: one circle, not
                // two.
                Meet::Points(mut found) if found.len() == 2 => {
                    found.retain(|(q, _)| q.x >= -tol);
                    Meet::Points(found)
                }
                other => other,
            })
        }
    }
}

/// Whether two meridians are one within `tol` ([`meet`]'s [`Meet::Coincident`]).
fn one_within(m1: &Meridian, m2: &Meridian, tol: f64) -> bool {
    // Only coincidence is asked: no lens is read, so its depth rule is immaterial.
    matches!(meet(m1, m2, tol, tol, Depth::Reach), Some(Meet::Coincident))
}

/// Whether two walls that are lines in the meridian plane are proved more than `slack` apart over
/// the heights both extents share, one on the same side of the other all along: their gap is
/// linear in the height, so its two ends tell. `b`'s place along `a`'s axis, the ends of the shared
/// heights (each `moved` further either way, for the snap) and both radii there are enclosed from
/// the numbers as stored: a height rounded to where the other wall's origin puts it may be the far
/// side of a crossing. `false` for any other pair, and where it is not proved.
fn clear(a: &Revolution, b: &Revolution, slack: f64, moved: f64) -> bool {
    let line = |w: &Revolution| match w.form {
        Form::Cylinder { r } => Some((r, 0.0)),
        Form::Cone { r, k } => Some((r, k)),
        _ => None,
    };
    let (Some((ra, ka)), Some((rb, kb))) = (line(a), line(b)) else {
        return false;
    };
    let (o, c, z) = (a.axes.o, b.axes.o, a.axes.z);
    let up = Ivl::difference(c.x, o.x).times_point(z.x)
        + Ivl::difference(c.y, o.y).times_point(z.y)
        + Ivl::difference(c.z, o.z).times_point(z.z);
    // (the axis is stored a unit vector to a rounding, which counts over the length)
    let up = up / (Ivl::from(z.x).square() + Ivl::from(z.y).square() + Ivl::from(z.z).square());
    let dir = b.axes.z.dot(z).signum();
    let mine = a.heights.map(Ivl::from);
    let [p, q] = b.heights.map(|t| up + Ivl::from(dir * t));
    let other = if dir < 0.0 { [q, p] } else { [p, q] };
    let grown = Ivl::new(-moved, moved);
    let low = Ivl::new(mine[0].lo.max(other[0].lo), mine[0].hi.max(other[0].hi)) + grown;
    let high = Ivl::new(mine[1].lo.min(other[1].lo), mine[1].hi.min(other[1].hi)) + grown;
    // square to the walls, by the smaller cosine
    let square = 1.0 / fmath::hypot(1.0, ka.abs().max(kb.abs()));
    let gaps = [low, high].map(|h| {
        let of_a = Ivl::from(ra) + h.times_point(ka);
        let of_b = Ivl::from(rb) + (h - up).times_point(dir * kb);
        (of_a - of_b).times_point(square * (1.0 - 1e-12))
    });
    gaps.iter().all(|g| g.is_finite())
        && (gaps.iter().all(|g| g.lo > slack) || gaps.iter().all(|g| g.hi < -slack))
}

/// Two lines: one over the heights both extents share, or crossing at a point.
fn lines(
    [p1, p2]: [Point2; 2],
    [u1, u2]: [Vec2; 2],
    [a1, a2]: [Option<Point2>; 2],
    [h1, h2]: [[f64; 2]; 2],
    tol: f64,
    slack: f64,
) -> Option<Meet> {
    // The heights both extents share (a point when they only touch within the tolerance).
    let (lo, hi) = (h1[0].max(h2[0]), h1[1].min(h2[1]));
    if lo - hi > slack {
        return Some(Meet::Points(Vec::new()));
    }
    // Each line's rho at a height (no line here is level: its u has a height).
    let rho = |p: Point2, u: Vec2, h: f64| p.x + u.x * (h - p.y) / u.y;
    // The lines' gap at a height, square to them: a point of one line is its rho gap times the
    // other's `|u.y|` (the cosine of its half angle) from that line, so the larger cosine
    // bounds both ways. A cone wall or gap is as thick as it stands square to the wall, as a
    // flat one and a cylinder's (`u.y` 1) are (D138, PF8382; PF5236 read the radii's
    // difference, the pin's `coaxial_cones_agree`, and kept a wall 0.71 of the tolerance
    // thick at 45 degrees).
    let square = u1.y.abs().max(u2.y.abs());
    let gap = |h: f64| (rho(p1, u1, h) - rho(p2, u2, h)).abs() * square;
    // One line over both extents' heights, end to end (the gap is linear in the height, so
    // its ends bound it): one cylinder or one cone, the same apex and half angle within the
    // tolerance over each extent, decided before any crossing is looked for. The crossing of
    // two lines this close is rounding (PF2605: two copies of one cone, half angles 9e-16
    // apart, crossed at their shared height in one order and not the other).
    let (below, above) = (h1[0].min(h2[0]), h1[1].max(h2[1]));
    if gap(below) <= tol && gap(above) <= tol {
        return Some(Meet::Coincident);
    }
    let one = gap(lo.min(hi)) <= tol && gap(lo.max(hi)) <= tol;
    let c = cross(u1, u2);
    let x = (c != 0.0).then(|| p1 + u1 * (cross(p2 - p1, u2) / c));
    // One line over the shared heights; when those are a point, unless the lines cross
    // there (two cones' nappes meeting at their apexes).
    let crossing_there = |x: Point2| x.y >= lo.min(hi) - tol && x.y <= lo.max(hi) + tol;
    if one && (hi - lo > tol || !x.is_some_and(crossing_there)) {
        return Some(Meet::Coincident);
    }
    let Some(x) = x else {
        // Parallel and apart, by the gap that says whether they are one: read by two measures,
        // a pair between them was neither one nor apart, and the general intersector searched
        // two cones that never meet for their crossing (PF8381: minutes a union).
        // It is their distance in space, so what the snap moved comes off it as it is.
        let apart = gap(lo.min(hi)).min(gap(lo.max(hi)));
        return (apart > slack).then(|| Meet::Points(Vec::new()));
    };
    if x.x >= -tol {
        return Some(Meet::Points(vec![(x, Transversal)]));
    }
    // Crossing behind both apexes (two cones): the rays diverge from there, so they come
    // nearest at an apex.
    let from = |a: Option<Point2>, p: Point2, u: Vec2| a.map(|a| cross(a - p, u).abs());
    let near = from(a1, p2, u2)
        .into_iter()
        .chain(from(a2, p1, u1))
        .fold(f64::INFINITY, f64::min);
    (near > slack).then(|| Meet::Points(Vec::new()))
}

/// A line and a circle: two crossings, a touch, or none. With `contact`, a line no deeper
/// than `tol` into the circle is one touch; without, it is one only when its two crossings
/// lie within `tol` of each other (module docs).
#[allow(clippy::too_many_arguments)]
pub(super) fn line_circle(
    p: Point2,
    u: Vec2,
    apex: Option<Point2>,
    c: Point2,
    r: f64,
    contact: bool,
    tol: f64,
    slack: f64,
) -> Option<Meet> {
    let t0 = (c - p).dot(u);
    let foot = p + u * t0;
    let dist = cross(u, c - p).abs();
    let mut found = Vec::new();
    if dist > r {
        let g = dist - r;
        if g > slack {
            return Some(Meet::Points(Vec::new()));
        }
        if g > tol {
            return None;
        }
        found.push((foot, Tangent));
    } else {
        let half = ((r - dist) * (r + dist)).sqrt();
        let (q0, q1) = (p + u * (t0 - half), p + u * (t0 + half));
        // For a ball, the pin's reading: one touch where the crossings are one point within
        // the tolerance, or where the foot lies on the circle more nearly than the crossings
        // found do (the depth is rounding).
        let one = contact || 2.0 * half <= tol || r - dist < ((q0 - c).length() - r).abs();
        if r - dist <= tol && one {
            // The line no deeper than the tolerance into the circle: one touch.
            found.push((foot, Tangent));
        } else {
            found.push((q0, Transversal));
            found.push((q1, Transversal));
        }
    }
    found.retain(|(q, _)| q.x >= -tol);
    if !found.is_empty() {
        return Some(Meet::Points(found));
    }
    // Every crossing on the cone's far side of its apex: the ray's nearest point to the
    // centre is past the circle, or this is no answer.
    let a = apex?;
    let t = (c - a).dot(u).max(0.0);
    let near = (c - (a + u * t)).length() - r;
    (near > slack).then(|| Meet::Points(Vec::new()))
}

/// How deep a lens between two crossing circles may be and still read as one touch: only
/// where its depth is proved under the document's zone (the 12-12 point touch-vs-crossing
/// ruling and its PF3404 clarification; PF6232). A lens at the zone or deeper is a true
/// crossing (12-10 (e): nothing at or above the resolution is removed), and so is one whose
/// bound straddles the zone. The search reach the caller's `tol` carries (the zone, the
/// operands' accuracies and the rounding of their copies) decides only what is apart or one;
/// past the zone it never makes a crossing a touch (two cylinders overlapping by the zone,
/// acid-4 stage 4, are one solid).
#[derive(Clone, Copy, Debug)]
pub(super) enum Depth {
    /// Under the document's zone, proved.
    Zone {
        /// The document's zone (its resolution).
        zone: f64,
        /// How far the circles as given may stand from the surfaces' own cuts: the rounding
        /// of placing them in the plane, and a snap's move of the meridians.
        moved: f64,
        /// How far later readings of the pair, off copies of it, may round: a lens under the zone by
        /// less is a crossing. Half the zone at most: a thinner lens is a touch however far out the pair
        /// stands (`f64::min` with half the zone, in [`Depth::under`]).
        copies: f64,
    },
    /// Within the search reach the caller's `tol` carries, as before PF6232: the sloped
    /// walls of [`parallel_walls`](super::quadric), whose lens tapers to the zone at an end
    /// of their common extent (a tool's foot on a cone's wall the zone in), where the zone's
    /// crossing would be a point of no extent the general intersector cannot trace. Its own
    /// row, with the other `<= tol` depth predicates.
    Reach,
}

impl Depth {
    /// Whether a lens computed `depth` deep, from circles whose radii, centres' distance and
    /// centres' distances from the plane's origin sum to `scale`, reads as one touch: for
    /// [`Depth::Zone`] where it is proved thinner than the zone. The depth is `r1 + r2 - d`
    /// or `d - |r1 - r2|`, `d` the length of the centres' difference: the difference rounds
    /// each coordinate by a unit in the last place of the centres' sizes, the length by
    /// three more of `d`, and the sum by two of its terms, all within `gamma(8)` of `scale`.
    /// `moved` is added whole, and `copies` up to half the zone. For [`Depth::Reach`], where it is
    /// within `tol`.
    pub(super) fn under(self, depth: f64, scale: f64, tol: f64) -> bool {
        match self {
            Self::Zone {
                zone,
                moved,
                copies,
            } => depth + gamma(8) * scale + moved < zone - copies.min(0.5 * zone),
            Self::Reach => depth <= tol,
        }
    }
}

/// Two circles in a plane: coincident, apart, a touch, or two crossings on their radical
/// line (the half-chord by Heron's product of the gaps, after the pin's WR-79). Two meridians
/// and two parallel cylinders' cross-sections alike. A gap up to `tol` is a touch; a lens
/// between crossing circles is one only where `depth` proves it thinner than the zone. `None`
/// too where neither is proved: a depth within its own rounding, not proved under the zone,
/// is no two crossings.
pub(super) fn circles(
    c1: Point2,
    r1: f64,
    c2: Point2,
    r2: f64,
    tol: f64,
    slack: f64,
    depth: Depth,
) -> Option<Meet> {
    let v = c2 - c1;
    let d = v.length();
    let dr = (r1 - r2).abs();
    if d + dr <= tol {
        return Some(Meet::Coincident);
    }
    let none = Some(Meet::Points(Vec::new()));
    if d == 0.0 {
        return if dr > slack { none } else { None };
    }
    let u = v / d;
    let at = |s: f64| c1 + u * s;
    let touch = |s: f64| Some(Meet::Points(vec![(at(s), Tangent)]));
    let out = r1 + r2 - d;
    let inn = d - dr;
    if out < 0.0 {
        // Apart: the touch halfway across the gap.
        return if -out > slack {
            none
        } else if -out <= tol {
            touch(0.5 * (d + r1 - r2))
        } else {
            None
        };
    }
    if inn < 0.0 {
        // One inside the other: the touch on the far side of the smaller from the larger's
        // centre.
        return if -inn > slack {
            none
        } else if -inn <= tol {
            touch(if r1 >= r2 {
                0.5 * (r1 + d + r2)
            } else {
                0.5 * (d - r2 - r1)
            })
        } else {
            None
        };
    }
    // Crossing: the lens between them (`out` across the overlap, `inn` across the gap of one
    // nearly inside the other) is one touch only where it is proved thinner than the zone
    // ([`Depth`]); at the zone or deeper, or where its bound straddles the zone, the two
    // crossings stand.
    let scale = r1 + r2 + d + c1.to_vec().length() + c2.to_vec().length();
    if out <= inn && depth.under(out, scale, tol) {
        return touch(0.5 * (d + r1 - r2));
    }
    if depth.under(inn, scale, tol) {
        return touch(if r1 >= r2 {
            0.5 * (r1 + d + r2)
        } else {
            0.5 * (d - r2 - r1)
        });
    }
    if out.min(inn) <= gamma(8) * scale {
        return None;
    }
    let x = 0.5 * (d + (r1 - r2) * (r1 + r2) / d);
    // The radii's difference first: `d` added to a radius before the other is taken off keeps only
    // what of it stands above the radius's last place (two walls of 5000 mm, 1.2e-5 apart, had
    // their crossings 1.8e-4 off both).
    let half = (out * (d + r1 + r2) * (d - (r1 - r2)) * (d + (r1 - r2))).sqrt() / (2.0 * d);
    let w = Vec2::new(-u.y, u.x) * half;
    Some(Meet::Points(vec![
        (at(x) - w, Transversal),
        (at(x) + w, Transversal),
    ]))
}

/// How `b`'s angle about `a`'s axis maps: `b`'s `u` at `a`'s `x` is `turn (x - phi)`, `phi`
/// the angle of `b`'s x in `a`'s frame and `turn` the sign of their frames' z against each
/// other (STEP's `u` runs from a frame's x to its y).
fn around(a: &Revolution, b: &Revolution) -> Map1 {
    let (xa, ya, xb, yb) = (a.axes.x, a.axes.y, b.axes.x, b.axes.y);
    Map1 {
        s: xb.cross(yb).dot(xa.cross(ya)).signum(),
        shift: fmath::atan2(xb.dot(ya), xb.dot(xa)),
        turns: true,
    }
}

/// The overlap of two coincident patches from the pieces of their `v` (`vs`, `along` its
/// map) and the distances from the axis those keep (`rho`: least and most), the angle
/// clipped with `slack` (module docs of [`super::overlap`]). `by_pieces` where `rho` bounds
/// each piece of `v` it is given, tighter as the piece narrows (a sphere's: [`polar`] may
/// read the pair piece by piece); a `rho` that reads the same bounds for every piece (a
/// torus's) gains nothing from the pieces.
fn overlap(
    pair: [(&Surface, &Revolution); 2],
    vs: Option<Vec<Span1>>,
    rho: impl Fn(&[Span1]) -> (f64, f64),
    tol: f64,
    slack: f64,
    by_pieces: bool,
) -> Closed<Intersection> {
    let [(a, ra), (b, rb)] = pair;
    let sides = Sides::new(ra, rb, tol, slack - tol);
    // What the readings below leave open: the patches' least distance, where it is known.
    let nearest = || sides.nearest(a, b).unwrap_or(Closed::General);
    let Some(vs) = vs else {
        return nearest();
    };
    // The gaps in the two coordinates are read apart from each other and from the surfaces'
    // own distance: nothing is shared only where every two points are proved apart in space.
    let nothing = || {
        if sides.all_missed() {
            Closed::Solved(Intersection::Empty)
        } else {
            nearest()
        }
    };
    if vs.is_empty() {
        return nothing();
    }
    // The angle's reading over `v` pieces `vs` (`Reading`): the bounds the overlap reads
    // over all of `v` ([`apart_angle`], a touch within `tol / rho_max`), or the chords
    // [`polar`] reads piece by piece.
    let u_spans = |vs: &[Span1], reading: Reading| {
        let (rho_min, rho_max) = rho(vs);
        let (touch, apart) = match reading {
            Reading::Whole => (
                if rho_max > 0.0 {
                    tol / rho_max
                } else {
                    f64::INFINITY
                },
                apart_angle(rho_min, slack),
            ),
            Reading::Chord => (chord_angle(tol, rho_max), chord_angle(slack, rho_min)),
            Reading::Last => (chord_angle(tol, rho_min), chord_angle(slack, rho_min)),
        };
        spans(ra.around, rb.around, around(ra, rb), touch, apart)
    };
    // The angle and `v` are each read with the whole tolerance, and the surfaces may stand
    // apart within it besides: a side is told only where all of that together is within it.
    let read: Vec<(Span1, Span1)> = match u_spans(&vs, Reading::Whole) {
        Some(us) if us.is_empty() => return nothing(),
        Some(us) => us
            .iter()
            .flat_map(|&u| vs.iter().map(move |&v| (u, v)))
            .collect(),
        None if !by_pieces => return Closed::General,
        None => match polar(&vs, u_spans) {
            Some(by_v) if by_v.is_empty() => return nothing(),
            Some(by_v) => by_v
                .into_iter()
                .flat_map(|(us, v)| us.into_iter().map(move |u| (u, v)))
                .collect(),
            None => return Closed::General,
        },
    };
    let mut told = Vec::new();
    for (u, v) in read {
        match sides.judge(&u, &v) {
            Side::Told => match rectangles(a, b, &[u], &[v]) {
                Some(piece) => told.extend(piece),
                None => return Closed::General,
            },
            Side::Missed => {}
            Side::Unsure => return nearest(),
        }
    }
    if !told.is_empty() {
        return Closed::Solved(Intersection::Coincident(told));
    }
    nothing()
}

/// Whether two coincident patches meet at a piece of their overlap.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    /// The two paired points are within the tolerance all along it.
    Told,
    /// Every two points of the patches there are farther apart than the tolerance.
    Missed,
    /// Neither is proved.
    Unsure,
}

/// The most parts a side is read in for its greatest distance ([`Sides::told`]).
const SIDE_PARTS: u32 = 1024;

/// The largest angle [`Sides::nearest`] reads, about ten turns: past it an angle's own rounding
/// counts, and far past it [`lifts`] could not step from one turn to the next.
const MOST_ANGLE: f64 = 64.0;

/// The rounding of a distance read between two surfaces on one axis.
fn rounding(a: &Revolution, b: &Revolution) -> f64 {
    64.0 * f64::EPSILON * ((b.axes.o - a.axes.o).length() + a.reach + b.reach)
}

/// The pieces of no width of two coincident patches on one axis, judged by the distance in
/// space that the axes' snap, the meridians' difference and the gaps in both coordinates make
/// together.
struct Sides<'a> {
    a: &'a Revolution,
    b: &'a Revolution,
    /// The angle's map, and `v`'s.
    maps: [Map1; 2],
    tol: f64,
    /// The bound on the snap of `b`'s axis onto `a`'s.
    delta: f64,
    /// The rounding of a distance read here.
    rounding: f64,
}

impl<'a> Sides<'a> {
    fn new(a: &'a Revolution, b: &'a Revolution, tol: f64, delta: f64) -> Self {
        let line = !matches!(a.form, Form::Sphere { .. } | Form::Torus { .. });
        let along = Map1 {
            s: b.axes.z.dot(a.axes.z).signum(),
            shift: if line {
                on_axis(&a.axes, b.axes.o).0
            } else {
                0.0
            },
            turns: matches!(a.form, Form::Torus { .. }),
        };
        Self {
            a,
            b,
            maps: [around(a, b), along],
            tol,
            delta,
            rounding: rounding(a, b),
        }
    }

    fn judge(&self, u: &Span1, v: &Span1) -> Side {
        if (u.width() > 0.0 && v.width() > 0.0) || self.told(u, v) {
            Side::Told
        } else if self.missed(u, v) {
            Side::Missed
        } else {
            Side::Unsure
        }
    }

    /// Whether the paired points are within the tolerance all along the side.
    ///
    /// Paired points run along it at one rate, on two lines or on two circles, so with `t` the
    /// angle (0 on lines) their difference is `D = C + E cos t + F sin t`, `C` the circles'
    /// centres' difference, and `D'' = C - D`. Between samples `h` apart it is off its chord
    /// by at most `h^2 / 8` of the greatest `|D''|`, so with `S` the greatest sampled `|D|` and
    /// `q = h^2 / 8`, `|D| <= (S + q |C|) / (1 - q)`.
    fn told(&self, u: &Span1, v: &Span1) -> bool {
        let limit = self.tol + self.rounding;
        let mix = |[x, y]: [f64; 2], t: f64| x + (y - x) * t;
        let apart = self.b.axes.o - self.a.axes.o;
        let at = |t: f64| {
            (apart + from_origin(self.b, mix(u.b, t), mix(v.b, t))
                - from_origin(self.a, mix(u.a, t), mix(v.a, t)))
            .length()
        };
        let (sweep, centres) = if u.width() > 0.0 {
            let axis = |r: &Revolution, v: f64| r.axes.z * profile(r, v)[1];
            let c = apart + axis(self.b, v.b[0]) - axis(self.a, v.a[0]);
            (u.width(), c.length())
        } else {
            let centre = |r: &Revolution, u: f64| match r.form {
                Form::Torus { big, .. } => outward(r, u) * big,
                _ => Vec3::ZERO,
            };
            match self.a.form {
                Form::Cylinder { .. } | Form::Cone { .. } => (0.0, 0.0),
                Form::Sphere { .. } | Form::Torus { .. } => {
                    let c = apart + centre(self.b, u.b[0]) - centre(self.a, u.a[0]);
                    (v.width(), c.length())
                }
            }
        };
        let mut most = at(0.0).max(at(1.0));
        let mut parts = 1_u32;
        loop {
            if most.is_nan() || most > limit {
                return false;
            }
            let h = sweep / f64::from(parts);
            let q = 0.125 * h * h;
            if q < 0.5 && (most + q * centres) / (1.0 - q) <= limit {
                return true;
            }
            if parts >= SIDE_PARTS {
                return false;
            }
            parts *= 2;
            for i in (1..parts).step_by(2) {
                most = most.max(at(f64::from(i) / f64::from(parts)));
            }
        }
    }

    /// Whether every two points of the patches are proved farther apart than the tolerance
    /// where the pieces `u` and `v` pair them. At distances `r`, `s` from the axis and an angle
    /// `g` apart round it, two points are apart by the square root of the square of their
    /// distance in the meridian plane plus `4 r s sin^2(g / 2)`, less what the snap moved.
    ///
    /// Suppose two points `x` of the first and `y` of the second are within `limit`. With `b`
    /// on `a`'s axis they are within `reach = limit + delta`, in the meridian plane too. They
    /// need not lie on the pieces, but they lie near them, and `r`, `s` and the meridians'
    /// distance are bounded over all the places they can be:
    /// - Lines: `x` and `y` are within `reach` in height. At each end of the piece one of the
    ///   patches stops, so where one point's height is past that end the other's is not: both
    ///   are within `reach` of the piece in height, whatever the slopes, and on their own
    ///   patches ([`Self::heights`]).
    /// - Circles of radii `p` and `q`, centres `off` apart: with the second moved onto the
    ///   first's centre the points are within `reach + off`, and their angles `d` apart, where
    ///   `2 sqrt(p q) sin(d / 2) <= reach + off`. An end of the piece lies between them, so
    ///   `x` is within `2 p sin(d / 2) <= sqrt(p / q) (reach + off)` of it, and no nearer the
    ///   axis than it by more; `y` likewise with `q / p`.
    fn missed(&self, u: &Span1, v: &Span1) -> bool {
        let limit = self.tol * (1.0 + 1e-6) + self.rounding;
        let reach = limit + self.delta;
        let round = 2.0 * self.nearest_axis(v, reach) * fmath::sin(0.5 * gap(self.maps[0], u));
        fmath::hypot(self.in_plane(v, reach), round) - self.delta > limit
    }

    /// Whether the patches are proved apart at every place their coordinates come together.
    fn all_missed(&self) -> bool {
        let [round, along] = self.maps;
        let vs = lifts(self.a.along, self.b.along, along);
        lifts(self.a.around, self.b.around, round)
            .iter()
            .all(|(_, u)| vs.iter().all(|(_, v)| self.missed(u, v)))
    }

    /// Two cylinders' walls whose heights or angles leave a gap, by their least distance: nothing
    /// where its lower bound ([`Self::at_least`]) is past the tolerance, else a piece of no width
    /// where a place is within it ([`Self::told`], [`Self::closest`]). `None` where neither is shown
    /// (axes that lean leave open what the lean slides, a gap in the angle what the snap moves,
    /// a part of a turn the places it does not hold), where the walls may cross, and for any other
    /// surfaces.
    ///
    /// Not for cones: the place of one nearest the other is a foot on a slanted line, rounded to a
    /// height. The distance there is no lower bound: on a cone all but flat the next number up is
    /// 1e-4 further out, and walls 5e-6 apart were `Empty`. A cone's radius runs besides, so side by
    /// side in height the two may cross between their ends.
    ///
    /// [`Self::told`] and [`Self::missed`] ask whether the paired points are within the
    /// tolerance all along a side, and whether every two points are apart by the whole snap
    /// besides. Between the two lie walls about the tolerance apart (PF10175: two holes' walls on
    /// one axis, 1e-5 and a rounding apart) and walls on axes a little apart, within the
    /// tolerance along a part of their rims only.
    ///
    /// The bound is asked to pass the tolerance by half the rounding, more than its own error,
    /// and a place may stand past it by the rounding, as [`Self::told`]'s: so walls the snap does
    /// not move are always one or the other. Where the distance is the tolerance to the rounding
    /// both answers hold, and it is the touch.
    fn nearest(&self, a: &Surface, b: &Surface) -> Option<Closed<Intersection>> {
        let (Form::Cylinder { r }, Form::Cylinder { r: s }) = (self.a.form, self.b.form) else {
            return None;
        };
        let [round, along] = self.maps;
        // The heights they share, or the two ends that face each other.
        let (_, v) = lifts(self.a.along, self.b.along, along)
            .into_iter()
            .next()?;
        let angles = self.angles();
        if angles.is_nan() || angles > MOST_ANGLE {
            return None;
        }
        let us = lifts(self.a.around, self.b.around, round);
        // Walls side by side may cross: not a question of their distance.
        if v.width() > 0.0 && us.iter().any(|(_, u)| u.width() > 0.0) {
            return None;
        }
        let bar = self.tol + 0.5 * self.rounding;
        let mut apart = true;
        for (_, u) in &us {
            apart &= self.at_least([r, s], u, &v)? > bar;
        }
        if apart {
            return Some(Closed::Solved(Intersection::Empty));
        }
        let mut told = Vec::new();
        for (_, u) in &us {
            if self.told(u, &v) {
                told.extend(rectangles(a, b, &[*u], &[v])?);
            }
        }
        if told.is_empty() {
            let (_, u) = us
                .iter()
                .filter(|(_, u)| u.width() > 0.0)
                .filter_map(|(_, u)| self.closest([r, s], u, &v))
                .filter(|(d, _)| *d <= self.tol + self.rounding)
                .min_by(|(p, _), (q, _)| p.total_cmp(q))?;
            told = rectangles(a, b, &[u], &[v])?;
        }
        Some(Closed::Solved(Intersection::Coincident(told)))
    }

    /// The size of the angles a gap round the axis is read from: both patches', and the shift
    /// between their frames (its rounding is an angle's of order 1 however small it is).
    fn angles(&self) -> f64 {
        let most = |[p, q]: [f64; 2]| p.abs().max(q.abs());
        most(self.a.around) + most(self.b.around) + self.maps[0].shift.abs() + 1.0
    }

    /// A lower bound on the distance of two cylinders' walls, of radii `r` and `s`, whose angles
    /// come together at `u` and whose heights do at `v`. `None` where they are not shown to lie on two
    /// sides of a height, a radius or an angle: they may cross, as walls on axes square to each other
    /// do, however near one place of each is.
    ///
    /// The snap moves a wall's points less along the axis than across it ([`shared`]), so each is
    /// taken off its own part: on parallel axes the gap in the heights is the walls' own. The walls
    /// are on two sides only where that holds past the rounding of the reading.
    fn at_least(&self, [r, s]: [f64; 2], u: &Span1, v: &Span1) -> Option<f64> {
        let turn = (gap(self.maps[0], u) - 4.0 * f64::EPSILON * self.angles()).max(0.0);
        let lean = (self.b.axes.z - self.a.axes.z * self.maps[1].s).length();
        let far = self.b.along[0].abs().max(self.b.along[1].abs());
        // (as [`shared`] bounds the two; the lean moves a rim's point across the axis by its own
        // foreshortening and the frame's, `lean^2` of the radius, twice that for any lean)
        let wall = axes_apart(self.a, self.b) + 2.0 * lean * lean * s;
        let slide = lean * s + 0.5 * lean * lean * far;
        let chord = 2.0 * (r * s).sqrt() * fmath::sin(0.5 * turn);
        let (across, up) = (
            fmath::hypot(r - s, chord) - wall,
            gap(self.maps[1], v) - slide,
        );
        (across.max(up) > self.rounding).then(|| fmath::hypot(across.max(0.0), up.max(0.0)))
    }

    /// The least distance from `a`'s wall at the height of `v` to a point of `b`'s, over the
    /// angles `u` both have, and the angles it is at. Asked at the ends of `u` and where `b`'s
    /// axis stands off or leans from `a`'s: the most, the least, and where the two walls cross.
    /// Each is the distance of two points of the walls, so never less than the walls' own.
    fn closest(&self, [r, s]: [f64; 2], u: &Span1, v: &Span1) -> Option<(f64, Span1)> {
        let apart = self.b.axes.o - self.a.axes.o;
        let angle = |r: &Revolution, d: Vec3| fmath::atan2(d.dot(r.axes.y), d.dot(r.axes.x));
        // `x` moved by whole turns to the piece `[p, q]`, and kept on it.
        let onto = |x: f64, [p, q]: [f64; 2]| {
            let (lo, hi) = (p.min(q), p.max(q));
            let mid = 0.5 * (lo + hi);
            (x - TAU * ((x - mid) / TAU).round()).clamp(lo, hi)
        };
        let centre = apart + self.b.axes.z * v.b[0];
        let off = centre - self.a.axes.z * centre.dot(self.a.axes.z);
        let lean = self.b.axes.z - self.a.axes.z * self.maps[1].s;
        let (toward, over) = (angle(self.a, off), angle(self.a, lean));
        let level = off.length();
        let half = if level > 0.0 {
            fmath::acos(((r - s) / level).clamp(-1.0, 1.0))
        } else {
            0.0
        };
        let half_turn = 0.5 * TAU;
        [
            u.a[0],
            u.a[1],
            toward,
            toward + half_turn,
            toward + half,
            toward - half,
            over,
            over + half_turn,
        ]
        .into_iter()
        .map(|x| {
            let x = onto(x, u.a);
            let p = from_origin(self.a, x, v.a[0]) - apart;
            let y = onto(angle(self.b, p), u.b);
            let d = (p - from_origin(self.b, y, v.b[0])).length();
            let at = Span1 {
                a: [x; 2],
                b: [y; 2],
            };
            (d, at)
        })
        .min_by(|(p, _), (q, _)| p.total_cmp(q))
    }

    /// How far the two circles' centres are apart in the meridian plane (0 but on tori).
    fn centres(&self) -> f64 {
        match (self.a.form, self.b.form) {
            (Form::Torus { big, .. }, Form::Torus { big: c, .. }) => {
                fmath::hypot(big - c, on_axis(&self.a.axes, self.b.axes.o).0)
            }
            _ => 0.0,
        }
    }

    /// The heights of `r`'s own patch within `reach` of the piece `s` of them.
    fn heights(r: &Revolution, [p, q]: [f64; 2], reach: f64) -> [f64; 2] {
        let [lo, hi] = r.along;
        [
            (p.min(q) - reach).clamp(lo, hi),
            (p.max(q) + reach).clamp(lo, hi),
        ]
    }

    /// The least distance from the axis of a point of either surface that another of the other
    /// is within `reach` of across `v` ([`Self::missed`]).
    fn nearest_axis(&self, v: &Span1, reach: f64) -> f64 {
        let ends = |r: &Revolution, [p, q]: [f64; 2]| {
            let (x, y) = (profile(r, p)[0], profile(r, q)[0]);
            // (a cone's two nappes)
            if x * y <= 0.0 {
                0.0
            } else {
                x.abs().min(y.abs())
            }
        };
        let least = |r: &Revolution, s: [f64; 2]| match r.form {
            Form::Torus { big, small } if s[0] != s[1] => (big - small).max(0.0),
            Form::Sphere { .. } | Form::Torus { .. } => ends(r, s),
            Form::Cylinder { .. } | Form::Cone { .. } => ends(r, Self::heights(r, s, reach)),
        };
        let on_piece = least(self.a, v.a).min(least(self.b, v.b));
        let radius = |r: &Revolution| match r.form {
            Form::Sphere { r } | Form::Torus { small: r, .. } => Some(r),
            Form::Cylinder { .. } | Form::Cone { .. } => None,
        };
        match (radius(self.a), radius(self.b)) {
            (Some(p), Some(q)) => {
                let most = (p / q).max(q / p).sqrt() * (reach + self.centres());
                (on_piece - most).max(0.0)
            }
            _ => on_piece,
        }
    }

    /// A lower bound on the distance in the meridian plane between a point of the first and one
    /// of the second within `reach` of it, `b` on `a`'s axis, across the gap `v` leaves
    /// ([`Self::missed`]).
    fn in_plane(&self, v: &Span1, reach: f64) -> f64 {
        let along = self.maps[1];
        let across = gap(along, v);
        // two circles about centres `off` apart
        let circles = |r: f64, s: f64, off: f64| {
            let chord = 2.0 * (r * s).sqrt() * fmath::sin(0.5 * across);
            (fmath::hypot(r - s, chord) - off).max(0.0)
        };
        match (self.a.form, self.b.form) {
            (Form::Cylinder { r }, Form::Cylinder { r: s }) => fmath::hypot(r - s, across),
            (Form::Sphere { r }, Form::Sphere { r: s }) => circles(r, s, 0.0),
            (Form::Torus { small, .. }, Form::Torus { small: s, .. }) => {
                circles(small, s, self.centres())
            }
            _ => {
                // each one's points off the other's line (affine in the height), the heights
                // apart by `across`
                let off = |r: &Revolution, on: [f64; 2], other: &Revolution, m: Map1| {
                    let k = match other.form {
                        Form::Cone { k, .. } => k,
                        _ => 0.0,
                    };
                    let [p, q] = Self::heights(r, on, reach)
                        .map(|x| profile(r, x)[0] - profile(other, m.shift + m.s * x)[0]);
                    if p * q <= 0.0 {
                        0.0
                    } else {
                        p.abs().min(q.abs()) / fmath::hypot(1.0, k)
                    }
                };
                // (`along` takes the second's heights to the first's)
                let back = Map1 {
                    shift: -along.s * along.shift,
                    ..along
                };
                off(self.a, v.a, self.b, back)
                    .max(off(self.b, v.b, self.a, along))
                    .max(across)
            }
        }
    }
}

/// How far the second's value at a piece's start is from the first's there under `m`: 0 along
/// an overlap but for rounding, the nearest turn's where the coordinate turns.
fn gap(m: Map1, s: &Span1) -> f64 {
    if s.width() > 0.0 {
        return 0.0;
    }
    let d = (s.a[0] - (m.shift + m.s * s.b[0])).abs();
    if m.turns {
        let d = d.rem_euclid(TAU);
        d.min(TAU - d)
    } else {
        d
    }
}

/// The point of `r`'s profile at STEP's `v`: its distance from the axis and its height.
fn profile(r: &Revolution, v: f64) -> [f64; 2] {
    match r.form {
        Form::Cylinder { r } => [r, v],
        Form::Cone { r, k } => [r + k * v, v],
        Form::Sphere { r } => [r * fmath::cos(v), r * fmath::sin(v)],
        Form::Torus { big, small } => [big + small * fmath::cos(v), small * fmath::sin(v)],
    }
}

/// The unit direction off `r`'s axis at STEP's `u`.
fn outward(r: &Revolution, u: f64) -> Vec3 {
    r.axes.x * fmath::cos(u) + r.axes.y * fmath::sin(u)
}

/// The point of `r` at STEP's `(u, v)` from its frame's origin.
fn from_origin(r: &Revolution, u: f64, v: f64) -> Vec3 {
    let [rho, h] = profile(r, v);
    outward(r, u) * rho + r.axes.z * h
}

/// How [`overlap`] reads the angle over a set of `v` pieces.
#[derive(Clone, Copy)]
enum Reading {
    /// Over all of `v`: apart past [`apart_angle`] at the least distance from the axis, a
    /// touch within `tol / rho_max`.
    Whole,
    /// Over one piece of `v` ([`polar`]): by the chords at the piece's least and greatest
    /// distances from the axis ([`chord_angle`]).
    Chord,
    /// Over a piece [`polar`] can halve no further (its ends a rounding apart, so its least
    /// and greatest distances from the axis are one to the rounding): as [`Reading::Chord`],
    /// the touch read at its least distance too.
    Last,
}

/// The angle whose chord at distance `rho` from the axis is `s`: `2 asin(s / (2 rho))`,
/// unbounded where `2 rho <= s`. Two points at distances at least `rho` from the axis and
/// `g` apart in angle (`g` at most a half turn) are at least `2 rho sin(g / 2)` apart (the
/// square of their distance is at least `2 rho1 rho2 (1 - cos g)`), and two at one height
/// and distance `rho` exactly that.
fn chord_angle(s: f64, rho: f64) -> f64 {
    let x = s / (2.0 * rho);
    if x < 1.0 {
        2.0 * fmath::asin(x)
    } else {
        f64::INFINITY
    }
}

/// The deepest halving of a `v` piece in [`polar`]: past it the piece is undecided. A
/// sphere's piece reaches its ends a rounding apart first (about 53 halvings of a half
/// turn).
const POLAR_DEPTH: u32 = 64;

/// The most pieces [`polar`] reads in all: past it the pair is undecided. A sphere's pair
/// reads at most two pieces per level about each distance where the chord is the tolerance
/// (one by each pole), about 220.
const POLAR_VISITS: u32 = 512;

/// Two coincident patches whose angles do not overlap (no piece of width) and whose `v`
/// pieces come close to the axis (PF6263: two caps of one sphere either side of its pole),
/// read piece by piece of `v`. Near the axis the angle alone cannot tell a touch from a gap
/// over all of `v` ([`Reading::Whole`] is undecided wherever any of `v` reaches the axis), so
/// each `v` piece is halved until `u_spans` reads it by its chords ([`Reading::Chord`]):
/// apart (no piece), or within the tolerance (a piece of no width, as `spans` gives over all
/// of `v` where the arcs are within it there). The chords at one distance tell the two apart
/// exactly where the pair's slack is its tolerance (one frame), so only the piece holding
/// the distance where the chord is the tolerance stays undecided, and once its ends are a
/// rounding apart it is read at its least distance ([`Reading::Last`]): within the
/// tolerance there, to the rounding of its distances. Only for a `rho` that tightens as the
/// piece narrows (a sphere's or a cone's, `overlap`'s `by_pieces`). A pair whose slack is wider (frames
/// apart by `delta`) can stay undecided there, and any piece still undecided at
/// [`POLAR_DEPTH`], or past [`POLAR_VISITS`] pieces read in all, leaves the pair undecided:
/// `None`, the general method's, as before (PF6263 review zzPZ: a torus's `rho`, the same
/// for every piece, halved both halves to the depth). The pieces within the tolerance, each
/// with its `u` pieces, neighbours with one reading of `u` joined. perf: at most
/// [`POLAR_VISITS`] `spans` calls, about 220 where a touch ends inside `v` by each pole.
fn polar(
    vs: &[Span1],
    mut u_spans: impl FnMut(&[Span1], Reading) -> Option<Vec<Span1>>,
) -> Option<Vec<(Vec<Span1>, Span1)>> {
    let mut out: Vec<(Vec<Span1>, Span1)> = Vec::new();
    let mut stack: Vec<(Span1, u32)> = vs.iter().rev().map(|&v| (v, 0)).collect();
    let mut visits = 0;
    while let Some((v, depth)) = stack.pop() {
        visits += 1;
        if visits > POLAR_VISITS {
            return None;
        }
        let mid = 0.5 * (v.a[0] + v.a[1]);
        let last = !(v.a[0] < mid && mid < v.a[1]);
        let one = core::slice::from_ref(&v);
        // The last piece is read at its least distance: its apart reading is the chord's,
        // its touch the one the chord cannot tell apart further.
        let read = u_spans(one, if last { Reading::Last } else { Reading::Chord });
        match read {
            Some(us) if us.is_empty() => {}
            Some(us) => {
                // Pieces come off the stack in `v` order: a neighbour with the same reading
                // of `u` extends the last.
                if let Some((last_us, last_v)) = out.last_mut()
                    && last_v.a[1] == v.a[0]
                    && same_spans(last_us, &us)
                {
                    last_v.a[1] = v.a[1];
                    last_v.b[1] = v.b[1];
                } else {
                    out.push((us, v));
                }
            }
            None if last || depth >= POLAR_DEPTH => return None,
            None => {
                let mid_b = 0.5 * (v.b[0] + v.b[1]);
                let lo = Span1 {
                    a: [v.a[0], mid],
                    b: [v.b[0], mid_b],
                };
                let hi = Span1 {
                    a: [mid, v.a[1]],
                    b: [mid_b, v.b[1]],
                };
                stack.push((hi, depth + 1));
                stack.push((lo, depth + 1));
            }
        }
    }
    Some(out)
}

/// Whether two readings of `u` are the same pieces.
fn same_spans(x: &[Span1], y: &[Span1]) -> bool {
    x.len() == y.len() && x.iter().zip(y).all(|(p, q)| p.a == q.a && p.b == q.b)
}

/// Two spheres one within the tolerance (centres `d` apart): their overlap when their axes
/// agree within it, else `General` (the map between their uv is a rotation, and the
/// overlap of two latitude and longitude patches is no rectangle of either's).
fn spheres(
    a: &Surface,
    b: &Surface,
    ra: &Revolution,
    rb: &Revolution,
    d: f64,
    tol: f64,
) -> Closed<Intersection> {
    let Form::Sphere { r } = ra.form else {
        return Closed::General;
    };
    let dir = rb.axes.z.dot(ra.axes.z).signum();
    let delta = d + (rb.axes.z - ra.axes.z * dir).length() * r;
    if delta > tol {
        return Closed::General;
    }
    let slack = tol + delta;
    let lat = Map1 {
        s: dir,
        shift: 0.0,
        turns: false,
    };
    let vs = spans(ra.along, rb.along, lat, tol / r, slack / r);
    let rho = |vs: &[Span1]| {
        let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
        for v in vs {
            let [v0, v1] = v.a;
            let far = v0.abs().max(v1.abs());
            let near = if v0 <= 0.0 && v1 >= 0.0 {
                0.0
            } else {
                v0.abs().min(v1.abs())
            };
            lo = lo.min(r * fmath::cos(far));
            hi = hi.max(r * fmath::cos(near));
        }
        (lo.max(0.0), hi)
    };
    // The piece-by-piece chord reading ([`polar`]) spends the whole tolerance on the angle
    // at one distance from the axis: it holds only for one geometric sphere, its axis
    // exactly common and its radius exactly one, so points of one latitude on the two are
    // one point. Two spheres a radius or a frame apart within the tolerance keep the whole
    // reading (PF6263 review zzQN: radii 10 and 10.000009, a millionth of a radian apart
    // in longitude, are at least 1.109e-5 apart, past the 1e-5 zone, yet the chords alone
    // read a touch). Nor does it hold across a latitude gap: `spans` pairs two latitude
    // ranges up to `touch` apart as one zero-width piece, each end clamped to its own
    // range, and the chords leave that gap out (PF6263 review zzQY: one sphere of radius
    // 10, latitudes [pi/2 - 2e-6, pi/2] and [0, pi/2 - 2.9e-6], longitudes 0.504 apart, at
    // least 1.4005e-5 apart, read a touch). So every piece's latitudes must be one on the
    // two (`b = dir * a`, which halving keeps); else the whole reading decides.
    let one = delta == 0.0
        && matches!(rb.form, Form::Sphere { r: rb_r } if rb_r == r)
        && vs.as_ref().is_some_and(|vs| {
            vs.iter()
                .all(|v| v.b[0] == dir * v.a[0] && v.b[1] == dir * v.a[1])
        });
    overlap([(a, ra), (b, rb)], vs, rho, tol, slack, one)
}

/// Two surfaces of revolution on `a`'s axis with one meridian (a cylinder or cone pair, or
/// two tori), `b`'s snap `delta`: their overlap.
fn revolved(
    a: &Surface,
    b: &Surface,
    ra: &Revolution,
    rb: &Revolution,
    tol: f64,
    delta: f64,
) -> Closed<Intersection> {
    let slack = tol + delta;
    let dir = rb.axes.z.dot(ra.axes.z).signum();
    match (ra.form, rb.form) {
        (Form::Torus { big, small }, Form::Torus { .. }) => {
            let tube = Map1 {
                s: dir,
                shift: 0.0,
                turns: true,
            };
            let vs = spans(ra.along, rb.along, tube, tol / small, slack / small);
            let rho = |_: &[Span1]| ((big - small).max(0.0), big + small);
            overlap([(a, ra), (b, rb)], vs, rho, tol, slack, false)
        }
        (Form::Cylinder { .. } | Form::Cone { .. }, Form::Cylinder { .. } | Form::Cone { .. }) => {
            let (h, _) = on_axis(&ra.axes, rb.axes.o);
            let height = Map1 {
                s: dir,
                shift: h,
                turns: false,
            };
            let vs = spans(ra.along, rb.along, height, tol, slack);
            let at = |v: f64| match ra.form {
                Form::Cone { r, k } => (r + k * v).abs(),
                Form::Cylinder { r } | Form::Sphere { r } => r,
                Form::Torus { big, .. } => big,
            };
            let rho = |vs: &[Span1]| {
                let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
                for v in vs {
                    for x in v.a {
                        lo = lo.min(at(x));
                        hi = hi.max(at(x));
                    }
                }
                (lo, hi)
            };
            // Up to its apex a cone's angle tells no touch from a gap over all of its heights, as
            // a ball's does not up to its pole: read piece by piece ([`polar`]) for one cone, so
            // that points of one height on the two are one point (PF11846: opposite wedges of a
            // cone meet at its axis alone). One to the rounding every distance here has: wedges
            // turned each from a side of its own come by their axis through products of their own.
            // Halving keeps it, heights and radii running straight between a piece's ends.
            let rounding = rounding(ra, rb);
            let one = matches!((ra.form, rb.form), (Form::Cone { .. }, Form::Cone { .. }))
                && delta <= rounding
                && vs.as_ref().is_some_and(|vs| {
                    vs.iter()
                        .flat_map(|v| v.a.into_iter().zip(v.b))
                        .all(|(v, w)| {
                            let ([p, up], [q, on]) = (profile(ra, v), profile(rb, w));
                            (p - q).abs() <= rounding && (h + dir * on - up).abs() <= rounding
                        })
                });
            let slack = if one { tol } else { slack };
            overlap([(a, ra), (b, rb)], vs, rho, tol, slack, one)
        }
        _ => Closed::General,
    }
}

/// An axis in space: its point, a frame square to it, and its direction.
fn axis_through(o: Point3, z: Vec3) -> Option<Axes> {
    // The world axis least along z, as the frame's x hint: fixed for a given input.
    let hint = if z.x.abs() <= z.y.abs() && z.x.abs() <= z.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if z.y.abs() <= z.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let f = Frame::new(o, z, hint)?;
    Some(Axes {
        o,
        x: *f.x(),
        y: *f.y(),
        z: *f.z(),
    })
}

/// The shared axis and both meridians on it, with the snap's slack; `None` when the pair
/// is not on one axis within the tolerance (or two concentric spheres, `Some` with no
/// axis).
struct OnAxis {
    axis: Axes,
    meridians: [Meridian; 2],
    /// How far the snap moves `b`'s surface off itself, at most: `delta`, or less for a cylinder,
    /// whose wall slides on itself along its axis.
    wall: f64,
    /// How far the snap moves a point of `b`, at most.
    delta: f64,
    /// How far a circle read on the shared axis may stand from `b`'s own surface, at most, over
    /// its extent grown by the tolerance ([`Clip`] keeps a circle so far past it).
    off_wall: f64,
}

impl OnAxis {
    /// How far a transversal circle read on the shared axis stands off either wall as stored, at
    /// most: what the snap moved `b`, and `built`, how far the circle as stored stands off the
    /// meridians. The snap is read of the difference of the two origins, never of the origins: far
    /// along the axis these are large, and take no part in how far apart the axes are.
    ///
    /// `None` where the axes are one: the snap is no more than what storing the origins and the
    /// axis rounds square to it, and both it and `built` a thousandth of the tolerance at most. A
    /// rounding larger than that is told as any other distance. A touch's circle is not told yet
    /// (row PF10202).
    fn stands_off(&self, a: &Revolution, b: &Revolution, built: f64, tol: f64) -> Option<Length> {
        let local = placing(a, b);
        // The spacing of each coordinate, as far as it moves the axis square to itself.
        let (p, q, z) = (a.axes.o, b.axes.o, self.axis.z);
        let [x, y, w] =
            [(p.x, q.x), (p.y, q.y), (p.z, q.z)].map(|(p, q)| f64::EPSILON * (p.abs() + q.abs()));
        let z = Vec3::new(z.x.abs(), z.y.abs(), z.z.abs());
        let square = Vec3::new(y * z.z + w * z.y, w * z.x + x * z.z, x * z.y + y * z.x);
        let least = tol / 1024.0;
        let one = (2.0 * square.length() + local).min(least);
        (self.off_wall > one || built + local > least)
            .then(|| Length::from_mm(self.off_wall + built + local))
    }
}

/// How far off the line through `o` along `z` the place `c + w v` stands, enclosed. The origins'
/// difference and `w` are each crossed with `z` by themselves, in exact products: what is lost is a
/// rounding of how far the lines part at the origins, never of how far away those are (PF12136).
#[must_use]
pub fn axis_off(line: (Point3, Vec3), other: (Point3, Vec3), v: Ivl) -> Ivl {
    axis_across(line, other, v).norm()
}

/// Where the place `c + w v` stands off the line through `o` along `z`, a unit direction, turned a
/// quarter turn about it: `d x z`, `d` the place from the line, enclosed as [`axis_off`] says.
#[must_use]
pub fn axis_across((o, z): (Point3, Vec3), (c, w): (Point3, Vec3), v: Ivl) -> Vec3<Ivl> {
    let [x, y, h] = [(c.x, o.x), (c.y, o.y), (c.z, o.z)].map(|(c, o)| two_sum(c, -o));
    let lost = Vec3::new(x.1, y.1, h.1).map(Ivl::from);
    let (from, z_ivl) = (crossed(Vec3::new(x.0, y.0, h.0), z), z.map(Ivl::from));
    let long = z_ivl.norm();
    (from + lost.cross(z_ivl) + crossed(w, z) * v).map(|x| x / long)
}

/// `a x b` of the numbers as stored, enclosed: each part the difference of two exact products.
fn crossed(a: Vec3, b: Vec3) -> Vec3<Ivl> {
    let part = |p: f64, q: f64, r: f64, s: f64| {
        let ((x, x_lost), (y, y_lost)) = (two_prod(p, q), two_prod(r, s));
        let (d, d_lost) = two_sum(x, -y);
        Ivl::from(d) + (Ivl::from(d_lost) + Ivl::difference(x_lost, y_lost))
    };
    Vec3::new(
        part(a.y, b.z, a.z, b.y),
        part(a.z, b.x, a.x, b.z),
        part(a.x, b.y, a.y, b.x),
    )
}

/// Whether the axes of `a` and `b` are proved one line from the numbers as stored: one direction or
/// its opposite, and origins whose exact difference runs along it. `false` where a difference of the
/// origins rounds, whatever it rounds away.
fn one_axis(a: &Revolution, b: &Revolution) -> bool {
    let (o, c, z, w) = (a.axes.o, b.axes.o, a.axes.z, b.axes.z);
    if w != z && w != z * -1.0 {
        return false;
    }
    let [(x, ex), (y, ey), (h, eh)] =
        [(c.x, o.x), (c.y, o.y), (c.z, o.z)].map(|(c, o)| two_sum(c, -o));
    if [ex, ey, eh] != [0.0; 3] {
        return false;
    }
    // Two products are one number: their rounded values and what those lose are the same (a product
    // too small for the second to be exact is not taken).
    let whole = |p: f64, q: f64| p == 0.0 || q == 0.0 || (p * q).abs() > 1e-200;
    let same = |p: f64, q: f64, r: f64, t: f64| {
        whole(p, q) && whole(r, t) && two_prod(p, q) == two_prod(r, t)
    };
    same(x, z.y, y, z.x) && same(y, z.z, h, z.y) && same(h, z.x, x, z.z)
}

/// What placing `b` on `a`'s axis and reading both walls there rounds, at most: of the difference
/// of the origins and the walls' own sizes, never of the origins.
fn placing(a: &Revolution, b: &Revolution) -> f64 {
    8.0 * f64::EPSILON * ((b.axes.o - a.axes.o).length() + a.reach + b.reach)
}

/// How far the stored `sum` stands off `o + d`, at most.
fn sum_error(o: Point3, d: Vec3, sum: Point3) -> f64 {
    let lost = Vec3::new(
        two_sum_error(o.x, d.x, sum.x),
        two_sum_error(o.y, d.y, sum.y),
        two_sum_error(o.z, d.z, sum.z),
    );
    lost.length() + f64::EPSILON * d.length()
}

/// Where a sphere's centre sits on an axis: its height and its distance off.
pub(super) fn on_axis(axis: &Axes, c: Point3) -> (f64, f64) {
    along_and_off(axis.z, c - axis.o)
}

/// How far `d` runs along the unit `z`, and how far it stands off it.
fn along_and_off(z: Vec3, d: Vec3) -> (f64, f64) {
    let h = d.dot(z);
    (h, (d - z * h).length())
}

/// A ball's meridian on `rev`'s axis, its centre at height `h` there and `off` from it.
/// Against a cylinder or a cone, with `off` within the approximation tolerance (half of `tol`,
/// the zone: the pin's `approx_tol_3d`, 5e-6 by default), the circle is the ball's great
/// circle in the plane of the axis and the wall's first line (its extent's least `u`, the seam
/// of a closed wall), centred where the ball's centre lies in that plane: the pin's reading of
/// a ball that close to the axis (`Sphere::intersect_with_cone`, which meets that line with
/// the circle about the ball's own centre, PF4383). A ball a hair off the axis towards the
/// seam stands out of a wall it is inscribed in by that much there, and crosses it in two
/// circles, as the pin builds it; one off along the seam's square meets it as one on the
/// axis. Farther off (the pin's general intersector), and against a torus (the pin reads a
/// ball and a torus by their revolutions), the centre is moved onto the axis.
fn ball_meridian(ball: &Revolution, rev: &Revolution, h: f64, off: f64, tol: f64) -> Meridian {
    let m = ball.meridian(h, 1.0);
    match (m, rev.form) {
        (Meridian::Circle { c, r, contact }, Form::Cylinder { .. } | Form::Cone { .. })
            if off <= 0.5 * tol =>
        {
            let u0 = rev.around[0];
            let seam = rev.axes.x * fmath::cos(u0) + rev.axes.y * fmath::sin(u0);
            Meridian::Circle {
                c: Point2::new((ball.axes.o - rev.axes.o).dot(seam), c.y),
                r,
                contact,
            }
        }
        _ => m,
    }
}

/// The farthest the axes of the cylinders `a` and `b` stand apart over the heights of either
/// extent: the distance is convex along them, so it is greatest at an end. Not over the heights
/// they share alone: a long line of a pipe beside a short piece at a kink is one with it there and
/// leaves it further on, where its edges would be read on the other's wall.
///
/// The snap turns `b` about a point of its axis, so it moves a wall point square to the axes by the
/// axes' distance at its height, and by the tilt times the radius along them, where the wall
/// slides on itself. The offset at `b`'s origin and the tilt over all of `b` added up would count
/// the two ends of a rod leaning about its middle together: rods 20 long that lean
/// 9.2e-7 to each other stand 9.2e-6 apart at the ends, read as 3e-5 (PF7794).
///
/// Bounded from above by the axes as stored ([`Revolution::axis_off`]): as places in space the ends would
/// round to the spacing of numbers there, 3.8e-6 for walls 2.6e10 out, and 1.9e-5 apart read as 1.7e-5
/// (PF10175); and a height as large taken off rounds by as much again (PF12136).
fn axes_apart(a: &Revolution, b: &Revolution) -> f64 {
    let apart = |on: &Revolution, of: &Revolution| {
        let [p, q] = of.heights.map(|v| on.axis_off(of, Ivl::from(v)).hi);
        p.max(q)
    };
    apart(a, b).max(apart(b, a))
}

/// Puts `a` and `b` on one axis (module docs), `b` on `a`'s. Of two cylinders that lean and face each
/// other ([`super::Rims::facing`]) the one that moves less goes on the other's, whichever comes first
/// (PF12137): a long wall leaves a short one's axis where the short one stays on its. Two that face one
/// way are read in their order: one wall of the result stands for both there, over all of either, and
/// a short wall's axis carried along a long one leaves it.
fn shared(a: &Revolution, b: &Revolution, tol: f64, facing: bool) -> Option<OnAxis> {
    let sphere = |s: &Revolution| matches!(s.form, Form::Sphere { .. });
    let (axis, ma, mb, delta) = match (sphere(a), sphere(b)) {
        (true, true) => {
            let v = b.axes.o - a.axes.o;
            let d = v.length();
            let axis = axis_through(a.axes.o, *v.normalized()?)?;
            (axis, a.meridian(0.0, 1.0), b.meridian(d, 1.0), 0.0)
        }
        (true, false) => {
            let (h, off) = on_axis(&b.axes, a.axes.o);
            (
                b.axes,
                ball_meridian(a, b, h, off, tol),
                b.meridian(0.0, 1.0),
                off,
            )
        }
        (false, true) => {
            let (h, off) = on_axis(&a.axes, b.axes.o);
            (
                a.axes,
                a.meridian(0.0, 1.0),
                ball_meridian(b, a, h, off, tol),
                off,
            )
        }
        (false, false) => {
            let along = b.axes.z.dot(a.axes.z);
            if along.abs() < 0.5 {
                return None;
            }
            let dir = along.signum();
            let (h, off) = on_axis(&a.axes, b.axes.o);
            let cylinders = match (a.form, b.form) {
                (Form::Cylinder { r: q }, Form::Cylinder { r }) => Some((q, r)),
                _ => None,
            };
            let off = match cylinders {
                Some(_) => a.axis_off(b, Ivl::from(0.0)).hi,
                None => off,
            };
            let tilt = (b.axes.z - a.axes.z * dir).length();
            let on = |wall: f64, delta: f64| OnAxis {
                axis: a.axes,
                meridians: [a.meridian(0.0, 1.0), b.meridian(h, dir)],
                wall,
                delta,
                off_wall: wall.max(off + tilt * (b.reach + tol)),
            };
            // One wall, its radii's difference in it; any other pair is read as before. The snap
            // slides `b`'s wall along the axis too: by the tilt times the radius at the rims, and
            // by what the lean shortens each height, counted from `b`'s origin (`1 - |cos|`, half the
            // square of the tilt). Both together are within the tolerance, or the heights read off
            // the shared axis are not the wall's: a short piece far from its origin was read as
            // apart from the wall it crosses.
            if let Some((q, r)) = cylinders
                && tilt > 0.0
            {
                let wall = axes_apart(a, b) + tilt * tilt * r;
                let far = b.heights[0].abs().max(b.heights[1].abs());
                let slide = tilt * r + 0.5 * tilt * tilt * far;
                if wall + (r - q).abs() <= tol && slide <= tol {
                    return Some(on(wall, fmath::hypot(wall, slide)));
                }
                let moved = b.axis_off(a, Ivl::from(0.0)).hi + tilt * a.reach;
                if facing && moved < off + tilt * b.reach {
                    return (moved <= tol).then(|| OnAxis {
                        axis: b.axes,
                        meridians: [
                            a.meridian(on_axis(&b.axes, a.axes.o).0, dir),
                            b.meridian(0.0, 1.0),
                        ],
                        wall: moved,
                        delta: moved,
                        off_wall: moved + tilt * tol,
                    });
                }
            }
            let delta = off + tilt * b.reach;
            return (delta <= tol).then(|| on(delta, delta));
        }
    };
    (delta <= tol).then_some(OnAxis {
        axis,
        meridians: [ma, mb],
        wall: delta,
        delta,
        // a ball moved onto the axis, and its circle by as much again in the seam's plane
        // ([`ball_meridian`])
        off_wall: 2.0 * delta,
    })
}

/// Two cylinders over the heights both reach, the same whichever comes first.
struct Stretch {
    /// Both walls cut to those heights, with room for the tolerance and the lean.
    cut: [Revolution; 2],
    /// How long the heights are that both surely have, without that room, along either axis.
    length: f64,
    /// How far one wall's heights shift against the other's, at most.
    slide: f64,
    /// The part of that which is the lean's alone: its share of the larger radius.
    rise: f64,
    /// How far the one's axis, put on the other's, moves its wall off itself over the cut heights, at
    /// most.
    wall: f64,
    /// How far the axes surely part at an end of the heights where both walls stand all round.
    parted: f64,
    radii: [f64; 2],
}

impl Stretch {
    /// `None` for any other pair, and for cylinders that surely share no height or stand across each
    /// other.
    fn of(ra: &Revolution, rb: &Revolution, tol: f64) -> Option<Self> {
        let (Form::Cylinder { r: q }, Form::Cylinder { r }) = (ra.form, rb.form) else {
            return None;
        };
        let ([on_a, may_a], [on_b, may_b]) = (ra.shared_heights(rb)?, rb.shared_heights(ra)?);
        let (za, zb) = (ra.axes.z, rb.axes.z);
        let za = za * zb.dot(za).signum();
        let tilt = Vec3::new(
            Ivl::difference(zb.x, za.x),
            Ivl::difference(zb.y, za.y),
            Ivl::difference(zb.z, za.z),
        )
        .norm()
        .hi;
        // A place of a wall stands off the foot of its height on the other's axis by the lean's share
        // of its distance from its own axis.
        let rise = tilt * q.max(r);
        let (ca, cb) = (
            ra.cut_to(may_a, tol + rise, q),
            rb.cut_to(may_b, tol + rise, r),
        );
        // Cylinders slide on themselves along the axis. The slide grows with the radius and moves no
        // wall: it only shifts one wall's heights against the other's, which `heights_met` puts back.
        let far = (ca.reach - q).max(cb.reach - r);
        // A crossing is claimed by this, so it is bounded from below.
        let parted = |of: &Revolution, on: &Revolution, [v, w]: [f64; 2]| {
            let ends = [
                Ivl::from(v) + Ivl::from(rise),
                Ivl::from(w) - Ivl::from(rise),
            ];
            let [v, w] = ends.map(|v| on.axis_off(of, v).lo);
            v.max(w)
        };
        // A height read off the other's axis rounds by as much as its foot does.
        let blur = [(on_a, may_a), (on_b, may_b)]
            .map(|(sure, may)| (sure[0] - may[0]).max(may[1] - sure[1]));
        Some(Self {
            length: (on_a[1] - on_a[0]).min(on_b[1] - on_b[0]),
            slide: rise + 0.5 * tilt * tilt * far + blur[0].max(blur[1]),
            rise,
            wall: axes_apart(&ca, &cb) + tilt * tilt * q.max(r),
            parted: parted(ra, rb, on_a).min(parted(rb, ra, on_b)),
            cut: [ca, cb],
            radii: [q, r],
        })
    }

    /// Whether one wall surely runs inside the other all the way, touching it nowhere: the axes part by
    /// less than the radii do.
    fn clear(&self) -> bool {
        Ivl::difference(self.radii[1], self.radii[0]).mig() > round_up(self.wall)
    }

    /// Whether the walls surely cross there: the axes part by at least the radii's difference. Not the
    /// contrary of [`Self::clear`]: where the rounding or the room at the ends leaves it open, neither.
    fn crosses(&self) -> bool {
        self.parted >= Ivl::difference(self.radii[1], self.radii[0]).mag()
    }
}

/// The overlap of two cylinders' walls that face each other ([`super::Rims::facing`])
/// and lean apart by a hair, where they are one over all the heights both reach, though not over the
/// rest of either: a pocket's wall 1 deep that leans 9e-6, and the upright wall of a boss raised 10
/// from its floor (PF11682). Farther along only one of the two is there, so how far apart they come
/// says nothing of where they meet; and the crossing the lean draws between them bounds nothing but
/// a gap, a web or a step thinner than the tolerance, which goes.
///
/// How far apart they may stand there: the tolerance, which holds what the faces are recorded to; on
/// walls less than half a millimetre across, where the resolution is coarser than the zone a part of
/// that size is read at ([`zone_for_size`]), that zone. The smaller limit only restricts what this
/// reading allows, on the side of a small part's real crossings: posts 4e-4 across that stand 1e-5
/// apart cross for real, and one wall for both is 1 in 10 off. A disc moved by `d` loses
/// `4 d / (pi D)` of its area on one side at most and gains it on the other, and one `d` larger in radius by
/// `4 d / D + 4 d^2 / D^2`: with `d` the resolution, about 1 in 12 000 at half a millimetre. Faces
/// recorded to more than the resolution have that much more.
///
/// Whether the two cross there does not decide it: a post that stands clear in a hole a hair wider all the
/// way down leaves a gap as thin as one that touches it, and on one axis such a pair is one wall. Refused
/// here, it was one wall in the order that puts the shorter one on the longer one's axis and two in the
/// other: a pin joined to the plate it stands in, or refused (PF12137). But a clear pair has a step all
/// round that is built as it is, and by the lean's slide alone that step's rim may pass the tolerance on
/// a wide wall. So a slide that does not fit in the tolerance beside the distance takes a crossing that is
/// proved ([`Stretch::crosses`]), not one that is only not disproved: walls of radius 20 leaning 3e-5
/// over a tenth, 3.02e-6 apart, stand clear by 1e-8 and slide 6e-4. In doubt they are read as before.
///
/// Both walls are cut to those heights and read there as any pair is ([`shared`], [`revolved`]). A
/// place of one wall past them is farther than the tolerance from every place of the other, so what
/// is told of the cut walls holds for the whole ones. `None` where they are not one, for walls
/// standing end to end, whose rims meet and no more (a pipe's two runs at a bend), and where the
/// overlap's own outline is not told.
fn one_over_stretch(
    [(a, ra), (b, rb)]: [(&Surface, &Revolution); 2],
    tol: f64,
    zone: f64,
) -> Option<Closed<Intersection>> {
    let on = Stretch::of(ra, rb, tol)?;
    if on.wall + on.rise > tol && !on.crosses() {
        return None;
    }
    let Stretch {
        cut: [ca, cb],
        length,
        slide,
        wall,
        radii,
        ..
    } = on;
    // The overlap's outline is out by the slide and the tolerance at most at either end: at least
    // half of what it holds is on both walls. Of the heights both have, without the room.
    if length <= 4.0 * (tol + slide) {
        return None;
    }
    let sized = zone_for_size(2.0 * radii[0].min(radii[1])).mm();
    let limit = if sized < zone { sized } else { tol };
    if wall + (radii[1] - radii[0]).abs() > limit {
        return None;
    }
    match revolved(a, b, &ca, &cb, tol, fmath::hypot(wall, slide)) {
        Closed::Solved(Intersection::Coincident(pieces)) => {
            let pieces = pieces
                .into_iter()
                .map(|o| heights_met((a, &ca), (b, &cb), o));
            Some(Closed::Solved(Intersection::Coincident(pieces.collect())))
        }
        Closed::General => None,
        told => Some(told),
    }
}

/// `o` with each corner on `b` at the height where the corner on `a` stands along `b`'s axis, held
/// to the heights `b` reaches: on walls that lean, one height of `a` is not one height of `b`.
fn heights_met(
    (a, ra): (&Surface, &Revolution),
    (b, rb): (&Surface, &Revolution),
    o: Overlap,
) -> Overlap {
    let (Surface::Cylinder(ka), Surface::Cylinder(kb)) = (a, b) else {
        return o;
    };
    let [low, high] = rb.heights;
    let met = |(&p, &q): (&Point2, &Point2)| {
        let on_a = ka.to_step(p);
        let place = ra.axes.o - rb.axes.o + from_origin(ra, on_a.x, on_a.y);
        kb.from_step(Point2::new(
            kb.to_step(q).x,
            place.dot(rb.axes.z).clamp(low, high),
        ))
    };
    Overlap {
        on_b: o.on_a.iter().zip(&o.on_b).map(met).collect(),
        on_a: o.on_a,
    }
}

/// Whether [`coaxial`] reads two spheres of radii `r1` and `r2`, their centres `d` apart, as
/// crossing in a circle: not one sphere, apart, or a touch ([`Depth::Zone`]). The meridians and
/// their meeting are its own ([`shared`], [`circles`]).
pub(super) fn balls_cross([r1, r2]: [f64; 2], d: f64, tol: f64, zone: f64) -> bool {
    let (c1, c2) = (Point2::new(0.0, 0.0), Point2::new(0.0, d));
    let depth = Depth::Zone {
        zone,
        moved: 0.0,
        copies: 0.0,
    };
    let met = circles(c1, r1, c2, r2, tol, tol, depth);
    matches!(met, Some(Meet::Points(at)) if at.len() == 2 && at.iter().any(|(q, _)| q.x > tol))
}

/// Two spheres, or two surfaces of revolution on one axis, within `tol` over their
/// extents; curves along `n_a x n_b`. [`Closed::General`] for any other pair of curved
/// kinds and between `tol` and the snap's slack.
pub(super) fn coaxial(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: Length,
    zone: f64,
) -> Closed<Intersection> {
    coaxial_lens(a, ae, b, be, tol, zone, (ThinLens::Touch, Places::AsStored))
}

/// [`coaxial`], a thin lens between two leaning cylinders read as `lens` says
/// ([`ThinLens`]).
pub(super) fn coaxial_lens(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: Length,
    zone: f64,
    how: (ThinLens, Places),
) -> Closed<Intersection> {
    coaxial_faced(a, ae, b, be, tol, zone, how, false)
}

/// [`coaxial_lens`], for walls that face each other or not ([`super::Rims::facing`]).
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, its extents and how it is read"
)]
pub(super) fn coaxial_faced(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: Length,
    zone: f64,
    how: (ThinLens, Places),
    facing: bool,
) -> Closed<Intersection> {
    coaxial_told(a, ae, b, be, tol, zone, how, facing, &mut Told::default())
}

/// [`coaxial_lens`], and what its answer is besides ([`Told`]): what [`super::necks`] and
/// [`super::ring_rod_sides_sampled`] read, so that each says of a pair what the pair is given.
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, its extents, how it is read and what it was given as"
)]
pub(super) fn coaxial_told(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: Length,
    zone: f64,
    (lens, places): (ThinLens, Places),
    facing: bool,
    told: &mut Told,
) -> Closed<Intersection> {
    let tol = tol.mm();
    let (Some(pa), Some(pb), Some(ra), Some(rb)) = (
        Part::of(a, ae),
        Part::of(b, be),
        Revolution::of(a, ae),
        Revolution::of(b, be),
    ) else {
        // A section of its own on one side at least (row PF12005).
        return super::parallels::meet(a, ae, b, be, tol, zone)
            .map_or(Closed::General, Closed::Solved);
    };
    if let (Form::Sphere { r: r1 }, Form::Sphere { r: r2 }) = (ra.form, rb.form) {
        let d = (rb.axes.o - ra.axes.o).length();
        if d + (r1 - r2).abs() <= tol {
            // One sphere, within the tolerance.
            return spheres(a, b, &ra, &rb, d, tol);
        }
        if d == 0.0 {
            // Concentric, of radii apart by more.
            return Closed::Solved(Intersection::Empty);
        }
    }
    let leaning = matches!(
        (ra.form, rb.form),
        (Form::Cylinder { .. }, Form::Cylinder { .. })
    ) && ra.axes.z != rb.axes.z
        && ra.axes.z != rb.axes.z * -1.0;
    // Where the readings of one axis and of two leave the pair open, over the heights both have one wall
    // may still stand clear inside the other, as the other order tells it.
    let stands_clear = || leaning && Stretch::of(&ra, &rb, tol).is_some_and(|s| s.clear());
    // Off one axis; a pair the quadrics leave open may still be told by its least distance.
    let mut off_axis = || {
        let clip = Clip::new(pa, pb, tol).placed(places, zone);
        match super::quadric::pair((a, ae), b, [&ra, &rb], &clip, tol, zone, lens, told) {
            Closed::General if stands_clear() => Closed::Solved(Intersection::Empty),
            Closed::General => {
                let tilt = (rb.axes.z - ra.axes.z * rb.axes.z.dot(ra.axes.z).signum()).length();
                let delta = on_axis(&ra.axes, rb.axes.o).1 + tilt * rb.reach;
                Sides::new(&ra, &rb, tol, delta)
                    .nearest(a, b)
                    .unwrap_or(Closed::General)
            }
            answer => answer,
        }
    };
    // Before either wall is put on the other's axis: that counts the lean over all of one of them, so
    // which of the two is meant would decide (PF12137).
    if leaning
        && facing
        && let Some(one) = one_over_stretch([(a, &ra), (b, &rb)], tol, zone)
    {
        return one;
    }
    let Some(on) = shared(&ra, &rb, tol, facing) else {
        return off_axis();
    };
    let [ma, mb] = on.meridians;
    // The meridians as `shared` places them, the snap moving `b`'s by up to `delta`.
    let depth = Depth::Zone {
        zone,
        moved: on.delta,
        copies: 0.0,
    };
    let Some(found) = meet(&ma, &mb, tol, tol + on.delta, depth) else {
        if stands_clear() {
            return Closed::Solved(Intersection::Empty);
        }
        return Closed::General;
    };
    let points = match found {
        // The meridians are one within `tol`, but the snap moved `b` by up to `delta`: the
        // surfaces are one within `tol` only where the meridians are one within `tol` less how far
        // the snap moved the wall off itself. Past that the pair is read off the shared axis, as a pair the snap
        // does not take (PF2749: a counterbore's bore 6e-6 off its hole's axis and 6e-6
        // wider, 1.2e-5 apart on the far side under a 1e-5 tolerance, was one surface all
        // round). Decided from the meridians before anything is built, not a retry.
        // perf: a cone pair in this band goes to the general trace, which can run long before
        // it answers (PF3843: an inner cone turned 2e-7, walls 1.05e-5 across, 4.7e12
        // instructions to `Unsupported(SsiPair)`; at 1e-5 across the same on main).
        Meet::Coincident if on.delta > 0.0 && !one_within(&ma, &mb, tol - on.wall) => {
            return off_axis();
        }
        Meet::Coincident => return revolved(a, b, &ra, &rb, tol, on.delta),
        Meet::Points(points) => points,
    };
    // What the meridians do not tell: nothing where the walls are proved apart, else the general
    // route's. How far apart the axes stand is read of rounded differences: that rounding is added
    // where the places are known to the tolerance, and past that only axes proved one are read.
    let placing = placing(&ra, &rb);
    let placed = above(tol, placing);
    let unproved = || {
        let lost = if one_axis(&ra, &rb) {
            0.0
        } else if placed {
            placing
        } else {
            return Closed::General;
        };
        if clear(&ra, &rb, tol + on.delta + lost, on.delta + lost) {
            Closed::Solved(Intersection::Empty)
        } else {
            Closed::General
        }
    };
    // Walls whose places on one axis round by more than the tolerance (5.6e9 mm for the distance
    // between the origins and both walls' sizes together, at 1e-5) are not read there. Two
    // cylinders are: their radii do not depend on the place along it.
    let cylinders = matches!(
        (ra.form, rb.form),
        (Form::Cylinder { .. }, Form::Cylinder { .. })
    );
    if !cylinders && !placed {
        return unproved();
    }
    let axis = on.axis;
    let clip = Clip::new(pa, pb, tol);
    let mut raws = Vec::new();
    let mut touches = Vec::new();
    // How far the crossings' circles as stored stand off either meridian, at most: the radius and
    // height found, and what storing the centre and the radius rounds.
    let mut built = 0.0_f64;
    // Whether two lines cross at a place not known to the tolerance, though it is near both.
    let mut unplaced = false;
    for (q, contact) in points {
        let c = axis.o + axis.z * q.y;
        if contact == Transversal {
            // The circle as stored, with all its rounding, is within the tolerance of both
            // meridians, or it is not given. What the snap moved the walls is not in this: it is
            // allowed up to the tolerance by itself ([`shared`]), and [`OnAxis::stands_off`]
            // states the two together, which may be more than the tolerance.
            let offs = [ma.off(q), mb.off(q)];
            let stored = sum_error(axis.o, axis.z * q.y, c) + 4.0 * f64::EPSILON * q.x.abs();
            // (each by itself: `f64::max` drops a NaN)
            if !offs.iter().all(|&off| above(tol, off + stored + placing)) {
                return unproved();
            }
            let off = offs[0].max(offs[1]) + stored;
            built = built.max(off);
            if let (Meridian::Line { u: u1, .. }, Meridian::Line { u: u2, .. }) = (ma, mb) {
                // off the crossing by no more than the two distances together over the sine, each
                // with the stored circle's rounding, and what the snap moved
                let both = offs[0] + offs[1] + 2.0 * (stored + placing) + on.delta;
                unplaced |= !above(tol * cross(u1, u2).abs(), both);
            }
        }
        if q.x <= tol {
            touches.push(c);
        } else {
            let shape = Shape::Conic {
                c,
                a: axis.x * q.x,
                b: axis.y * q.x,
                circle: true,
            };
            raws.push(Raw::new(shape, contact));
        }
    }
    let (mut curves, mut out) = (Vec::new(), Vec::new());
    if clip.clip(raws, &mut curves, &mut out).is_none() {
        return Closed::General;
    }
    // Dropped as past an end, by a place that may be this side of it.
    if unplaced && curves.is_empty() {
        return unproved();
    }
    if let Some(stand) = on.stands_off(&ra, &rb, built, tol) {
        if !stand.mm().is_finite() {
            return Closed::General;
        }
        for c in curves.iter_mut().filter(|c| c.contact == Transversal) {
            c.near = stand;
            c.on_surfaces = Some(stand);
        }
    }
    for p in touches {
        clip.point(p, Tangent, &mut out);
    }
    Closed::Solved(Intersection::pieces(curves, out))
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod polar_tests {
    use super::{POLAR_VISITS, Span1, polar};

    /// PF6263 review zzPZ: a reading that never decides (a `rho` the same for every piece,
    /// as a torus's, with the gap between its chords) leaves the pair undecided after at
    /// most [`POLAR_VISITS`] pieces, never a touch.
    #[test]
    fn a_reading_that_never_decides_is_undecided_on_bounded_work() {
        let mut calls = 0_u32;
        let v = Span1 {
            a: [0.0, 1.0],
            b: [0.0, 1.0],
        };
        let got = polar(&[v], |_, _| {
            calls += 1;
            None
        });
        assert!(got.is_none());
        assert!(calls <= POLAR_VISITS, "{calls} reads");
    }

    /// PF6263 review zzQN: a reading undecided for pieces wider than 1/512 of [0, 1] and
    /// apart below: a halving tree with more pieces than [`POLAR_VISITS`]. The walk stops
    /// at exactly [`POLAR_VISITS`] reads and leaves the pair undecided.
    #[test]
    fn the_walk_stops_at_its_visit_limit() {
        let mut calls = 0_u32;
        let v = Span1 {
            a: [0.0, 1.0],
            b: [0.0, 1.0],
        };
        let got = polar(&[v], |vs, _| {
            calls += 1;
            let [lo, hi] = vs.first().map_or([0.0, 1.0], |p| p.a);
            (hi - lo <= 1.0 / 512.0).then(Vec::new)
        });
        assert!(got.is_none());
        assert_eq!(calls, POLAR_VISITS);
    }
}
