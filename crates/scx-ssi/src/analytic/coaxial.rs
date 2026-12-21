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

use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Surface};

use super::Contact::{self, Tangent, Transversal};
use super::clip::{Axes, Clip, Part, Raw, Shape, step_bounds};
use super::overlap::{Map1, Span1, apart_angle, rectangles, spans};
use super::{Intersection, ThinLens};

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
                Meridian::Line {
                    p: Point2::new(r, h0),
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
    // The lines' gap at a height is their radii's difference there, the pin's test for two
    // coaxial cones (`coaxial_cones_agree`, surface/surface/p8.rs: radii within the tolerance
    // at both ends along the axis; its enclosed-bound fallback `revolved_within` bounds the
    // same radii gap from above, so it never passes a pair this fails). PF5236: two cones a
    // radii gap `w` past the tolerance are two surfaces though they stand `w cos a` apart
    // square to the walls (the pin builds the wall between them; 12-13 PF3843 read the square
    // distance, overturned).
    let gap = |h: f64| (rho(p1, u1, h) - rho(p2, u2, h)).abs();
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
        // Parallel and apart: by the distance across them.
        return (cross(p2 - p1, u1).abs() > slack).then(|| Meet::Points(Vec::new()));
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
    /// `moved` is added whole. For [`Depth::Reach`], where it is within `tol`.
    pub(super) fn under(self, depth: f64, scale: f64, tol: f64) -> bool {
        match self {
            Self::Zone { zone, moved } => depth + gamma(8) * scale + moved < zone,
            Self::Reach => depth <= tol,
        }
    }
}

/// Two circles in a plane: coincident, apart, a touch, or two crossings on their radical
/// line (the half-chord by Heron's product of the gaps, after the pin's WR-79). Two meridians
/// and two parallel cylinders' cross-sections alike. A gap up to `tol` is a touch; a lens
/// between crossing circles is one only where `depth` proves it thinner than the zone.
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
    let x = 0.5 * (d + (r1 - r2) * (r1 + r2) / d);
    let half = (out * (d + r1 + r2) * (d - r1 + r2) * (d + r1 - r2)).sqrt() / (2.0 * d);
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
    let Some(vs) = vs else {
        return Closed::General;
    };
    if vs.is_empty() {
        return Closed::Solved(Intersection::Empty);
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
    let pieces = match u_spans(&vs, Reading::Whole) {
        Some(us) if us.is_empty() => return Closed::Solved(Intersection::Empty),
        Some(us) => rectangles(a, b, &us, &vs),
        None if !by_pieces => return Closed::General,
        None => match polar(&vs, u_spans) {
            Some(by_v) if by_v.is_empty() => return Closed::Solved(Intersection::Empty),
            Some(by_v) => by_v
                .iter()
                .map(|(us, v)| rectangles(a, b, us, core::slice::from_ref(v)))
                .collect::<Option<Vec<_>>>()
                .map(|p| p.into_iter().flatten().collect()),
            None => return Closed::General,
        },
    };
    match pieces {
        Some(pieces) => Closed::Solved(Intersection::Coincident(pieces)),
        None => Closed::General,
    }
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
/// piece narrows (a sphere's, `overlap`'s `by_pieces`). A pair whose slack is wider (frames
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
            overlap([(a, ra), (b, rb)], vs, rho, tol, slack, false)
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
    delta: f64,
}

/// Where a sphere's centre sits on an axis: its height and its distance off.
pub(super) fn on_axis(axis: &Axes, c: Point3) -> (f64, f64) {
    let d = c - axis.o;
    let h = d.dot(axis.z);
    (h, (d - axis.z * h).length())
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

/// Puts `a` and `b` on one axis (module docs).
fn shared(a: &Revolution, b: &Revolution, tol: f64) -> Option<OnAxis> {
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
            let tilt = (b.axes.z - a.axes.z * dir).length();
            let delta = off + tilt * b.reach;
            (a.axes, a.meridian(0.0, 1.0), b.meridian(h, dir), delta)
        }
    };
    (delta <= tol).then_some(OnAxis {
        axis,
        meridians: [ma, mb],
        delta,
    })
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
    coaxial_lens(a, ae, b, be, tol, zone, ThinLens::Touch)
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
    lens: ThinLens,
) -> Closed<Intersection> {
    let tol = tol.mm();
    let (Some(pa), Some(pb), Some(ra), Some(rb)) = (
        Part::of(a, ae),
        Part::of(b, be),
        Revolution::of(a, ae),
        Revolution::of(b, be),
    ) else {
        return Closed::General;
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
    let Some(on) = shared(&ra, &rb, tol) else {
        return super::quadric::pair(
            (a, ae),
            b,
            [&ra, &rb],
            &Clip::new(pa, pb, tol),
            tol,
            zone,
            lens,
        );
    };
    let [ma, mb] = on.meridians;
    // The meridians as `shared` places them, the snap moving `b`'s by up to `delta`.
    let depth = Depth::Zone {
        zone,
        moved: on.delta,
    };
    let Some(found) = meet(&ma, &mb, tol, tol + on.delta, depth) else {
        return Closed::General;
    };
    let points = match found {
        // The meridians are one within `tol`, but the snap moved `b` by up to `delta`: the
        // surfaces are one within `tol` only where the meridians are one within
        // `tol - delta`. Past that the pair is read off the shared axis, as a pair the snap
        // does not take (PF2749: a counterbore's bore 6e-6 off its hole's axis and 6e-6
        // wider, 1.2e-5 apart on the far side under a 1e-5 tolerance, was one surface all
        // round). Decided from the meridians before anything is built, not a retry.
        // perf: a cone pair in this band goes to the general trace, which can run long before
        // it answers (PF3843: an inner cone turned 2e-7, walls 1.05e-5 across, 4.7e12
        // instructions to `Unsupported(SsiPair)`; at 1e-5 across the same on main).
        Meet::Coincident if on.delta > 0.0 && !one_within(&ma, &mb, tol - on.delta) => {
            return super::quadric::pair(
                (a, ae),
                b,
                [&ra, &rb],
                &Clip::new(pa, pb, tol),
                tol,
                zone,
                lens,
            );
        }
        Meet::Coincident => return revolved(a, b, &ra, &rb, tol, on.delta),
        Meet::Points(points) => points,
    };
    let axis = on.axis;
    let clip = Clip::new(pa, pb, tol);
    let mut raws = Vec::new();
    let mut touches = Vec::new();
    for (q, contact) in points {
        let c = axis.o + axis.z * q.y;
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
