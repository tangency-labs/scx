// Written for solidcorex. Apache-2.0.
//! A lower bound on the gap between two parts of surfaces of revolution about one axis,
//! from their profiles (research 74, §48f).
//!
//! The map `p -> (rho, z)` that sends a point to its distance from a line and its height
//! along it is 1-Lipschitz (`|d rho|` is at most the move across the line, `|d z|` the move
//! along it), so two points are at least as far apart as their images in the half-plane.
//! A cone or cylinder cell, a circle's piece, and a plane cell square to the axis each map
//! into a segment of that half-plane (a sphere into a circle about a point of the axis, a
//! torus cell into an arc of its tube's circle, a sphere cell about its own axis into the arc
//! between its circles), so the gap between two parts sharing an axis is at least the gap between their profiles:
//! exactly the gap when the nearest points form a whole circle, as for a frustum standing
//! off its countersink, where the parts' boxes and ranges close only as the cells shrink.
//! Parts on two axes that nearly agree are mapped onto one of them, less how far the two
//! maps differ over the part's box. A line's piece maps about any axis to within its
//! distance from the plane through the axis parallel to it of a segment (exactly onto it
//! for a seam generator), and a circle's piece also lies on the sphere about its centre
//! through it, which pairs it with parts on other axes.
//!
//! A plane cell that may reach past its face's boundary maps no farther in or out than the
//! face itself does: the reach of the face's boundary from the axis's foot bounds it (the
//! nearest only when the foot is off the face). Without this a cell straddling a round edge
//! the nearest points run along, the rim of a countersink's seat, would close only as cells
//! shrink along the edge.

use core::convert::Infallible;
use std::collections::BTreeMap;

use scx_brep::{Face, FaceId, UseGeom, UvSide};
use scx_curve::arcs::Arcs;
use scx_curve::{Circle, Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::trig::Trig as _;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Part, Piece, ROUND, axis_spread, off_line, peaks, proved_gap};
use crate::BodyqError;

/// A torus's `v` round its tube, from the outer equator, and a sphere's from pole to pole.
const TUBE: Arcs = Arcs::turn(1.0);
const LATITUDE: Arcs = Arcs::half();

/// A point of the half-plane: distance from the axis, height along it.
type Rz = (f64, f64);

/// The profile of a part turned about an axis.
#[derive(Clone, Copy)]
enum Prof {
    /// A straight one, a point where its ends agree.
    Seg([Rz; 2]),
    /// A torus or sphere cell's: on the circle about `c` of radius `r`, the whole of it where
    /// `arc` is `None`.
    Arc { c: Rz, r: f64, arc: Option<Arc> },
}

/// A stretch of a circle: its ends and its middle, which every point of it is no farther from
/// than the ends are.
#[derive(Clone, Copy)]
struct Arc {
    ends: [Rz; 2],
    mid: Rz,
}

impl Arc {
    /// The stretch over the angles `a0..a1` of the circle about `c` of radius `r`, grown by the
    /// angles' rounding; `None`, the whole circle, where that goes all round it.
    ///
    /// Its middle is half way by the angle. A torus's and a sphere's `v` is not in step with the
    /// angle, so the surface's point at the middle of a cell's `v` is nearer one end, and points
    /// beside the other would be left out. Nor is it read from the surface's points: far from the
    /// origin they lie off the circle by the rounding of their coordinates, which near the point
    /// opposite the middle moves an end along the circle by its root.
    fn over(c: Rz, r: f64, [a0, a1]: [f64; 2]) -> Option<Self> {
        let half = 0.5 * (a1 - a0) + 16.0 * ROUND * (1.0 + a0.abs().max(a1.abs()));
        let mid = 0.5 * (a0 + a1);
        let at = |t: f64| (c.0 + r * fmath::cos(t), c.1 + r * fmath::sin(t));
        // (a NaN is no stretch)
        (half < core::f64::consts::PI && mid.is_finite()).then(|| Self {
            ends: [at(mid - half), at(mid + half)],
            mid: at(mid),
        })
    }

    /// Whether the circle's point `p` lies on the stretch, taken in when within `slack` of it.
    fn holds(&self, p: Rz, slack: f64) -> bool {
        let [a, _] = self.ends;
        point_gap(p, self.mid) <= point_gap(a, self.mid) + slack
    }
}

impl Prof {
    /// The profile about the same axis read the other way (`sigma` `-1`) from a point `off`
    /// along it.
    fn moved(self, sigma: f64, off: f64) -> Self {
        let to = |(r, z): Rz| (r, sigma * z + off);
        match self {
            Self::Seg(s) => Self::Seg(s.map(to)),
            Self::Arc { c, r, arc } => Self::Arc {
                c: to(c),
                r,
                arc: arc.map(|a| Arc {
                    ends: a.ends.map(to),
                    mid: to(a.mid),
                }),
            },
        }
    }

    /// A lower bound on its distance from the segment `s`.
    fn seg_gap(self, s: [Rz; 2]) -> f64 {
        match self {
            Self::Seg(p) => seg_gap(p, s),
            Self::Arc { c, r, arc } => arc_seg_gap(c, r, arc, s),
        }
    }

    /// A lower bound on its distance from the profile `other`.
    fn gap(self, other: Self) -> f64 {
        match (self, other) {
            (p, Self::Seg(s)) | (Self::Seg(s), p) => p.seg_gap(s),
            (
                Self::Arc { c, r, arc },
                Self::Arc {
                    c: o,
                    r: t,
                    arc: on,
                },
            ) => arcs_gap((c, r, arc), (o, t, on)),
        }
    }

    /// The largest coordinate magnitude it reaches.
    fn mag(self) -> f64 {
        match self {
            Self::Seg(s) => seg_mag(s),
            Self::Arc { c, r, .. } => c.0.abs().max(c.1.abs()) + r,
        }
    }
}

/// The distance between two circles of one plane: apart, or one inside the other, else 0.
fn circles_gap(a: Rz, ra: f64, b: Rz, rb: f64) -> f64 {
    let d = point_gap(a, b);
    (d - ra - rb).max((ra - rb).abs() - d).max(0.0)
}

/// The distance between two points of the half-plane.
fn point_gap(p: Rz, q: Rz) -> f64 {
    norm(p.0 - q.0, p.1 - q.1)
}

/// The point of the circle about `c` of radius `r` on the ray from `c` toward `p`; `None` for
/// `p` at `c`.
fn onto_circle(p: Rz, c: Rz, r: f64) -> Option<Rz> {
    let d = point_gap(p, c);
    let k = r / d;
    (d > 0.0 && k.is_finite()).then_some((c.0 + (p.0 - c.0) * k, c.1 + (p.1 - c.1) * k))
}

/// The rounding of a point put on a circle whose coordinates reach `mag`.
fn slack(mag: f64) -> f64 {
    16.0 * ROUND * mag
}

/// The distance from `p` to the stretch `arc` of the circle about `c` of radius `r`: to the
/// circle where the nearest point of it is on the stretch, else to the nearer end.
fn arc_point_gap(p: Rz, c: Rz, r: f64, arc: Option<Arc>) -> f64 {
    let whole = (point_gap(p, c) - r).abs();
    let Some(a) = arc else { return whole };
    let near = slack(c.0.abs().max(c.1.abs()) + r + point_gap(p, c));
    if onto_circle(p, c, r).is_none_or(|q| a.holds(q, near)) {
        whole
    } else {
        point_gap(p, a.ends[0]).min(point_gap(p, a.ends[1]))
    }
}

/// The distance between the segment `s` and the stretch `arc` of the circle about `c` of radius
/// `r`. Where they do not meet the nearest points are an end of either and its nearest on the
/// other, or the foot of `c` on the segment and the circle's point past it. Every number taken
/// into the least but an end's is a distance between points of the two, so one taken in for a
/// point just past an end only lowers it.
fn arc_seg_gap(c: Rz, r: f64, arc: Option<Arc>, s: [Rz; 2]) -> f64 {
    let whole = circle_gap(s, c, r);
    let Some(a) = arc else { return whole };
    let near = slack(c.0.abs().max(c.1.abs()) + r + seg_mag(s));
    let mut least = s
        .iter()
        .map(|&p| arc_point_gap(p, c, r, arc))
        .chain(a.ends.iter().map(|&e| point_seg(e, s)))
        .fold(f64::INFINITY, f64::min);
    let [p, q] = s;
    let len = point_gap(p, q);
    if len > 0.0 {
        let u = ((q.0 - p.0) / len, (q.1 - p.1) / len);
        let at = (c.0 - p.0) * u.0 + (c.1 - p.1) * u.1;
        let on = |t: f64| (p.0 + u.0 * t, p.1 + u.1 * t);
        let inside = |t: f64| t >= -near && t <= len + near;
        let foot = on(at);
        if inside(at) && onto_circle(foot, c, r).is_none_or(|x| a.holds(x, near)) {
            least = least.min((point_gap(foot, c) - r).abs());
        }
        let h = point_gap(foot, c);
        if h < r {
            let half = ((r - h) * (r + h)).sqrt();
            for t in [at - half, at + half] {
                if inside(t) && a.holds(on(t), near) {
                    return 0.0;
                }
            }
        }
    }
    least.max(whole)
}

/// The distance between stretches of two circles, each its centre, radius and stretch, as
/// [`arc_seg_gap`]: 0 where they cross on both, else from an end, or between the points on the
/// line of the centres.
fn arcs_gap((c, r, arc): (Rz, f64, Option<Arc>), (o, t, on): (Rz, f64, Option<Arc>)) -> f64 {
    let whole = circles_gap(c, r, o, t);
    if arc.is_none() && on.is_none() {
        return whole;
    }
    let mag = c.0.abs().max(c.1.abs()) + o.0.abs().max(o.1.abs()) + r + t;
    let near = slack(mag);
    let ends = |a: Option<Arc>| a.into_iter().flat_map(|a| a.ends);
    let holds = |a: Option<Arc>, p: Rz| a.is_none_or(|a| a.holds(p, near));
    let mut least = ends(arc)
        .map(|e| arc_point_gap(e, o, t, on))
        .chain(ends(on).map(|e| arc_point_gap(e, c, r, arc)))
        .fold(f64::INFINITY, f64::min);
    let d = point_gap(c, o);
    // (about one centre, to rounding, the nearest points are an end's: two stretches that face
    // each other anywhere do so at an end of one)
    if d > near {
        let u = ((o.0 - c.0) / d, (o.1 - c.1) / d);
        let on_c = |k: f64| (c.0 + u.0 * r * k, c.1 + u.1 * r * k);
        let on_o = |k: f64| (o.0 + u.0 * t * k, o.1 + u.1 * t * k);
        for p in [on_c(1.0), on_c(-1.0)] {
            for q in [on_o(1.0), on_o(-1.0)] {
                if holds(arc, p) && holds(on, q) {
                    least = least.min(point_gap(p, q));
                }
            }
        }
        // where the circles cross: `at` along the line of the centres, `half` off it
        let at = 0.5 * (d + (r - t) * (r + t) / d);
        let half = ((r - at) * (r + at)).max(0.0).sqrt();
        if whole <= 0.0 {
            for k in [half, -half] {
                let p = (c.0 + u.0 * at - u.1 * k, c.1 + u.1 * at + u.0 * k);
                if holds(arc, p) && holds(on, p) {
                    return 0.0;
                }
            }
        }
    }
    // (no end and no point on the centres' line taken in: the whole circles' alone)
    if least.is_finite() {
        least.max(whole)
    } else {
        whole
    }
}

/// What a part maps to about an axis.
#[derive(Clone, Copy)]
enum Turn<'a> {
    /// A profile about the line through `o` along the unit `d`: a cone or cylinder cell's (along
    /// a generator), a torus cell's (an arc of its tube) or a circle's piece's (a point).
    Axial { o: Point3, d: Vec3, prof: Prof },
    /// A sphere cell or a circle's piece about centre `c` of radius `r`: about any axis, on the
    /// circle of radius `r` about the foot of `c`. A piece gives its circle's stretch `arc`,
    /// whose heights along the axis are the ends of an arc of that circle.
    Ball {
        c: Point3,
        r: f64,
        arc: Option<(&'a Circle, [f64; 2])>,
    },
    /// A plane cell: the plane's origin `o`, its unit axes `x`, `y` and normal `n`, and the
    /// cell's uv box (the plane is `o + u x + v y`); `rim` its face when the cell may reach
    /// past the face's boundary.
    Flat {
        o: Point3,
        x: Vec3,
        y: Vec3,
        n: Vec3,
        uv: Extent2d,
        rim: Option<Face<'a>>,
    },
    /// A line's piece, from `p0` to `p1`, each `origin + direction t`: `mag` is the most of a
    /// coordinate of either and of the two terms it is the sum of, which may be far larger.
    Line { p0: Point3, p1: Point3, mag: f64 },
}

/// The profiles of `part`: none for a node, a piece of a curve other than a line or a
/// circle, and a cell of another surface; two for a circle's piece (about its axis, and on
/// the sphere about its centre).
fn turns<'a>(part: &Part<'a>) -> [Option<Turn<'a>>; 2] {
    match part {
        Part::Piece(Piece {
            span: Some((Curve::Circle(k), t0, t1)),
            ..
        }) => {
            let (c, r) = (k.frame().origin(), k.radius().mm());
            [
                Some(Turn::Axial {
                    o: c,
                    d: k.frame().z().as_vec(),
                    prof: Prof::Seg([(r, 0.0); 2]),
                }),
                Some(Turn::Ball {
                    c,
                    r,
                    arc: Some((k, [*t0, *t1])),
                }),
            ]
        }
        Part::Piece(Piece {
            span: Some((Curve::Line(k), t0, t1)),
            ..
        }) => [
            Some(Turn::Line {
                p0: k.point(*t0),
                p1: k.point(*t1),
                mag: k.origin().to_vec().max_dimension()
                    + k.direction().max_dimension() * t0.abs().max(t1.abs()),
            }),
            None,
        ],
        _ => cell_turns(part),
    }
}

/// The profiles of a cell, none for a node, a piece and a cell of a surface other than a
/// plane, sphere, cylinder, cone (away from its apex) or torus: two for a sphere's, about its
/// centre whole and about its own axis the band between its circles.
fn cell_turns<'a>(part: &Part<'a>) -> [Option<Turn<'a>>; 2] {
    match part {
        Part::Node(_) | Part::Piece(_) | Part::Rim(_) | Part::Trim(_) => [None, None],
        Part::Cell(c) => {
            let s = c.face.surface();
            let (lo, hi) = (c.uv.min(), c.uv.max());
            // a generator at the cell's middle u: every u gives the same profile
            let at = |o: Point3, d: Vec3, v: f64| {
                let p = s.point(Point2::new(0.5 * (lo.x + hi.x), v));
                (off_line(p, o, d), d.dot(p - o))
            };
            let ends = |o: Point3, d: Vec3| [lo.y, hi.y].map(|v| at(o, d, v));
            // `v` runs along the axis, and against it on a face of reversed sense (a mirrored
            // ball's)
            let up = |f: &Frame, sense: Sense| f.z().as_vec() * sense.sign();
            let one = match s {
                Surface::Cylinder(k) => {
                    let (o, d) = (k.frame().origin(), up(k.frame(), k.sense()));
                    // (as stated: read from its points they take up those' rounding)
                    let r = k.radius().mm();
                    Some(Turn::Axial {
                        o,
                        d,
                        prof: Prof::Seg([(r, lo.y), (r, hi.y)]),
                    })
                }
                Surface::Cone(k) => {
                    // the generator is straight in the half-plane while it keeps to one side
                    // of the apex: the radius `r + tan(half-angle) v` keeps its sign
                    let slope = fmath::tan(k.half_angle());
                    let r = k.radius().mm();
                    if r + slope * lo.y < 0.0 || r + slope * hi.y < 0.0 {
                        return [None, None];
                    }
                    let (o, d) = (k.frame().origin(), k.frame().z().as_vec());
                    let prof = Prof::Seg(ends(o, d));
                    // the radii are sums whose terms may be far larger than themselves: the
                    // allowance for rounding ([`axial_gap`]) is of the profile's own size
                    if r + slope.abs() * lo.y.abs().max(hi.y.abs()) > 8.0 * prof.mag() {
                        return [None, None];
                    }
                    Some(Turn::Axial { o, d, prof })
                }
                Surface::Torus(k) => {
                    let (o, d) = (k.frame().origin(), up(k.frame(), k.sense()));
                    let (c, r) = ((k.major().mm(), 0.0), k.minor().mm());
                    let arc = Arc::over(c, r, [lo.y, hi.y].map(|v| TUBE.angle(v)));
                    Some(Turn::Axial {
                        o,
                        d,
                        prof: Prof::Arc { c, r, arc },
                    })
                }
                Surface::Sphere(k) => {
                    let (o, d) = (k.frame().origin(), up(k.frame(), k.sense()));
                    let r = k.radius().mm();
                    // (past a pole the sphere runs back over itself: the whole circle)
                    let over = [lo.y, hi.y].map(|v| LATITUDE.angle(v));
                    let top = core::f64::consts::FRAC_PI_2 + 16.0 * ROUND;
                    let arc = over
                        .iter()
                        .all(|a| a.abs() <= top)
                        .then(|| Arc::over((0.0, 0.0), r, over))
                        .flatten();
                    let c = (0.0, 0.0);
                    let prof = Prof::Arc { c, r, arc };
                    return [
                        Some(Turn::Ball { c: o, r, arc: None }),
                        Some(Turn::Axial { o, d, prof }),
                    ];
                }
                Surface::Plane(k) => {
                    let f = k.frame();
                    Some(Turn::Flat {
                        o: f.origin(),
                        x: f.x().as_vec(),
                        y: f.y().as_vec(),
                        n: f.z().as_vec(),
                        uv: c.uv,
                        rim: (c.side != UvSide::Inside).then_some(c.face),
                    })
                }
                _ => None,
            };
            [one, None]
        }
    }
}

/// A lower bound on the gap between a point of `a` and one of `b` from their profiles
/// about a shared axis (see the module note), before rounding, `ba` and `bb` their boxes;
/// `None` when the parts have no profiles that pair.
pub(super) fn profile_gap(a: &Part<'_>, ba: &Extent3d, b: &Part<'_>, bb: &Extent3d) -> Option<f64> {
    let (ta, tb) = (turns(a), turns(b));
    let mut best = tubes_gap(a, b);
    for x in ta.into_iter().flatten() {
        for y in tb.into_iter().flatten() {
            best = max_of(best, pair_gap(x, ba, y, bb));
        }
    }
    best
}

/// A lower bound on the gap between two parts from the tubes ([`tube`]) they lie in, and from the
/// tube of one to the plane of the other.
fn tubes_gap(a: &Part<'_>, b: &Part<'_>) -> Option<f64> {
    let (x, y) = (tube(a), tube(b));
    let over = |t: Option<&Tube>, plane: &Part<'_>| {
        let (Some(t), Part::Cell(c)) = (t, plane) else {
            return None;
        };
        let Surface::Plane(k) = c.face.surface() else {
            return None;
        };
        Some(flat_tube_gap(t, k.frame(), c.uv))
    };
    let flat = max_of(over(x.as_ref(), b), over(y.as_ref(), a));
    max_of(flat, x.zip(y).map(|(x, y)| tube_gap(&x, &y)))
}

/// The gap between profile `x` of a part in box `bx` and `y` of one in `by`.
fn pair_gap(x: Turn<'_>, bx: &Extent3d, y: Turn<'_>, by: &Extent3d) -> Option<f64> {
    match (x, y) {
        (Turn::Axial { .. }, Turn::Axial { .. }) => {
            max_of(axial_gap(x, y, by), axial_gap(y, x, bx))
        }
        (Turn::Axial { .. }, Turn::Ball { c, r, .. }) => {
            max_of(axial_gap(x, y, by), arc_ball_gap(x, c, r))
        }
        (Turn::Ball { c, r, .. }, Turn::Axial { .. }) => {
            max_of(axial_gap(y, x, bx), arc_ball_gap(y, c, r))
        }
        (Turn::Axial { .. }, Turn::Flat { .. } | Turn::Line { .. }) => axial_gap(x, y, by),
        (Turn::Flat { .. } | Turn::Line { .. }, Turn::Axial { .. }) => axial_gap(y, x, bx),
        (Turn::Flat { n: na, o: oa, .. }, Turn::Flat { n: nb, o: ob, .. }) => {
            flat_gap(na, oa, nb, ob, by)
        }
        (Turn::Ball { c: ca, r: ra, .. }, Turn::Ball { c: cb, r: rb, .. }) => {
            // two points on spheres are at least the centres' distance less both radii
            // apart, and at least the radii's difference less it
            let d = (ca - cb).length();
            let mag = ca.to_vec().max_dimension() + cb.to_vec().max_dimension() + ra + rb;
            Some((d - ra - rb).max((ra - rb).abs() - d) - 16.0 * ROUND * mag)
        }
        (Turn::Ball { c, r, .. }, Turn::Line { p0, p1, mag: m })
        | (Turn::Line { p0, p1, mag: m }, Turn::Ball { c, r, .. }) => {
            let near = (c - closest_on(p0, p1, c)).length();
            let far = (p0 - c).length().max((p1 - c).length());
            let g = if near > r {
                near - r
            } else if far < r {
                r - far
            } else {
                0.0
            };
            let mag = c.to_vec().max_dimension() + m + r;
            Some(g - 16.0 * ROUND * mag)
        }
        (
            Turn::Ball { c, r, .. },
            Turn::Flat {
                o,
                x,
                y,
                n,
                uv,
                rim,
            },
        )
        | (
            Turn::Flat {
                o,
                x,
                y,
                n,
                uv,
                rim,
            },
            Turn::Ball { c, r, .. },
        ) => {
            // a point of the plane `w` across from the centre's foot is `sqrt(w^2 + h^2)`
            // from the centre, `h` the centre's height over the plane
            let h = n.dot(c - o);
            let (fu, fv) = (x.dot(c - o), y.dot(c - o));
            let (near, far) = flat_span(uv, rim, Point2::new(fu, fv));
            let g = (norm(near, h) - r).max(r - norm(far, h));
            let mag = c.to_vec().max_dimension() + o.to_vec().max_dimension() + r;
            Some(g - 16.0 * ROUND * (mag + fu.abs() + fv.abs() + far))
        }
        (Turn::Flat { o, n, .. }, Turn::Line { p0, p1, mag: m })
        | (Turn::Line { p0, p1, mag: m }, Turn::Flat { o, n, .. }) => {
            let (h0, h1) = (n.dot(p0 - o), n.dot(p1 - o));
            let g = if h0 * h1 > 0.0 {
                h0.abs().min(h1.abs())
            } else {
                0.0
            };
            let mag = o.to_vec().max_dimension() + m;
            Some(g - 16.0 * ROUND * mag)
        }
        // (two lines are their own tubes: [`tubes_gap`])
        (Turn::Line { .. }, Turn::Line { .. }) => None,
    }
}

/// The discs of the plane faces a search meets ([`disc`]), each body's by itself: they are read
/// from the faces' edges alone, so each is worked out once, and so is what the trims of a face of
/// the other body leave between them and its centre.
#[derive(Default)]
pub(super) struct Discs {
    own: [BTreeMap<FaceId, Option<(Point3, f64)>>; 2],
    /// How near and how far each disc's centre comes to a face of the other body
    /// ([`reach_within`]).
    reach: [Reaches; 2],
}

/// By the disc's face and the other body's; `None` for a boundary left unread.
type Reaches = BTreeMap<(FaceId, FaceId), Option<(f64, f64)>>;

/// The most that is read of a face's trims for [`Discs::gap`], a unit a use and one a knot of a
/// spline: the containment of the disc's centre can't be stopped, so a longer boundary is left to
/// the other bounds.
const MOST_READ: u64 = 1024;

impl Discs {
    /// A lower bound on the distance between a cell `a` of a plane face of the first body and one
    /// `b` of the second, both reaching their trims, from either face's disc: every point of a face is at
    /// most `r` from its disc's centre `c` ([`disc`]), and the other cell's points are at least
    /// `near` from `c`'s foot in their plane and `h` across it, so `sqrt(near^2 + h^2) - r`. The
    /// radius is only subtracted: unlike the circle in [`pair_gap`], a disc has an interior.
    /// Coplanar caps can be separated by a narrow annulus (#655): the planes' gap alone vanishes,
    /// and boxes along the rims part only at the gap's scale.
    // perf: a unit an edge read: a face's own once a search, up to the first that is no circle,
    // and all of the other face's once for each pair of faces where the first has a disc
    ///
    /// # Errors
    /// The budget's and the stop's, asked before each edge is read: of the walk they end nothing
    /// is kept, and a budget that runs out is charged at most one unit past its limit.
    pub(super) fn gap(
        &mut self,
        a: &Part<'_>,
        b: &Part<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BodyqError> {
        self.gap_by(a, b, &mut |units| {
            stop.check()?;
            Ok(budget.charge(units.min(budget.remaining().saturating_add(1)))?)
        })
    }

    /// [`Discs::gap`], told by `ask` how many units it reads next, or 0 where it only offers to
    /// stop; its error ends the read.
    fn gap_by<E>(
        &mut self,
        a: &Part<'_>,
        b: &Part<'_>,
        ask: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<f64>, E> {
        let plane = |p: &Part<'_>| match p {
            Part::Cell(c) => {
                matches!(c.face.surface(), Surface::Plane(_)) && c.side != UvSide::Inside
            }
            _ => false,
        };
        if !(plane(a) && plane(b)) {
            return Ok(None);
        }
        let mut best = None;
        let kept = self.own.iter_mut().zip(&mut self.reach);
        for ((own, reach), (cap, flat)) in kept.zip([(a, b), (b, a)]) {
            let (Part::Cell(cap), [Some(flat), _]) = (cap, cell_turns(flat)) else {
                continue;
            };
            let id = cap.face.id();
            let held = if let Some(&d) = own.get(&id) {
                d
            } else {
                let d = disc_by(cap.face, ask)?;
                own.insert(id, d);
                d
            };
            let (
                Some((c, r)),
                Turn::Flat {
                    o,
                    x,
                    y,
                    n,
                    uv,
                    rim: Some(rim),
                },
            ) = (held, flat)
            else {
                continue;
            };
            let w = Point2::new(x.dot(c - o), y.dot(c - o));
            let pair = (id, rim.id());
            let trims = if let Some(&t) = reach.get(&pair) {
                t
            } else {
                let t = reach_within(rim, w, ask)?;
                reach.insert(pair, t);
                t
            };
            let Some(trims) = trims else {
                continue;
            };
            let (near, far) = span_within(uv, Some(trims), w);
            let mag = c.to_vec().max_dimension() + o.to_vec().max_dimension() + r;
            let slack = 16.0 * ROUND * (mag + w.x.abs() + w.y.abs() + far);
            best = max_of(best, Some(norm(near, n.dot(c - o)) - r - slack));
        }
        Ok(best)
    }
}

/// [`face_reach`], `ask` told of each read before it. `None` where the boundary takes more than
/// [`MOST_READ`].
fn reach_within<E>(
    face: Face<'_>,
    w: Point2,
    ask: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<(f64, f64)>, E> {
    let cost = |u: scx_brep::Use<'_>| match u.geom() {
        UseGeom::Pcurve { curve, .. } => match curve {
            Curve2::Nurbs(n) => n.knots().len() as u64,
            // (its curve in space may be a spline of any length)
            Curve2::OnChart(_) => MOST_READ + 1,
            _ => 1,
        },
        UseGeom::Point(_) => 1,
    };
    ask(0)?;
    let mut all = 0_u64;
    for u in face.uses() {
        all = all.saturating_add(cost(u));
        if all > MOST_READ {
            ask(1)?;
            return Ok(None);
        }
    }
    reach_by(face, w, &mut |u| ask(u.map_or(0, cost))).map(Some)
}

/// The larger of two optional bounds.
fn max_of(p: Option<f64>, q: Option<f64>) -> Option<f64> {
    match (p, q) {
        (Some(p), Some(q)) => Some(p.max(q)),
        (p, q) => p.or(q),
    }
}

/// The tube a part lies in: a segment and a radius no point of the part is farther from it. A
/// circle's piece and a sphere cell are within the radius of the centre, a plane cell of a face
/// inside a circle within that one's ([`disc`]), a cylinder or cone cell within its radius (the
/// larger, a cone's being linear in `v`) of its axis between its heights, and a line's piece is
/// itself. All from the numbers the shapes store, in intervals: a point worked out first and
/// padded by its own size leaves out what its terms lost where they cancel. `None` for other
/// parts, and a cone cell not proved to one side of the apex.
fn tube(part: &Part<'_>) -> Option<Tube> {
    let ball = |c: Point3, r: f64| {
        let end = End {
            at: c,
            by: [Ivl::from(0.0); 3],
        };
        Tube { ends: [end; 2], r }
    };
    let along = |o: Point3, d: Vec3, t: [f64; 2], r: f64| Tube {
        ends: t.map(|t| End {
            at: o,
            by: lift(d).map(|x| x * Ivl::from(t)),
        }),
        r,
    };
    // `v` runs along the axis, and against it on a face of reversed sense
    let axis = |f: &Frame, sense: Sense| f.z().as_vec() * sense.sign();
    // (the axes of a frame are square and of length 1 to a few roundings each)
    let out = |r: f64| (Ivl::from(r) * (Ivl::from(1.0) + Ivl::from(2.0 * ROUND))).hi;
    match part {
        Part::Piece(Piece {
            span: Some((curve, t0, t1)),
            ..
        }) => match curve {
            Curve::Circle(k) => Some(ball(k.frame().origin(), out(k.radius().mm()))),
            Curve::Line(k) => Some(along(k.origin(), k.direction(), [*t0, *t1], 0.0)),
            _ => None,
        },
        Part::Cell(c) => {
            let v = [c.uv.min().y, c.uv.max().y];
            match c.face.surface() {
                Surface::Cylinder(k) => {
                    let (f, r) = (k.frame(), out(k.radius().mm()));
                    Some(along(f.origin(), axis(f, k.sense()), v, r))
                }
                Surface::Cone(k) => {
                    let [p, q] =
                        v.map(|v| Ivl::from(k.radius().mm()) + Ivl::from(k.slope()) * Ivl::from(v));
                    let f = k.frame();
                    (p.lo >= 0.0 && q.lo >= 0.0)
                        .then(|| along(f.origin(), axis(f, k.sense()), v, out(p.hi.max(q.hi))))
                }
                Surface::Sphere(k) => Some(ball(k.frame().origin(), out(k.radius().mm()))),
                Surface::Plane(_) => disc(c.face).map(|(c, r)| ball(c, out(r))),
                _ => None,
            }
        }
        // (a trim, or an edge with its trims, is bounded by its edge's tube less the gap: `lower`)
        Part::Node(_) | Part::Piece(_) | Part::Rim(_) | Part::Trim(_) => None,
    }
}

/// A disc, by its centre and radius, that holds the plane face `face`, where its edges are all circles:
/// the face lies in the hull of its trims, each within its use's [`proved_gap`] of its edge. `None`
/// where an edge is no circle or a use has no such proof. The face of a rod's end beside another
/// rod is bounded at once so; its own cells part from the other's wall only as small as the root of the gap,
/// and all along the rim there (row PF8118).
fn disc(face: Face<'_>) -> Option<(Point3, f64)> {
    let Ok(d) = disc_by(face, &mut |_| Ok::<_, Infallible>(()));
    d
}

/// [`disc`], a unit asked of `ask` before each edge is read, up to the first that is no circle, and
/// 0 before each is read again for the radius.
fn disc_by<E>(
    face: Face<'_>,
    ask: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<(Point3, f64)>, E> {
    let circle = |u: scx_brep::Use<'_>| match u.edge().shape() {
        scx_brep::EdgeShape::Curve {
            curve: Curve::Circle(k),
            ..
        } => Some((k.frame().origin(), k.radius().mm())),
        _ => None,
    };
    let mut widest: Option<(Point3, f64)> = None;
    for u in face.uses() {
        ask(1)?;
        let Some(k) = circle(u) else {
            return Ok(None);
        };
        if widest.is_none_or(|w| k.1 > w.1) {
            widest = Some(k);
        }
    }
    let Some((c, mut r)) = widest else {
        return Ok(None);
    };
    for u in face.uses() {
        ask(0)?;
        let (Some((o, k)), Some(gap)) = (circle(u), proved_gap(u)) else {
            return Ok(None);
        };
        let off = if o == c {
            0.0
        } else {
            (o - c).length() + ROUND * (o.to_vec().max_dimension() + c.to_vec().max_dimension())
        };
        r = r.max((off + k + gap) * (1.0 + ROUND));
    }
    Ok(Some((c, r)))
}

/// Every point within `r` of the segment between `ends`.
struct Tube {
    ends: [End; 2],
    r: f64,
}

/// An end of a [`Tube`]'s segment: `at + by`, kept apart so that the difference of two ends far
/// from the origin is rounded by its own size and not by their coordinates'.
#[derive(Clone, Copy)]
struct End {
    at: Point3,
    by: [Ivl; 3],
}

impl End {
    /// The way to it from `o`.
    fn way_from(&self, o: Point3) -> [Ivl; 3] {
        let [x, y, z] = less(lift(self.at.to_vec()), lift(o.to_vec()));
        let [a, b, c] = self.by;
        [x + a, y + b, z + c]
    }

    /// The point, to rounding.
    fn point(&self) -> Point3 {
        let [x, y, z] = self.by.map(Ivl::mid);
        self.at + Vec3::new(x, y, z)
    }
}

/// `a - b`, each coordinate.
fn less(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    let ([ax, ay, az], [bx, by, bz]) = (a, b);
    [ax - bx, ay - by, az - bz]
}

fn lift(v: Vec3) -> [Ivl; 3] {
    [v.x, v.y, v.z].map(Ivl::from)
}

fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// A lower bound on the gap between two parts in tubes about segments (PF2393): the segments'
/// distance less both radii. For any `n`, `n . (q - p)` over `p` on one segment and `q` on the
/// other is least at two of their ends, and `|q - p|` is at least that over `|n|`: worked out
/// in intervals, so it is proved whichever `n` is taken. It is taken across each segment in
/// turn, between the segments seen along that one ([`across`]), and between their [`nearest`]
/// points, which for two segments past each other's ends is across neither; the largest bound
/// is kept.
///
/// Exact to the rounding of the ends' differences for two parallel cylinders whose nearest
/// points lie across both axes, where a part's box and range close only in second order as cells
/// shrink and the nearest points form a whole line: two holes or two rods side by side. (An
/// allowance of 128 roundings of the coordinates stood here. It was wider than the bracket
/// [`super::search`] ends at, so a finer aim was sought in cells all along the line, PF8118.)
fn tube_gap(a: &Tube, b: &Tube) -> f64 {
    let ([a0, a1], [b0, b1]) = (a.ends.map(|e| e.point()), b.ends.map(|e| e.point()));
    let apart = |n: Vec3| {
        let m = lift(n);
        let mut least = f64::INFINITY;
        for p in &a.ends {
            for q in &b.ends {
                let to = less(q.way_from(p.at), p.by);
                least = least.min(dot(m, to).lo);
            }
        }
        // (a NaN, of a direction with no length, bounds nothing)
        let g = (Ivl::from(least) / dot(m, m).sqrt()).lo;
        if g.is_finite() { g } else { 0.0 }
    };
    let (p, q) = nearest([a0, a1], [b0, b1]);
    let g = apart(across(a0, a1, b0, b1))
        .max(apart(across(b0, b1, a0, a1) * -1.0))
        .max(apart(q - p));
    (Ivl::from(g) - Ivl::from(a.r) - Ivl::from(b.r)).lo
}

/// A lower bound on the gap between a torus cell and a ball's part, about centre `c` of radius
/// `r`, wherever `c` stands: the map onto the half-plane takes a point `r` from `c` to one at most
/// `r` from `c`'s own image, and the cell onto its tube's circle, so where that disc is all
/// outside the circle, or all inside it, they are as far apart as the two. Exact for a ball of
/// another radius about a point of the tube's middle circle: the end of a hollow elbow. `None` for
/// other profiles.
fn arc_ball_gap(t: Turn<'_>, c: Point3, r: f64) -> Option<f64> {
    let Turn::Axial {
        o,
        d,
        prof: Prof::Arc { c: q, r: tube, .. },
    } = t
    else {
        return None;
    };
    let at = norm(off_line(c, o, d) - q.0, d.dot(c - o) - q.1);
    let mag = c.to_vec().max_dimension() + o.to_vec().max_dimension() + q.0 + tube + r;
    Some((at - tube - r).max(tube - at - r) - 16.0 * ROUND * mag)
}

/// A lower bound on the gap between a part on a round surface and the points of the plane
/// through `o` with unit normal `n` (PF2425): a point of the part lies within its tube's
/// radius of its axis segment ([`tube`]), whose height over the plane is linear along it,
/// so where both ends are on one side the part is at least the nearer end's height less the
/// radius from the plane. Exact, to rounding, for a cylinder whose axis is parallel to the
/// plane, the nearest points a whole line: a hole beside a plate's side, where the axial
/// bound ([`axial_gap`], for planes square to the axis) gives nothing and a part's box and
/// range close only in second order as cells shrink.
///
/// The cell is `o + u x + v y` over `uv`, whose axes `x` and `y` are square to `n` only to
/// rounding: far out in `uv` its points leave the plane square to `n` by what that comes to, so
/// their heights are taken in too. No more than nought where the heights are not proved apart.
fn flat_tube_gap(tube: &Tube, plane: &Frame, uv: Extent2d) -> f64 {
    let n = lift(plane.z().as_vec());
    let [h0, h1] = tube.ends.map(|e| dot(n, e.way_from(plane.origin())));
    let h = h0.hull(h1);
    let (lo, hi) = (uv.min(), uv.max());
    let cell = dot(n, lift(plane.x().as_vec())) * Ivl::new(lo.x, hi.x)
        + dot(n, lift(plane.y().as_vec())) * Ivl::new(lo.y, hi.y);
    let apart = (h - cell).lo.max((cell - h).lo);
    if apart > 0.0 {
        (Ivl::from(apart) / dot(n, n).sqrt() - Ivl::from(tube.r)).lo
    } else {
        // (a NaN proves nothing either)
        -tube.r
    }
}

/// The way from the segment `a0 a1` to the segment `b0 b1` seen along the first (in the plane
/// square to it, `a` a point and `b` a segment); from `a0` itself when the first has no length.
fn across(a0: Point3, a1: Point3, b0: Point3, b1: Point3) -> Vec3 {
    let u = a1 - a0;
    let len = u.length();
    if !(len > 0.0 && len.is_finite()) {
        return closest_on(b0, b1, a0) - a0;
    }
    let u = u * (1.0 / len);
    let flat = |p: Point3| p - u * u.dot(p - a0);
    closest_on(flat(b0), flat(b1), a0) - a0
}

/// The gap from the profile `axial` (a [`Turn::Axial`]) to the part `other` in box `bx`,
/// seen about `axial`'s axis.
fn axial_gap(axial: Turn<'_>, other: Turn<'_>, bx: &Extent3d) -> Option<f64> {
    let Turn::Axial { o, d, prof } = axial else {
        return None;
    };
    let mut mag = o.to_vec().max_dimension() + scale(bx) + prof.mag();
    let g = match other {
        Turn::Axial {
            o: o2,
            d: d2,
            prof: other,
        } => {
            let sigma = sign(d.dot(d2))?;
            let tilt = (d - d2 * sigma).length();
            let off = d.dot(o2 - o);
            // across: the distance from a point to one axis differs from that to the other
            // by at most the distance from its foot on either axis to the other axis, which
            // is convex along the axis, so greatest at an end of the box's span
            let across = axis_spread(bx, o, d, o2, d2);
            // along: `d . (q - o)` less `sigma d2 . (q - o2) + off` is `(d - sigma d2) . (q - o2)`
            let far = bx.max_distance_to_point(o2);
            let along = tilt * far;
            // the other's heights and the way between the origins, which may be far larger than
            // the parts themselves
            mag += (o2 - o).length() + far + other.mag();
            prof.gap(other.moved(sigma, off)) - across - along
        }
        Turn::Ball { c, r, arc } => {
            // the sphere moved onto the axis by the distance from its centre to the axis
            let zc = d.dot(c - o);
            let ball = Prof::Arc {
                c: (0.0, zc),
                r,
                arc: arc.and_then(|(k, over)| band_of(k, over, d, zc)),
            };
            prof.gap(ball) - off_line(c, o, d)
        }
        Turn::Flat {
            o: p,
            x,
            y,
            n,
            uv,
            rim,
        } => {
            let nd = n.dot(d);
            let sigma = sign(nd)?;
            if nd.abs() < 0.5 {
                return None;
            }
            let tilt = (d - n * sigma).length();
            // where the axis meets the plane, in its uv and along the axis
            let t = n.dot(p - o) / nd;
            let foot = o + d * t - p;
            let (fu, fv) = (foot.dot(x), foot.dot(y));
            let (near, far) = flat_span(uv, rim, Point2::new(fu, fv));
            // a point of the plane `w` from the foot is `w` across the plane's normal, which
            // is within `tilt` of the axis: from the axis `w` times at least `1 - tilt`, and
            // along the axis within `tilt w` of the foot's height
            let s2 = [((near * (1.0 - tilt)).max(0.0), t), (far, t)];
            // the uv's own rounding, which `mag` (the axis and the other part) may not cover
            prof.seg_gap(s2) - tilt * far - 16.0 * ROUND * (far + fu.abs() + fv.abs())
        }
        Turn::Line { p0, p1, mag: m } => {
            mag += m;
            let (q0, q1) = (p0 - o, p1 - o);
            let (z0, z1) = (d.dot(q0), d.dot(q1));
            let w = (p1 - p0).cross(d);
            let wl = w.length();
            if wl <= 1e-9 * (p1 - p0).length() || !wl.is_finite() {
                // along the axis: its distance from the axis moves by at most how far it
                // moves across the axis, `wl`, from either end's
                let (r0, r1) = (off_line(p0, o, d), off_line(p1, o, d));
                prof.seg_gap([(r0, z0), (r1, z1)]) - (r0 - r1).abs() - wl
            } else {
                // in the plane through the line parallel to the axis, `h` off it: a point
                // `s` across the axis's foot in it is `sqrt(s^2 + h^2)`, within `h` of `|s|`,
                // from the axis; `s` is linear along the line, so the profile is within `h`
                // of the chord while `s` keeps its sign
                let nv = w * (1.0 / wl);
                // off a line nearly along the axis `w` is mostly rounding: square it again, and
                // take the farther end's `h`
                let nv = (nv - d * nv.dot(d)).normalized()?.as_vec();
                let h = nv.dot(q0).abs().max(nv.dot(q1).abs());
                let e = d.cross(nv);
                let (s0, s1) = (e.dot(q0), e.dot(q1));
                if s0 * s1 < 0.0 {
                    return None;
                }
                prof.seg_gap([(s0.abs(), z0), (s1.abs(), z1)]) - h
            }
        }
    };
    Some(g - 16.0 * ROUND * mag)
}

/// The arc of the circle about `(0, zc)` that the piece of circle `k` over the angles `over` maps
/// into about the axis along the unit `d` through its centre: the sphere's points between the
/// piece's least and greatest height over its centre, both rounded outward. `None`, the whole
/// circle, where they have no finite bound.
///
/// The heights are `a cos t + b sin t`, not those of the circle's points less its centre: a point
/// loses the last digits of its height to its coordinates, and near a pole of the sphere the
/// radius goes as the root of the height left (row PF6524: 3e-5 of radius at a height of 2^25).
fn band_of(k: &Circle, [t0, t1]: [f64; 2], d: Vec3, zc: f64) -> Option<Arc> {
    let (f, r) = (k.frame(), k.radius().mm());
    let part = |v: Vec3, by: f64| {
        let dot = Ivl::from(v.x) * Ivl::from(d.x)
            + Ivl::from(v.y) * Ivl::from(d.y)
            + Ivl::from(v.z) * Ivl::from(d.z);
        dot * Ivl::from(by)
    };
    let a = part(f.x().as_vec(), r);
    let b = part(f.y().as_vec(), r * k.sense().sign());
    let height = |t: f64| {
        let (s, c) = Ivl::from(t).sin_cos();
        a * c + b * s
    };
    let ends = height(t0).hull(height(t1));
    let amp = (a * a + b * b).sqrt().hi;
    if !(ends.is_finite() && amp.is_finite()) {
        return None;
    }
    let [top, bottom] = peaks([a.mid(), b.mid()], [t0, t1]);
    // (the frame's axes and `d` are unit to rounding)
    let pad = 4.0 * ROUND * r;
    let hi = (if top { amp } else { ends.hi } + pad).min(r);
    let lo = (if bottom { -amp } else { ends.lo } - pad).max(-r);
    let at = |z: f64| (((r - z) * (r + z)).max(0.0).sqrt(), zc + z);
    // the middle of the arc by its angle, which the two ends are as far from
    let turn = |z: f64| fmath::atan2(z, ((r - z) * (r + z)).max(0.0).sqrt());
    let mid = 0.5 * (turn(lo) + turn(hi));
    Some(Arc {
        ends: [at(lo), at(hi)],
        mid: (r * fmath::cos(mid), zc + r * fmath::sin(mid)),
    })
}

/// The least and greatest distance from the point `w` of a plane's uv to the points of the
/// plane cell over `uv` (the uv being the plane's own lengths), narrowed for a cell that
/// may reach past its face's boundary (`rim`) to the face's own reach from `w`.
fn flat_span(uv: Extent2d, rim: Option<Face<'_>>, w: Point2) -> (f64, f64) {
    span_within(uv, rim.map(|face| face_reach(face, w)), w)
}

/// [`flat_span`], the face's own reach from `w` given.
fn span_within(uv: Extent2d, trims: Option<(f64, f64)>, w: Point2) -> (f64, f64) {
    let (lo, hi) = (uv.min(), uv.max());
    let near = norm(w.x - w.x.clamp(lo.x, hi.x), w.y - w.y.clamp(lo.y, hi.y));
    let far = norm(
        (w.x - lo.x).abs().max((w.x - hi.x).abs()),
        (w.y - lo.y).abs().max((w.y - hi.y).abs()),
    );
    let Some((floor, ceil)) = trims else {
        return (near, far);
    };
    // a cell and its face that the bounds leave apart: keep the cell's own
    if floor > ceil {
        return (near, far);
    }
    (near.max(floor), far.min(ceil).max(near.max(floor)))
}

/// How near and how far the point `w` of a plane face's uv comes to the face, the uv being
/// the plane's own lengths. The farthest point of a bounded region is on its boundary; the
/// nearest is too when the face's boundary proves `w` outside it, else the least is 0. The
/// boundary is each use's pcurve within its recorded bound: a circle's exactly, a line's
/// segment by its two ends ([`line_end`]), another curve's by its box over its interval. `(0, inf)` when a use
/// gives no finite answer.
fn face_reach(face: Face<'_>, w: Point2) -> (f64, f64) {
    let Ok(reach) = reach_by(face, w, &mut |_| Ok::<_, Infallible>(()));
    reach
}

/// [`face_reach`], each use named to `ask` before it is read, and none before `w` is placed.
fn reach_by<E>(
    face: Face<'_>,
    w: Point2,
    ask: &mut impl FnMut(Option<scx_brep::Use<'_>>) -> Result<(), E>,
) -> Result<(f64, f64), E> {
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for u in face.uses() {
        ask(Some(u))?;
        let (near, far) = match u.geom() {
            UseGeom::Point(p) => {
                let d = norm(w.x - p.x, w.y - p.y);
                (d, d)
            }
            UseGeom::Pcurve { curve, interval } => {
                let (t0, t1) = (interval.min(), interval.max());
                match curve {
                    Curve2::Circle(k) => {
                        let c = k.frame().origin();
                        let (d, r) = (norm(w.x - c.x, w.y - c.y), k.radius().mm());
                        ((d - r).abs(), d + r)
                    }
                    Curve2::Line(k) => {
                        let [a, b] = [t0, t1].map(|t| line_end(k, t));
                        let off = a.1.max(b.1);
                        let near = point_seg((w.x, w.y), [a.0, b.0]);
                        let far = [a, b].map(|(p, _)| norm(w.x - p.0, w.y - p.1));
                        let (near, far) = (near, far[0].max(far[1]));
                        (near - off, far + off)
                    }
                    _ => {
                        let p = curve.point_over(Ivl::new(t0, t1));
                        let near = norm(
                            (p.x.lo - w.x).max(w.x - p.x.hi).max(0.0),
                            (p.y.lo - w.y).max(w.y - p.y.hi).max(0.0),
                        );
                        let far = norm(
                            (w.x - p.x.lo).abs().max((w.x - p.x.hi).abs()),
                            (w.y - p.y.lo).abs().max((w.y - p.y.hi).abs()),
                        );
                        (near, far)
                    }
                }
            }
        };
        let slack = u.bound().map_or(0.0, |r| r.acc.length().mm());
        if !(near.is_finite() && far.is_finite() && slack.is_finite()) {
            return Ok((0.0, f64::INFINITY));
        }
        least = least.min(near - slack);
        most = most.max(far + slack);
    }
    if !(least.is_finite() && most > 0.0) {
        return Ok((0.0, f64::INFINITY));
    }
    ask(None)?;
    let off = face.contains_uv(w) == Some(UvSide::Outside);
    // the rounding of the distances above, in the uv's own lengths
    let round = 16.0 * ROUND * (w.x.abs() + w.y.abs() + most);
    let floor = if off { (least - round).max(0.0) } else { 0.0 };
    Ok((floor, most + round))
}

/// The point of `k` at `t`, and how far from it, in both axes together, the true one may stand (no
/// point of a segment read between two such ends is farther from the true one than an end is). The
/// two terms are summed exactly: they may be far larger than the end itself, and rounded one by one
/// they moved a side stored from `2^34` out by a whole `2^-19` (row `PF10943`).
// perf: two exact products and sums an end, for each straight trim of a plane face read
fn line_end(k: &scx_curve::Line2, t: f64) -> (Rz, f64) {
    let (o, d, t) = (k.origin(), k.direction(), Expansion::of(t));
    let [x, y] = [(o.x, d.x), (o.y, d.y)]
        .map(|(o, d)| Expansion::of(o).add(&Expansion::of(d).mul(&t)).enclosure());
    ((x.mid(), y.mid()), norm(x.hi - x.lo, y.hi - y.lo))
}

/// The gap between the plane through `oa` with unit normal `na` and the points of the
/// plane through `ob` with unit normal `nb` in box `bx`: `|na . (q - oa)|` for such a
/// point `q`, which is `na . (ob - oa)` plus `(na - sigma nb) . (q - ob)`, since
/// `nb . (q - ob)` is zero: read at the box's middle, less the most the second term changes
/// from there over the box.
fn flat_gap(na: Vec3, oa: Point3, nb: Vec3, ob: Point3, bx: &Extent3d) -> Option<f64> {
    let sigma = sign(na.dot(nb))?;
    let tilt = (na - nb * sigma).length();
    let m = bx.mid();
    let at = na.dot(ob - oa) + (na - nb * sigma).dot(m - ob);
    let mag = oa.to_vec().max_dimension() + ob.to_vec().max_dimension() + scale(bx);
    Some(at.abs() - tilt * bx.max_distance_to_point(m) - 16.0 * ROUND * mag)
}

/// The sign of `x` as `1` or `-1`; `None` for zero or a number that is not finite.
fn sign(x: f64) -> Option<f64> {
    if !x.is_finite() || x == 0.0 {
        None
    } else {
        Some(x.signum())
    }
}

/// The largest coordinate magnitude of a box's corners.
fn scale(b: &Extent3d) -> f64 {
    b.min()
        .to_vec()
        .max_dimension()
        .max(b.max().to_vec().max_dimension())
}

/// The largest coordinate magnitude of a segment's ends.
fn seg_mag(s: [Rz; 2]) -> f64 {
    s.iter().fold(0.0, |m, &(r, z)| m.max(r.abs()).max(z.abs()))
}

/// The point of the segment from `p0` to `p1` nearest `q`.
fn closest_on(p0: Point3, p1: Point3, q: Point3) -> Point3 {
    scx_num::line::nearest_on_segment(q, p0, p1).0
}

/// A point of each of two segments, the nearest to rounding: where the lines come nearest when
/// that falls inside both, else an end and the point of the other segment nearest it.
///
/// Not [`scx_num::line::nearest_on_segments`], which gives one pair by a formula that is mostly
/// rounding where the segments are all but parallel: [`tube_gap`]'s bound would be loose there.
/// The nearest of five pairs is as near as the ends allow.
fn nearest([a0, a1]: [Point3; 2], [b0, b1]: [Point3; 2]) -> (Point3, Point3) {
    let (u, v, w) = (a1 - a0, b1 - b0, a0 - b0);
    let (aa, bb, ab) = (u.dot(u), v.dot(v), u.dot(v));
    let den = aa * bb - ab * ab;
    let s = (ab * v.dot(w) - bb * u.dot(w)) / den;
    let t = (aa * v.dot(w) - ab * u.dot(w)) / den;
    let inside = (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t);
    let (s, t) = if inside { (s, t) } else { (0.0, 0.0) };
    [
        (a0 + u * s, b0 + v * t),
        (a0, closest_on(b0, b1, a0)),
        (a1, closest_on(b0, b1, a1)),
        (closest_on(a0, a1, b0), b0),
        (closest_on(a0, a1, b1), b1),
    ]
    .into_iter()
    .min_by(|x, y| x.0.distance(x.1).total_cmp(&y.0.distance(y.1)))
    .unwrap_or((a0, b0))
}

/// `sqrt(a^2 + b^2)`.
fn norm(a: f64, b: f64) -> f64 {
    (a * a + b * b).sqrt()
}

/// The distance from `p` to the segment `s`.
fn point_seg(p: Rz, s: [Rz; 2]) -> f64 {
    let [p, a, b] = [p, s[0], s[1]].map(|(r, z)| Point2::new(r, z));
    let off = p - scx_num::line::nearest_on_segment_2d(p, a, b).0;
    norm(off.x, off.y)
}

/// `(b - a) x (c - a)`.
fn orient(a: Rz, b: Rz, c: Rz) -> f64 {
    (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
}

/// The distance between segments `p` and `q`: zero when they cross, else the least of
/// their ends' distances to the other (a near-crossing the signs miss has an end near the
/// other segment).
fn seg_gap(p: [Rz; 2], q: [Rz; 2]) -> f64 {
    let crosses = orient(p[0], p[1], q[0]) * orient(p[0], p[1], q[1]) < 0.0
        && orient(q[0], q[1], p[0]) * orient(q[0], q[1], p[1]) < 0.0;
    if crosses {
        return 0.0;
    }
    point_seg(p[0], q)
        .min(point_seg(p[1], q))
        .min(point_seg(q[0], p))
        .min(point_seg(q[1], p))
}

/// The distance between segment `s` and the circle about `c` of radius `r`: from outside
/// it, the segment's least distance to `c` less `r`; from inside, `r` less its greatest;
/// zero when it crosses.
fn circle_gap(s: [Rz; 2], c: Rz, r: f64) -> f64 {
    let near = point_seg(c, s);
    let far = s
        .iter()
        .map(|&(x, y)| norm(x - c.0, y - c.1))
        .fold(0.0, f64::max);
    if near > r {
        near - r
    } else if far < r {
        r - far
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::super::exact;
    use scx_brep::Document;
    use scx_brep::iso_face::{box_loops, iso_sheet};
    use scx_curve::Line;
    use scx_num::extent1d::Extent1d;
    use scx_num::units::Length;
    use scx_surface::Plane;
    use scx_testkit::bodies::made::block;

    use super::super::{Cell, Of, lower, piece, tops};
    use super::*;

    #[test]
    fn segments_apart_crossing_and_touching() {
        let a = [(0.0, 0.0), (1.0, 0.0)];
        assert!((seg_gap(a, [(0.0, 1.0), (1.0, 1.0)]) - 1.0).abs() < 1e-15);
        assert_eq!(seg_gap(a, [(0.5, -1.0), (0.5, 1.0)]), 0.0);
        assert!((seg_gap(a, [(2.0, 0.0), (3.0, 0.0)]) - 1.0).abs() < 1e-15);
        assert!((seg_gap(a, [(2.0, 1.0); 2]) - 2.0_f64.sqrt()).abs() < 1e-15);
        assert!(seg_gap(a, [(1.0, 0.0), (1.0, 2.0)]).abs() < 1e-15);
    }

    /// Points of a tilted plane in a box are nowhere nearer the level plane than the bound
    /// says, at every tilt: the bound read only at the planes' origins proved an edge lying on
    /// a plate a sixth of a unit off it (row PF6604).
    #[test]
    fn a_tilted_planes_bound_is_under_every_point() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        for step in 0..90_u32 {
            let t = f64::from(step).to_radians();
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            // a unit square from the line z = lift over the x axis, up its slope, its plane's
            // origin at the far corner
            for lift in [0.0, 0.25] {
                let at = |u: f64, v: f64| Point3::new(u, v * c, lift + v * s);
                let bx = Extent3d::from_corners(at(0.0, 0.0), at(1.0, 1.0)).unwrap();
                for n in [Vec3::new(0.0, -s, c), Vec3::new(0.0, s, -c)] {
                    let o = Point3::new(0.0, 0.0, 0.0);
                    let g = flat_gap(up, o, n, at(1.0, 1.0), &bx).unwrap();
                    assert!(g <= lift, "tilt {step} lift {lift}: {g}");
                    if step == 0 {
                        assert!((g - lift).abs() < 1e-12, "lift {lift}: {g}");
                    }
                }
            }
        }
    }

    /// A line a hair off the axis's direction is no farther from a part about the axis than its
    /// own points, at every lean about the one below which it is taken as parallel.
    #[test]
    fn a_line_nearly_along_the_axis_is_no_farther_than_its_ends() {
        // the line runs inside the tube, 0.1 off its axis: the end farther out is the nearer.
        // Its heights are on both sides of the axis's origin, then on one
        for k in 0..200_u32 {
            let t = 0.1 + 0.15 * f64::from(k);
            let d = Vec3::new(fmath::cos(t), fmath::sin(t), 0.3 * t);
            let d = d * (1.0 / d.length());
            let x = Vec3::Z.cross(d);
            let x = x * (1.0 / x.length());
            let axial = Turn::Axial {
                o: Point3::new(0.0, 0.0, 0.0),
                d,
                prof: Prof::Seg([(10.0, -50.0), (10.0, 130.0)]),
            };
            for (lean, z) in [1.2e-9, 2e-9, 1e-8, 1e-7]
                .iter()
                .flat_map(|&l| [(l, -40.0), (l, 40.0)])
            {
                let p0 = (x * 0.1 + d * z).to_point();
                let p1 = p0 + d * 80.0 + d.cross(x) * (80.0 * lean);
                let least = [p0, p1].map(|p| 10.0 - p.to_vec().cross(d).length() / d.length());
                let mag = p0.max_dimension().max(p1.max_dimension());
                let line = Turn::Line { p0, p1, mag };
                let bx = Extent3d::spanning(p0, p1).unwrap();
                if let Some(g) = axial_gap(axial, line, &bx) {
                    let least = least[0].min(least[1]);
                    assert!(g <= least + 1e-12, "{k} {lean} {z}: {g} {least}");
                }
            }
        }
    }

    #[test]
    fn skew_and_parallel_segments() {
        let p = |x, y, z| Point3::new(x, y, z);
        let gap = |a0: Point3, a1: Point3, b0: Point3, b1: Point3| {
            let line = |q: Point3, r: Point3| about(q, r - q, [0.0, 1.0], 0.0);
            tube_gap(&line(a0, a1), &line(b0, b1))
        };
        let near = |g: f64, exact: f64| assert!(g <= exact && exact - g < 1e-14, "{g} {exact}");
        // crossing 1 apart, side by side, and past each other's ends
        let a = [p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0)];
        near(gap(a[0], a[1], p(1.0, -1.0, 1.0), p(1.0, 1.0, 1.0)), 1.0);
        near(gap(a[0], a[1], p(1.0, 1.0, 0.0), p(3.0, 1.0, 0.0)), 1.0);
        let past = gap(a[0], a[1], p(3.0, 0.0, 1.0), p(3.0, 0.0, 3.0));
        near(past, 2.0_f64.sqrt().next_up());
        // crossing at 1e-7 rad, 1e-3 apart: no more than that, however the crossing is placed
        let b = [p(0.0, -1e-7, 1e-3), p(2.0, 1e-7, 1e-3)];
        assert!(gap(a[0], a[1], b[0], b[1]) <= 1e-3);
    }

    /// The tube of radius `r` about the segment from `o` along `d` over `t`.
    fn about(o: Point3, d: Vec3, t: [f64; 2], r: f64) -> Tube {
        Tube {
            ends: t.map(|t| End {
                at: o,
                by: lift(d).map(|x| x * Ivl::from(t)),
            }),
            r,
        }
    }

    #[test]
    fn tubes_about_parallel_and_skew_axes() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let c = Point3::new(30.0, 0.0, 0.0);
        let hole = |o, r| about(o, Vec3::Z, [0.0, 10.0], r);
        // two parallel holes, radii 3 and 4, axes 30 apart: 23, to rounding
        let g = tube_gap(&hole(o, 3.0), &hole(c, 4.0));
        assert!(g <= 23.0 && 23.0 - g < 1e-13, "{g}");
        // a ball of radius 2 about a point 10 over the hole's top: 10 - 3 - 2 at most
        let ball = about(Point3::new(0.0, 0.0, 20.0), Vec3::Z, [0.0; 2], 2.0);
        let g = tube_gap(&hole(o, 3.0), &ball);
        assert!(g <= 10.0 - 3.0 - 2.0 + 1e-12, "{g}");
        // skew axes 5 apart (x along z at the origin, y along x at height 5 off y)
        let across = about(Point3::new(-10.0, 5.0, 4.0), Vec3::X, [0.0, 20.0], 1.0);
        let g = tube_gap(&hole(o, 3.0), &across);
        assert!(g <= 5.0 - 3.0 - 1.0 && 1.0 - g < 1e-13, "{g}");
        // to a few roundings of the distance, however far off the two stand (PF8118)
        let far = Vec3::new(2.0e6, -4.0e6, 1.0e6);
        let g = tube_gap(&hole(o + far, 3.0), &hole(c + far, 4.0));
        assert!(g <= 23.0 && 23.0 - g < 1e-13, "{g}");
    }

    #[test]
    fn a_tube_beside_a_plane_or_an_edge_is_its_nearer_reach_less_its_radius() {
        let o = Point3::new(1.5, -2.0, 0.0);
        let hole = about(o, Vec3::Z, [0.0, 10.0], 3.0);
        let plane = |o, n| Frame::new(o, n, Vec3::X).unwrap();
        let cell = Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap();
        // a side parallel to the axis, 12 from it: 9, to rounding
        let side = Point3::new(1.5, 10.0, 4.0);
        let g = flat_tube_gap(&hole, &plane(side, Vec3::new(0.0, -1.0, 0.0)), cell);
        assert!(g <= 9.0 && 9.0 - g < 1e-12, "{g}");
        // a plane leaning over the axis: the nearer end is 4 under it, so 4 - 3 (the wall is
        // truly 2.2 from it)
        let n = Vec3::new(0.0, 0.6, 0.8);
        let g = flat_tube_gap(&hole, &plane(o + n * 12.0, n), cell);
        assert!(g <= 1.0 && 1.0 - g < 1e-12, "{g}");
        // a straight edge square to the axis, 17 from it: 14
        let edge = about(Point3::new(-20.0, 15.0, 4.0), Vec3::X, [0.0, 40.0], 0.0);
        let g = tube_gap(&hole, &edge);
        assert!(g <= 14.0 && 14.0 - g < 1e-12, "{g}");
        // a plane the axis crosses gives nothing
        assert!(flat_tube_gap(&hole, &plane(o + Vec3::Z * 5.0, Vec3::Z), cell) < 0.0);
    }

    /// A plane cell `2^20` out along both axes of a frame whose stored axes are square only to
    /// eight roundings: its middle stands `2e-9` nearer a line than the plane square to the stored
    /// normal does, with both boxes of order one. No bound may be past that point's distance.
    #[test]
    fn a_plane_cell_far_out_in_uv_is_bounded_by_its_own_points() {
        let out = 1_048_576.0;
        let z = Vec3::new(0.8, 0.6, 0.0);
        let x = Vec3::new(
            0.424_264_068_711_929_84,
            -0.565_685_424_949_236_9,
            core::f64::consts::FRAC_1_SQRT_2,
        );
        let y = *Frame::from_axes(Point3::ORIGIN, x, z).unwrap().y();
        let origin = Point3::new(0.0, 0.0, -out * (x.z - y.z));
        let frame = Frame::from_axes(origin, x, z).unwrap();
        let uv = Extent2d::from_bounds(out - 1.0, -out - 1.0, out + 1.0, 1.0 - out).unwrap();
        let plane = Plane::new(frame);
        let net = plane.to_nurbs(&uv).unwrap();
        let (body, id) = iso_sheet(
            &Surface::Plane(plane),
            &net,
            box_loops(&net.domain()).unwrap(),
            true,
            &mut Budget::unlimited(),
            Document::default(),
        )
        .unwrap();
        let face = body.face(id).unwrap();
        let bx = face.surface().box_over(uv).unwrap();
        let side = UvSide::Inside;
        let cell = Part::Cell(Cell { face, uv, bx, side });
        let line = Line::new(Point3::new(0.8, 0.6, 0.0), Vec3::Z).unwrap();
        let curve = Curve::Line(line);
        let over = Extent1d::new(-1.0, 1.0).unwrap();
        let post = Part::Piece(piece(Of::Probe(&curve, over), Some((&curve, -1.0, 1.0))).unwrap());
        // the middle of the cell, `out (x - y)` with the origin's height taken off it
        let middle = (x - y) * out;
        let want = fmath::hypot(0.8 - middle.x, 0.6 - middle.y);
        assert!(want < 1.0 - 1.8e-9, "{want}");
        for (p, q) in [(&cell, &post), (&post, &cell)] {
            let g = tubes_gap(p, q).unwrap();
            assert!(g <= want && want - g < 1e-6, "{g} {want}");
            assert!(lower(p, q) <= want, "{}", lower(p, q));
        }
    }

    /// A line whose end is the small sum of two large terms: at `x = -16385 + (1 + 2^-14) t`,
    /// `t = 16384 + 2^-26`, the product loses `2^-40` before the sum, so the end worked out in
    /// floating point is `9e-13` short of the true one, `2^-26 + 2^-40`, with coordinates of
    /// order one. No bound to a plane or a line across it may be past the true distance.
    #[test]
    fn a_line_whose_end_cancels_is_bounded_by_its_true_end() {
        // 2^-14 and 2^-26
        let (tilt, past) = (1.0 / 16384.0, 1.0 / 67_108_864.0);
        let t = 16384.0 + past;
        let line = Line::new(
            Point3::new(-16385.0, 0.0, 0.0),
            Vec3::new(1.0 + tilt, 0.0, 0.0),
        )
        .unwrap();
        let curve = Curve::Line(line);
        // the true distance from the end to x = 1, exact in floating point
        let want = 1.0 - (past + tilt * past);
        let over = Extent1d::new(t - 1.0, t).unwrap();
        let end = Part::Piece(piece(Of::Probe(&curve, over), Some((&curve, t - 1.0, t))).unwrap());
        let frame = Frame::new(Point3::new(1.0, -0.5, -0.5), Vec3::X, Vec3::Y).unwrap();
        let slab = block(&frame, [Length::from_mm(1.0); 3], &Document::default())
            .unwrap()
            .body;
        let near = slab
            .faces()
            .find(|f| f.bounding_box().is_some_and(|b| b.max().x < 1.5))
            .unwrap()
            .id();
        let side = tops(&slab, Some(&[near])).unwrap().remove(0);
        for (p, q) in [(&end, &side), (&side, &end)] {
            assert!(lower(p, q) <= want, "{}", lower(p, q));
            let g = tubes_gap(p, q).unwrap();
            assert!(g <= want && want - g < 1e-10, "{g}");
        }
        let g = tube_gap(
            &about(line.origin(), line.direction(), [t - 1.0, t], 0.0),
            &about(Point3::new(1.0, -1.0, 0.0), Vec3::Y, [0.0, 2.0], 0.0),
        );
        assert!(g <= want && want - g < 1e-10, "{g}");
    }

    #[test]
    fn an_arc_s_bounds_are_its_distances() {
        let c = (5.0, 1.0);
        let at = |t: f64, r: f64| (c.0 + r * fmath::cos(t), c.1 + r * fmath::sin(t));
        let arc = |t0: f64, t1: f64, r: f64| {
            let q = [at(t0, r), at(t1, r)];
            let mid = at(0.5 * (t0 + t1), r);
            Prof::Arc {
                c,
                r,
                arc: (t1 - t0 < core::f64::consts::TAU).then_some(Arc { ends: q, mid }),
            }
        };
        let steps =
            |t0: f64, t1: f64| (0..=400).map(move |i| t0 + (t1 - t0) * f64::from(i) / 400.0);
        // a slab under the tube, and a tube within it: the gap is one number all round
        let turn = core::f64::consts::TAU;
        let slab = [(0.0, -2.0), (9.0, -2.0)];
        assert!((arc(0.0, turn, 2.0).seg_gap(slab) - 1.0).abs() < 1e-14);
        assert!((arc(0.0, 1.0, 2.0).gap(arc(0.0, turn, 1.5)) - 0.5).abs() < 1e-14);
        for i in 0..24 {
            let t0 = f64::from(i) * turn / 24.0;
            for span in [0.05, 0.7, 2.5, 5.0] {
                let p = arc(t0, t0 + span, 2.0);
                let s = [(7.5, 2.0), (3.0, 4.5)];
                let near = |f: &dyn Fn(Rz) -> f64| {
                    steps(t0, t0 + span)
                        .map(|t| f(at(t, 2.0)))
                        .fold(f64::INFINITY, f64::min)
                };
                let true_seg = near(&|q| point_seg(q, s));
                assert!(p.seg_gap(s) <= true_seg + 1e-12, "{i} {span}");
                // (a sample is half a step, and the arc's least is no farther from one)
                let step = 2.0 * span / 400.0;
                assert!(p.seg_gap(s) > true_seg - step, "{i} {span}");
                let (o, r) = ((0.0, 2.0), 3.5);
                let true_ball = near(&|q| (norm(q.0 - o.0, q.1 - o.1) - r).abs());
                let ball = p.gap(Prof::Arc { c: o, r, arc: None });
                assert!(ball <= true_ball + 1e-12, "{i} {span}");
                assert!(ball > true_ball - step, "{i} {span}");
                // another arc, its own samples too
                let q = arc(2.0, 3.0, 1.2).moved(1.0, 0.7);
                let on_q = |t: f64| (c.0 + 1.2 * fmath::cos(t), c.1 + 0.7 + 1.2 * fmath::sin(t));
                let true_arc = near(&|x| {
                    steps(2.0, 3.0)
                        .map(|t| point_gap(x, on_q(t)))
                        .fold(f64::INFINITY, f64::min)
                });
                assert!(p.gap(q) <= true_arc + 1e-12, "{i} {span}");
                assert!(p.gap(q) > true_arc - step - 0.003, "{i} {span}");
                // and one of the same circle: the chord between the nearer ends
                let beyond = arc(t0 + span + 0.1, t0 + span + 0.3, 2.0);
                let chord = |x: f64| 4.0 * fmath::sin(0.5 * x);
                let want = chord(0.1).min(chord((turn - span - 0.3).min(core::f64::consts::PI)));
                assert!((p.gap(beyond) - want).abs() < 1e-12, "{i} {span}");
                let moved = p.moved(-1.0, 3.0);
                let turned = [(7.5, 1.0), (3.0, -1.5)];
                assert!((moved.seg_gap(turned) - p.seg_gap(s)).abs() < 1e-12);
            }
        }
    }

    /// A meridian's stretch maps into the arc between its heights, a slanted circle's between
    /// its own, the top taken in where the stretch runs over it.
    #[test]
    fn a_circle_s_stretch_maps_between_its_heights() {
        let z = Vec3::Z;
        let frame = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
        let k = Circle::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
        for (t0, t1) in [(0.1, 0.6), (0.3, 2.0), (-1.0, 0.4), (2.0, 5.0)] {
            let a = band_of(&k, [t0, t1], z, 1.0).unwrap();
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for i in 0..=2000 {
                let q = k.point(t0 + (t1 - t0) * f64::from(i) / 2000.0);
                (lo, hi) = (lo.min(q.z), hi.max(q.z));
                let p = (off_line(q, Point3::ORIGIN, z), 1.0 + q.z);
                assert!(a.holds(p, 1e-12), "{t0} {t1} {i}");
            }
            assert!((a.ends[0].1 - 1.0 - lo).abs() < 2e-6 && a.ends[0].1 - 1.0 <= lo);
            assert!((a.ends[1].1 - 1.0 - hi).abs() < 2e-6 && a.ends[1].1 - 1.0 >= hi);
        }
    }

    /// The piece of `c` over `t0..t1`, of no body.
    fn part(c: &Curve, t0: f64, t1: f64) -> Part<'_> {
        let over = Extent1d::new(t0, t1).unwrap();
        Part::Piece(piece(Of::Probe(c, over), Some((c, t0, t1))).unwrap())
    }

    fn circle(o: Point3, z: Vec3, x: Vec3, r: f64) -> Curve {
        let frame = Frame::new(o, z, x).unwrap();
        let r = Length::from_mm(r);
        Curve::Circle(Circle::new(frame, r, Sense::Forward).unwrap())
    }

    /// Both orders' bounds on the distance between `a` and `b`.
    fn both(a: &Part<'_>, b: &Part<'_>) -> [f64; 2] {
        [lower(a, b), lower(b, a)]
    }

    /// A meridian's stretch that ends just short of the pole meets the level circle through that
    /// end, at the origin and 2^25 up, where the end's height is rounded by more than it is under
    /// the pole's: no bound may part them (3.2e-5 was proved up there). The circle a tenth higher
    /// is parted.
    #[test]
    fn a_stretch_ending_by_the_pole_meets_its_end_s_circle_far_up() {
        for up in [0.0, 33_554_432.0] {
            let o = Point3::new(0.0, 0.0, up);
            let t0 = 0.000_09;
            // the point at `t` is (sin t, 0, up + cos t)
            let ball = circle(o, Vec3::Y, Vec3::Z, 1.0);
            let end = ball.point(t0);
            assert!(
                (end.x - fmath::sin(t0)).abs() < 1e-15 && end.y == 0.0,
                "{end:?}"
            );
            let meridian = part(&ball, t0, 0.1);
            let level = |z: f64| circle(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X, fmath::sin(t0));
            let (at, over) = (level(end.z), level(end.z + 0.1));
            let turn = core::f64::consts::TAU;
            assert_eq!(both(&meridian, &part(&at, 0.0, turn)), [0.0; 2], "{up}");
            for g in both(&meridian, &part(&over, 0.0, turn)) {
                assert!(g > 0.099 && g <= 0.100_01, "{up}: {g}");
            }
        }
    }

    /// Every level circle on a cell of a ball, torus, rod or cone meets it, as made and
    /// mirrored, where `v` runs against the frame's axis: no bound parts them. A ball's and
    /// a torus's profile read along the axis alone put the mirrored cell at the other end, and
    /// proved a gap to what it touches (row PF7298).
    #[test]
    fn a_mirrored_cell_meets_every_circle_on_it() {
        use scx_num::math::Affine;
        use scx_num::units::Length;
        use scx_testkit::bodies::made::{cone, cylinder, sphere, torus};
        let (doc, mm) = (Document::default(), Length::from_mm);
        let o = Point3::new(0.0, 0.0, 3.0);
        let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let mirror = Affine::reflection(o, Vec3::Z).unwrap();
        for (name, made) in [
            ("ball", sphere(&f, mm(10.0), &doc).unwrap().body),
            ("ring", torus(&f, mm(20.0), mm(10.0), &doc).unwrap().body),
            ("rod", cylinder(&f, mm(5.0), mm(8.0), &doc).unwrap().body),
            (
                "cone",
                cone(&f, [mm(5.0), mm(2.0)], mm(8.0), &doc).unwrap().body,
            ),
        ] {
            let mut draft = made.edit();
            draft.transform(&mirror, &doc).unwrap();
            let mirrored = draft.finish(&doc).unwrap().0;
            let mut senses = Vec::new();
            for body in [&made, &mirrored] {
                let round = |f: &Face<'_>| !matches!(f.surface(), Surface::Plane(_));
                let face = body.faces().find(round).unwrap();
                let s = face.surface();
                senses.push(match s {
                    Surface::Sphere(k) => k.sense(),
                    Surface::Torus(k) => k.sense(),
                    Surface::Cylinder(k) => k.sense(),
                    Surface::Cone(k) => k.sense(),
                    _ => panic!("{name}"),
                });
                let whole = face.uv_box().unwrap();
                let (lo, size) = (whole.min(), whole.size());
                for (a, b) in [(0.0, 0.25), (0.5, 0.625), (0.75, 1.0), (0.1, 0.3)] {
                    let (v0, v1) = (lo.y + size.y * a, lo.y + size.y * b);
                    let uv = Extent2d::from_bounds(lo.x, v0, lo.x + 0.25 * size.x, v1).unwrap();
                    let bx = s.box_over(uv).unwrap();
                    let side = UvSide::Inside;
                    let cell = Part::Cell(Cell { face, uv, bx, side });
                    for i in 1..16 {
                        let v = v0 + (v1 - v0) * f64::from(i) / 16.0;
                        let p = s.point(Point2::new(lo.x + 0.1 * size.x, v));
                        let r = off_line(p, o, Vec3::Z);
                        let k = circle(Point3::new(0.0, 0.0, p.z), Vec3::Z, Vec3::X, r);
                        let level = part(&k, 0.0, core::f64::consts::TAU);
                        let what = format!("{name} {:?} {a}..{b} at {v}", senses.last());
                        assert_eq!(both(&cell, &level), [0.0; 2], "{what}");
                    }
                }
            }
            assert_ne!(senses[0], senses[1], "{name}");
        }
    }

    /// Every level circle on a ball's cell or a torus's meets it, wherever the cell's `v` starts
    /// and ends and however far off the origin: no bound parts them. `v` is not in step with the
    /// angle, so a stretch read from the point at the cell's middle `v` left out up to 0.3 at one
    /// end of a ball of radius 10.
    #[test]
    fn a_cell_meets_every_circle_on_it() {
        use scx_num::units::Length;
        use scx_testkit::bodies::made::{sphere, torus};
        let doc = Document::default();
        for up in [0.0, 1e6] {
            let o = Point3::new(0.0, 0.0, up);
            let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            let mm = Length::from_mm;
            let ball = sphere(&frame, mm(10.0), &doc).unwrap().body;
            let ring = torus(&frame, mm(20.0), mm(10.0), &doc).unwrap().body;
            for (name, body) in [("ball", &ball), ("ring", &ring)] {
                let face = body.faces().next().unwrap();
                let s = face.surface();
                for (v0, v1) in [
                    (0.0, 0.25),
                    (0.25, 0.5),
                    (0.5, 0.625),
                    (0.1, 0.9),
                    (0.75, 1.0),
                    (0.0, 0.999),
                ] {
                    let uv = Extent2d::from_bounds(0.0, v0, 0.25, v1).unwrap();
                    let bx = s.box_over(uv).unwrap();
                    let side = UvSide::Inside;
                    let cell = Part::Cell(Cell { face, uv, bx, side });
                    for i in 1..64 {
                        let v = v0 + (v1 - v0) * f64::from(i) / 64.0;
                        let p = s.point(Point2::new(0.1, v));
                        let r = off_line(p, o, Vec3::Z);
                        let k = circle(Point3::new(0.0, 0.0, p.z), Vec3::Z, Vec3::X, r);
                        let level = part(&k, 0.0, core::f64::consts::TAU);
                        assert_eq!(
                            both(&cell, &level),
                            [0.0; 2],
                            "{name} {up} {v0}..{v1} at {v}"
                        );
                    }
                }
            }
        }
    }

    /// #655: two round caps are no farther apart than their points, one cap leaning any way, at
    /// home and far from the origin, in either order; level with each other the bound is their gap.
    #[test]
    fn a_cap_beside_a_cap_is_bounded_by_its_disc() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let (r, s) = (10.0, 3.0);
        for out in [0.0, 1e5, 1_048_576.0] {
            let o = Point3::new(out, -out, out);
            // (what the coordinates round to there)
            let slack = 1e-13 + 8.0 * f64::EPSILON * out;
            for gap in [1e-2, 1e-4, 2e-5] {
                for lean in [0.0, 1e-6, 1e-3, 0.3, 1.5, 3.0] {
                    for lift in [0.0, 1e-5, 0.7] {
                        let level = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
                        // turned about the line where the two rims are nearest
                        let (sin, cos) = (fmath::sin(lean), fmath::cos(lean));
                        let (x, z) = (Vec3::new(cos, 0.0, sin), Vec3::new(-sin, 0.0, cos));
                        let c = o + Vec3::new(r + gap, 0.0, lift) + x * s;
                        let turned = Frame::new(c, z, x).unwrap();
                        let made = [(level, r), (turned, s)].map(|(f, r)| {
                            let deep = Frame::new(
                                f.origin() - f.z().as_vec(),
                                f.z().as_vec(),
                                f.x().as_vec(),
                            );
                            let b = scx_testkit::bodies::made::cylinder(
                                &deep.unwrap(),
                                mm(r),
                                mm(1.0),
                                &doc,
                            );
                            b.unwrap().body
                        });
                        let caps = made.each_ref().map(|b| {
                            let top = b.faces().find(|f| match (f.surface(), disc(*f)) {
                                (Surface::Plane(_), Some((at, _))) => [level, turned]
                                    .iter()
                                    .any(|t| (at - t.origin()).length() < 0.1),
                                _ => false,
                            });
                            let face = top.unwrap();
                            let uv = face.uv_box().unwrap();
                            let bx = face.surface().box_over(uv).unwrap();
                            let side = UvSide::Near;
                            Part::Cell(Cell { face, uv, bx, side })
                        });
                        // the least distance of the turned rim's points from the level disc
                        let truth = (0..=360)
                            .map(|i| f64::from(i) * core::f64::consts::PI / 180.0)
                            .map(|t| {
                                let y = turned.y().as_vec() * (s * fmath::sin(t));
                                let p = (turned.origin() - o) + x * (s * fmath::cos(t)) + y;
                                let past = (fmath::hypot(p.x, p.y) - r).max(0.0);
                                fmath::hypot(past, p.z)
                            })
                            .fold(f64::INFINITY, f64::min);
                        let what = format!("{out} {gap} {lean} {lift}");
                        for (p, q) in [(&caps[0], &caps[1]), (&caps[1], &caps[0])] {
                            let mut budget = Budget::unlimited();
                            let g = Discs::default().gap(p, q, &mut budget, &Stop::new());
                            let g = g.unwrap().unwrap();
                            assert!(g <= truth + slack, "{what}: {g} {truth}");
                            if lean == 0.0 && lift == 0.0 {
                                assert!(g > gap - 1e3 * slack - 1e-9, "{what}: {g}");
                            }
                        }
                        for (p, q) in [(&caps[0], &caps[1]), (&caps[1], &caps[0])] {
                            assert!(lower(p, q) <= truth + slack, "{what}: {}", lower(p, q));
                        }
                    }
                }
            }
        }
    }

    /// The plane face `(1, 0) (5, 0) (5, 5 + 5d) (1, 1 + d)`, `d = 2^-19`, its slanting side stored
    /// from its own end or from `2^34` out along it. Out there both products of the side's ends lie
    /// midway between two doubles and round so that either end reads `d` low.
    fn slanted(far: bool) -> scx_brep::Brep {
        use scx_brep::Draft;
        use scx_brep::{EdgeGeom, EdgeShape, FaceRecord, RegionId, ShellRecord, VertexRecord};
        let d = fmath::powi(2.0, -19);
        let ends = [(1.0, 0.0), (5.0, 0.0), (5.0, 5.0 + 5.0 * d), (1.0, 1.0 + d)];
        let mut draft = Draft::new();
        let outside = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let at = ends.map(|(x, y)| Point3::new(x, y, 0.0));
        let ids = at.map(|p| draft.add_vertex(VertexRecord::new(p)).unwrap());
        let uses = [0, 1, 2, 3].map(|k| {
            let (p, q) = (at[k], at[(k + 1) % 4]);
            let (line, over) = if far && k == 2 {
                let t = fmath::powi(2.0, 34);
                let o = Point3::new(t + 8.0, (t + 8.0) * (1.0 + d), 0.0);
                let way = Vec3::new(-1.0, -(1.0 + d), 0.0);
                (Line::new(o, way), Extent1d::new(t + 3.0, t + 7.0))
            } else {
                (Line::new(p, q - p), Extent1d::new(0.0, 1.0))
            };
            let shape = EdgeShape::Curve {
                curve: Curve::Line(line.unwrap()),
                interval: over.unwrap(),
            };
            let of = EdgeGeom::new(shape, [ids[k], ids[(k + 1) % 4]]);
            (draft.add_edge(of).unwrap(), Sense::Forward)
        });
        let (doc, plane) = (
            Document::default(),
            Surface::Plane(Plane::new(Frame::WORLD)),
        );
        let loops = draft.exact_loops(&plane, &[uses.to_vec()], &doc).unwrap();
        let face = FaceRecord::new(plane, [outside, outside], loops);
        draft.add_face(face).unwrap();
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// Row PF10943: a straight side stored from far along it is no farther than it is. Read at its
    /// rounded ends it stood `1.35e-6` too far, and a ball or a cap `9.5e-6` off read as past `1e-5`.
    #[test]
    fn a_side_stored_from_far_along_it_is_no_farther_than_it_is() {
        use scx_surface::Aim;

        use crate::faces_contact;
        let a = 1.0 + fmath::powi(2.0, -19);
        let truth = (4.0 - 3.0 * a) / fmath::hypot(1.0, a);
        let gap = 9.5e-6;
        let doc = Document::default();
        let r = Length::from_mm(truth - gap);
        let up = Frame::new(Point3::new(3.0, 4.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let down = Frame::new(Point3::new(3.0, 4.0, 0.0), -Vec3::Z, Vec3::X).unwrap();
        let ball = scx_testkit::bodies::made::sphere(&up, r, &doc)
            .unwrap()
            .body;
        let post = scx_testkit::bodies::made::cylinder(&down, r, Length::from_mm(1.0), &doc);
        let post = post.unwrap().body;
        for far in [false, true] {
            let sheet = slanted(far);
            let face = sheet.faces().next().unwrap();
            let (near, most) = face_reach(face, Point2::new(3.0, 4.0));
            assert!(near <= truth, "{far}: {near} {truth}");
            assert!(near > truth - 1e-12, "{far}: {near}");
            assert!(most >= fmath::hypot(2.0, 4.0), "{far}: {most}");
            let ids = |b: &scx_brep::Brep| b.faces().map(Face::id).collect::<Vec<_>>();
            for other in [&ball, &post] {
                for (p, q) in [(&sheet, other), (other, &sheet)] {
                    let aim = Aim::Decide {
                        allowance: 1e-5,
                        width: 1e-7,
                    };
                    let mut budget = Budget::new(1 << 16);
                    let got = faces_contact(p, &ids(p), q, &ids(q), aim, &mut budget, &Stop::new());
                    let lower = match got {
                        Ok(near) => near.gap.lower(),
                        Err(crate::ContactError::Short { reached, .. }) => reached.gap.lower(),
                        Err(e) => panic!("{far}: {e:?}"),
                    };
                    assert!(lower <= gap + 1e-12, "{far}: {lower}");
                }
            }
        }
    }

    /// The upper plane cell of a body whose top stands at `z = 0`.
    fn top(b: &scx_brep::Brep) -> Part<'_> {
        let level = |f: &Face<'_>| match f.surface() {
            Surface::Plane(p) => {
                p.frame().origin().z.abs() < 1e-12 && p.frame().z().as_vec().z.abs() > 0.5
            }
            _ => false,
        };
        let face = b.faces().find(level).unwrap();
        let uv = face.uv_box().unwrap();
        let bx = face.surface().box_over(uv).unwrap();
        let side = UvSide::Near;
        Part::Cell(Cell { face, uv, bx, side })
    }

    /// #655: every edge a disc's bound reads is paid for and asks the stop: a rim in many pieces,
    /// and a face whose one straight side stands behind them. A grant that ends on the way leaves
    /// nothing behind that a later read would take for an answer.
    #[test]
    fn a_disc_s_edges_are_paid_for_and_can_be_stopped() {
        use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};
        let doc = Document::default();
        let mm = Length::from_mm;
        let at = |x: f64| Frame::new(Point3::new(x, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let split = |x: f64, r: f64| {
            let made = cylinder(&at(x), mm(r), mm(1.0), &doc).unwrap().body;
            let mut draft = made.into_draft();
            let rims: Vec<_> = draft
                .edges()
                .filter_map(|e| match e.shape() {
                    Some(scx_brep::EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        interval,
                    }) => Some((e.id(), *interval)),
                    _ => None,
                })
                .collect();
            for (id, over) in rims {
                // (each cut leaves the first part under the old id)
                for k in (1..40).rev() {
                    let t = over.min() + over.length() * f64::from(k) / 40.0;
                    draft.split_edge(id, t).unwrap();
                }
            }
            draft.finish(&doc).map_err(|u| u.cause).unwrap().0
        };
        let (one, two) = (split(0.0, 10.0), split(13.0 + 1e-4, 3.0));
        // three quarters of a circle in 30 pieces, then its chord
        let turn = |k: u32| {
            let t = 1.5 * core::f64::consts::PI * f64::from(k) / 30.0;
            Point2::new(3.0 * fmath::cos(t), 3.0 * fmath::sin(t))
        };
        let middle = Point2::new(0.0, 0.0);
        let mut sides: Vec<_> = (0..30)
            .map(|k| Segment::arc(middle, turn(k), turn(k + 1), Sense::Forward))
            .collect();
        sides.push(Segment::line(turn(30), turn(0)));
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let cut = extrude(
            &region,
            &at(-13.0 - 1e-4),
            Span::new(mm(0.0), mm(1.0)),
            &doc,
        );
        let cut = cut.unwrap().body;
        let count = |p: &Part<'_>| match p {
            Part::Cell(c) => c.face.uses().count() as u64,
            _ => 0,
        };
        for (a, b) in [(&one, &two), (&one, &cut), (&cut, &one)] {
            let (p, q) = (top(a), top(b));
            let mut all = Budget::unlimited();
            let told = Discs::default()
                .gap(&p, &q, &mut all, &Stop::new())
                .unwrap();
            assert!(
                told.is_some_and(|g| g > 9e-5 && g <= 1e-4 + 1e-12),
                "{told:?}"
            );
            // each face's own once, and the other's for each disc
            let discs = if core::ptr::eq(b, &raw const two) {
                2 * (count(&p) + count(&q))
            } else {
                let first = |p: &Part<'_>| match p {
                    Part::Cell(c) => c
                        .face
                        .uses()
                        .position(|u| {
                            !matches!(
                                u.edge().shape(),
                                scx_brep::EdgeShape::Curve {
                                    curve: Curve::Circle(_),
                                    ..
                                }
                            )
                        })
                        .map_or_else(|| count(&Part::Cell(*c)) + 31, |k| k as u64 + 1),
                    _ => 0,
                };
                first(&p) + first(&q)
            };
            assert_eq!(all.used(), discs);
            // the same two faces asked again: both reads are kept
            let mut kept = Discs::default();
            kept.gap(&p, &q, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            let again = kept.gap(&p, &q, &mut Budget::new(0), &Stop::new());
            assert_eq!(again.unwrap(), told);
            for grant in 0..discs {
                let mut kept = Discs::default();
                let mut few = Budget::new(grant);
                let short = kept.gap(&p, &q, &mut few, &Stop::new());
                assert!(short.is_err(), "{grant}: {short:?}");
                assert_eq!(few.used(), grant + 1);
                let again = kept.gap(&p, &q, &mut Budget::unlimited(), &Stop::new());
                assert_eq!(again.unwrap(), told, "{grant}");
            }
            // a stop set at any ask ends the read there: in the first pass over the circles, in the
            // second (which pays nothing), and in the other face's trims
            let stopped = |at: usize| {
                let (stop, mut kept) = (Stop::new(), Discs::default());
                let (mut asks, mut paid) = (0, 0);
                let got = kept.gap_by(&p, &q, &mut |units| {
                    if asks == at {
                        stop.set();
                    }
                    stop.check()?;
                    (asks, paid) = (asks + 1, paid + units);
                    Ok::<_, scx_num::budget::Stopped>(())
                });
                (got, asks, paid, kept)
            };
            let (whole, asks, paid, _) = stopped(usize::MAX);
            assert_eq!((whole, paid), (Ok(told), discs));
            assert!(asks as u64 > discs);
            for at in 0..asks {
                let (got, asked, paid, mut kept) = stopped(at);
                assert!(
                    got.is_err() && asked == at && paid <= discs,
                    "{at}: {got:?}"
                );
                let again = kept.gap(&p, &q, &mut Budget::unlimited(), &Stop::new());
                assert_eq!(again.unwrap(), told, "{at}");
            }
            if core::ptr::eq(b, &raw const two) {
                // 40 circles read, then 20 again; nothing is kept of them, nor of 20 trims after both
                let (_, _, paid, kept) = stopped(60);
                assert_eq!((paid, kept.own[0].len()), (40, 0));
                let (_, _, paid, kept) = stopped(101);
                assert_eq!((paid, kept.own[0].len(), kept.reach[0].len()), (60, 1, 0));
            }
        }
    }

    /// A boundary of more than [`MOST_READ`] is not read for the disc of a cap beside it: one unit
    /// tells so, and is kept.
    #[test]
    fn a_long_boundary_is_left_to_the_other_bounds() {
        use scx_testkit::bodies::made::{Region, Segment, Span, extrude};
        let doc = Document::default();
        let many = |n: u32| {
            let at = |k: u32| {
                let t = core::f64::consts::TAU * f64::from(k % n) / f64::from(n);
                Point2::new(10.0 * fmath::cos(t), 10.0 * fmath::sin(t))
            };
            let sides = (0..n).map(|k| Segment::line(at(k), at(k + 1))).collect();
            let region = Region::new(sides, vec![], doc.resolution()).unwrap();
            let over = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
            extrude(&region, &Frame::WORLD, over, &doc).unwrap().body
        };
        for (n, read) in [(1024, true), (1025, false)] {
            let body = many(n);
            let top = body.faces().find(|f| f.uses().count() == n as usize);
            let mut paid = 0;
            let reach = reach_within(top.unwrap(), Point2::new(20.0, 0.0), &mut |units| {
                paid += units;
                Ok::<_, Infallible>(())
            });
            let Ok(reach) = reach;
            assert_eq!(reach.is_some(), read);
            assert_eq!(paid, if read { u64::from(n) } else { 1 });
            assert!(reach.is_none_or(|(near, _)| (near - 10.0).abs() < 1e-9));
        }
    }

    #[test]
    fn segments_against_circles() {
        let s = [(3.0, -1.0), (3.0, 1.0)];
        assert!((circle_gap(s, (0.0, 0.0), 1.0) - 2.0).abs() < 1e-15);
        assert!((circle_gap([(0.1, 0.0), (0.2, 0.0)], (0.0, 0.0), 1.0) - 0.8).abs() < 1e-15);
        assert_eq!(circle_gap([(0.0, 0.0), (3.0, 0.0)], (0.0, 0.0), 1.0), 0.0);
    }

    #[test]
    fn a_profile_far_from_its_origin_is_bounded_under_its_gap() {
        // a circle about the axis by the origin, and a cylinder of its radius about the same
        // axis whose origin is far down it, either way round: the way along the axis
        let origin = Point3::new(0.0, 0.0, 0.0);
        for k in 0..400 {
            let [a, b] = [0.37, 0.61].map(|s| f64::from(k) * s);
            let d = Vec3::new(fmath::cos(a), fmath::sin(a), fmath::cos(b));
            let d = d.normalized().unwrap().as_vec();
            for (far, sigma) in [(1e3, 1.0), (1e6, 1.0), (1e6, -1.0), (3.3e6, -1.0)] {
                let (r, z) = (2.5, [far + 20.0, far + 25.0]);
                let (o, up) = ((d * -far).to_point(), d * sigma);
                let near = Turn::Axial {
                    o: origin,
                    d,
                    prof: Prof::Seg([(r, 0.0); 2]),
                };
                let other = Turn::Axial {
                    o,
                    d: up,
                    prof: Prof::Seg(z.map(|z| (r, z * sigma))),
                };
                let gap = (exact(o.to_vec()) + exact(d) * Ivl::from(z[0])).norm();
                let bx = Extent3d::spanning((d * 15.0).to_point(), (d * 30.0).to_point()).unwrap();
                let g = axial_gap(near, other, &bx).unwrap();
                assert!(g <= gap.hi, "{k} {far} {sigma}: {g} {gap:?}");
                assert!(gap.lo - g <= 128.0 * ROUND * (far + 40.0), "{k} {far}: {g}");
            }
        }
    }
}
