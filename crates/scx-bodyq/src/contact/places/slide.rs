// Written for solidcorex. Apache-2.0.
//! Whether two points can slide along their boundaries and come nearer.
//!
//! A least distance along an edge need not be one of the faces beside it: from the edge of a block,
//! a step into a face may lead towards the other body. A pair found on an edge or a vertex is no
//! place where such a step is proved, first by the slope of the distance into each face
//! ([`Lie::climb`]), and where that is 0 by its curvature.

use scx_brep::{Brep, EdgeShape, Entity, Face, FaceId, Use, UvSide, Vertex, VertexId};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;

use super::least::lowest;
use super::shape::Shape;
use super::{Work, is_collapsed};
use crate::error::BodyqError;
use crate::geom::{ABOVE, edge_foot, surface_foot};

/// The slope below which a distance is not told to fall, and the angle below which two directions
/// are one: some 1e4 times the rounding of a unit vector.
const LEVEL: f64 = 1e-9;

/// The share of the curvatures below which their sum is not told to be negative.
const FLAT: f64 = 1e-9;

/// The directions of a cone's apex, or a pole's, that are tried.
const SPOKES: usize = 64;

const TURN: f64 = core::f64::consts::TAU;

/// How a boundary lies at a point of it: the ways a point can move from there.
struct Lie {
    /// Unit vectors square to each other that span the moves, as many as `dims`.
    basis: [Vec3; 2],
    dims: usize,
    /// How far the boundary bends out of them, along the direction to the other point: the second
    /// derivative of its distance along that direction by the length moved.
    bend: [[f64; 2]; 2],
    /// The moves that stay in a face: from the first of `basis` through this angle towards the
    /// second. `None` for all. Of one dimension with a sector there is one way only.
    sector: Option<f64>,
}

/// A side of a pair of points.
pub(super) struct Stand<'s> {
    pub(super) body: &'s Brep,
    /// The faces searched, in order.
    pub(super) faces: &'s [FaceId],
    pub(super) entity: Entity,
    pub(super) point: Point3,
    /// The parameter of the point on an edge that bends sharply there.
    pub(super) kink: Option<f64>,
}

/// A way out of a point along an edge: the unit direction, and how the edge bends off it, its
/// second derivative by the length.
#[derive(Clone, Copy)]
struct Ray {
    run: Vec3,
    bend: Vec3,
}

/// How a face lies at a corner of it: between two edges, counter-clockwise about its natural normal
/// from the first through the angle `by`.
struct Corner<'a> {
    face: Face<'a>,
    rays: [Ray; 2],
    by: f64,
}

impl Ray {
    /// The way out of the point of `curve` at `t`, on along it or `back`. `None` where it has no
    /// direction.
    fn of(curve: &Curve, t: f64, back: bool) -> Option<Self> {
        let side = if back {
            Approach::Below
        } else {
            Approach::Above
        };
        let [d, dd] = curve.jet::<2>(t, side).d;
        let (speed, run) = d.length_and_unit()?;
        let run = run.as_vec();
        let bend = (dd - run * dd.dot(run)) / (speed * speed);
        Some(Self {
            run: if back { -run } else { run },
            bend,
        })
    }

    /// The moves along it, seen along `n`.
    fn lie(&self, n: Vec3) -> Lie {
        Lie {
            basis: [self.run, Vec3::ZERO],
            dims: 1,
            bend: [[self.bend.dot(n), 0.0], [0.0; 2]],
            sector: Some(0.0),
        }
    }
}

impl Lie {
    /// The most a unit move gains along `m`.
    fn climb(&self, m: Vec3) -> f64 {
        let [x, y] = self.basis.map(|b| b.dot(m));
        if self.dims == 1 && self.sector.is_some() {
            return x;
        }
        let Some(sector) = self.sector else {
            return if self.dims == 0 {
                0.0
            } else if self.dims == 1 {
                x.abs()
            } else {
                fmath::hypot(x, y)
            };
        };
        if angle(x, y) <= sector {
            return fmath::hypot(x, y);
        }
        let (s, c) = fmath::sin_cos(sector);
        x.max(x * c + y * s)
    }

    /// Whether the face holds the move `x`, `y`.
    fn holds(&self, x: f64, y: f64) -> bool {
        self.sector.is_none_or(|s| {
            let one_way = self.dims == 1 && x > 0.0;
            one_way || x.abs().max(y.abs()) <= LEVEL || (self.dims == 2 && angle(x, y) <= s)
        })
    }
}

/// The angle of `(x, y)` from the first axis, in the first turn.
fn angle(x: f64, y: f64) -> f64 {
    let t = fmath::atan2(y, x);
    if t < 0.0 { t + TURN } else { t }
}

/// What the faces beside a pair of points say of it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Slide {
    /// No step is proved to bring the points nearer.
    Holds,
    /// One is.
    Falls,
}

/// Whether the points of `a` and `b`, `d` apart along the unit `n` from the first to the second,
/// can move nearer; a side of `None` stays where it is. At a `d` of `touch` or less only slopes are
/// read. The points are off by no more than `off`, so `n` is turned by that over `d`. With a `least`
/// above 0 only a slope of more than that counts, and no bend.
pub(super) fn slide(
    a: Option<&Stand<'_>>,
    b: Option<&Stand<'_>>,
    n: Vec3,
    [d, off, least]: [f64; 3],
    touch: f64,
    work: &mut Work<'_>,
) -> Result<Slide, BodyqError> {
    let steep = least + LEVEL + if d > touch { off / d } else { 0.0 };
    let mut of = |s: Option<&Stand<'_>>| s.map_or(Ok(Some(Vec::new())), |s| lies(s, n, work));
    let (la, lb) = (of(a)?, of(b)?);
    let (Some(la), Some(lb)) = (la, lb) else {
        // an apex alone: its spokes are read by their slopes
        return Ok(Slide::Holds);
    };
    if a.map_or(0.0, |a| spokes(a, n)) > steep || b.map_or(0.0, |b| spokes(b, -n)) > steep {
        return Ok(Slide::Falls);
    }
    let falls = la.iter().skip(1).any(|l| l.climb(n) > steep)
        || lb.iter().skip(1).any(|l| l.climb(-n) > steep);
    if falls {
        return Ok(Slide::Falls);
    }
    if d <= touch || least > 0.0 {
        return Ok(Slide::Holds);
    }
    let level = |l: &&Lie| {
        let [x, y] = l.basis.map(|b| b.dot(n).abs());
        x.max(y) <= LEVEL
    };
    for x in la.iter().filter(level) {
        for y in lb.iter().filter(level) {
            if bends_nearer(x, y, d) {
                return Ok(Slide::Falls);
            }
        }
    }
    Ok(Slide::Holds)
}

/// Whether the distance `d` curves down along some move of the two points, each square to the line
/// between them.
fn bends_nearer(a: &Lie, b: &Lie, d: f64) -> bool {
    let mut m = [[0.0; 4]; 4];
    let used = |i: usize| if i < 2 { i < a.dims } else { i - 2 < b.dims };
    let way = |i: usize| {
        let (l, k) = if i < 2 { (a, i) } else { (b, i - 2) };
        l.basis.get(k).copied().unwrap_or(Vec3::ZERO)
    };
    let bend =
        |l: &Lie, i: usize, j: usize| l.bend.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
    let mut size = 1.0 / d;
    for (i, row) in m.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = if !(used(i) && used(j)) {
                // a move that is not there costs as much as the stiffest
                if i == j { 1.0 / d } else { 0.0 }
            } else if (i < 2) == (j < 2) {
                let same = if i == j { 1.0 / d } else { 0.0 };
                same + if i < 2 {
                    -bend(a, i, j)
                } else {
                    bend(b, i - 2, j - 2)
                }
            } else {
                -way(i).dot(way(j)) / d
            };
            size = size.max(x.abs());
        }
    }
    let (low, [p, q, r, s]) = lowest(&m);
    if low.is_nan() || low >= -FLAT * size {
        return false;
    }
    // the move or its opposite, both sides together
    (a.holds(p, q) && b.holds(r, s)) || (a.holds(-p, -q) && b.holds(-r, -s))
}

/// The moves of a side: the first along the face, edge or vertex itself, then into each face beside
/// it. `None` where one of them has no tangent plane.
fn lies(s: &Stand<'_>, n: Vec3, work: &mut Work<'_>) -> Result<Option<Vec<Lie>>, BodyqError> {
    let mut out = vec![Lie {
        basis: [Vec3::ZERO; 2],
        dims: 0,
        bend: [[0.0; 2]; 2],
        sector: None,
    }];
    match s.entity {
        Entity::Face(id) => {
            if let Some(f) = s.body.face(id)
                && let Some(l) = in_face(f, s.point, None, n, work)?
            {
                out = vec![l];
            }
        }
        Entity::Edge(id) => {
            let Some(e) = s.body.edge(id) else {
                return Ok(Some(out));
            };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Ok(Some(out));
            };
            let uses = || {
                e.uses()
                    .filter(|u| s.faces.binary_search(&u.face().id()).is_ok())
            };
            if let Some(t) = s.kink {
                // a corner of each face beside it, as a vertex is
                let (Some(back), Some(on)) = (Ray::of(curve, t, true), Ray::of(curve, t, false))
                else {
                    return Ok(Some(out));
                };
                for u in uses() {
                    let rays = if u.sense() == Sense::Forward {
                        [on, back]
                    } else {
                        [back, on]
                    };
                    if let Some(c) = Corner::of(u.face(), s.point, rays, false) {
                        out.extend(c.lies(s.point, n, work)?);
                    }
                }
                return Ok(Some(out));
            }
            let ends = [interval.min(), interval.max()];
            let [from, to] = ends.map(|t| curve.point(t).distance(s.point));
            let end = if from <= to {
                interval.min()
            } else {
                interval.max()
            };
            let foot = edge_foot(e, s.point, work.budget, work.stop)?;
            let Some(ray) = Ray::of(curve, foot.map_or(end, |(t, _, _)| t), false) else {
                return Ok(Some(out));
            };
            out = vec![Lie {
                sector: None,
                ..ray.lie(n)
            }];
            for u in uses() {
                let run = if u.sense() == Sense::Forward {
                    ray.run
                } else {
                    -ray.run
                };
                let half = core::f64::consts::PI;
                match in_face(u.face(), s.point, Some((run, half)), n, work)? {
                    Some(l) => out.push(l),
                    None => return Ok(None),
                }
            }
        }
        Entity::Vertex(id) => {
            let Some(v) = s.body.vertex(id) else {
                return Ok(Some(out));
            };
            for c in corners(s, v) {
                out.extend(c.lies(s.point, n, work)?);
            }
        }
        _ => {}
    }
    Ok(Some(out))
}

/// How `face` lies at its point `p`: over the sector from the direction `run`, or all round. `None`
/// where it has no normal there.
fn in_face(
    face: Face<'_>,
    p: Point3,
    sector: Option<(Vec3, f64)>,
    n: Vec3,
    work: &mut Work<'_>,
) -> Result<Option<Lie>, BodyqError> {
    let (uv, _, _) = surface_foot(face, p, work.budget, work.stop)?;
    let Some(normal) = face.surface().normal(uv, ABOVE) else {
        return Ok(None);
    };
    let normal = normal.as_vec();
    let first = match sector {
        Some((run, _)) => match (run - normal * run.dot(normal)).normalized() {
            Some(r) => r.as_vec(),
            None => return Ok(None),
        },
        None => normal.any_perp().as_vec(),
    };
    let basis = [first, normal.cross(first)];
    let bend = if let Some(shape) = Shape::of_surface(face.surface()) {
        let near = shape.near(p.to_vec().map(Ivl::from));
        let Some(b) = near.bend else { return Ok(None) };
        // a surface bends against the gradient of its distance by that distance's second
        // derivative
        let up = b.n.map(Ivl::mid).dot(n);
        basis.map(|u| basis.map(|v| -b.form(u.map(Ivl::from), v.map(Ivl::from)).mid() * up))
    } else {
        let j = face.surface().jet::<2>(uv, ABOVE);
        let part = |i, k| j.get(i, k).unwrap_or(Vec3::ZERO);
        let (su, sv) = (part(1, 0), part(0, 1));
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = e * g - f * f;
        if det.is_nan() || det <= 0.0 {
            return Ok(None);
        }
        // the parameters that move along each of `basis`
        let by = basis.map(|w| {
            let (a, b) = (w.dot(su), w.dot(sv));
            [(g * a - f * b) / det, (e * b - f * a) / det]
        });
        let up = normal.dot(n);
        let (l, m, k) = (
            part(2, 0).dot(normal),
            part(1, 1).dot(normal),
            part(0, 2).dot(normal),
        );
        by.map(|[a, b]| by.map(|[c, d]| (a * c * l + (a * d + b * c) * m + b * d * k) * up))
    };
    Ok(Some(Lie {
        basis,
        dims: 2,
        bend,
        sector: sector.map(|(_, by)| by),
    }))
}

impl<'a> Corner<'a> {
    /// The corner of `face` at its point `p` between the ways `start` and `end`; `whole` where they
    /// are one edge's two sides and the face is all round. `None` where the face has no normal.
    ///
    /// An angle that is 0 or a whole turn but for rounding is read as 0: no step into the face is
    /// known then, so a corner may be listed where the face is all round it but for a cut of no
    /// width, and none is left out.
    fn of(face: Face<'a>, p: Point3, rays: [Ray; 2], whole: bool) -> Option<Self> {
        let normal = normal_at(face, p)?;
        let [start, end] = rays.map(|r| r.run);
        let by = angle(end.dot(start), end.dot(normal.cross(start)));
        let by = if whole {
            TURN
        } else if by >= TURN - LEVEL {
            0.0
        } else {
            by
        };
        Some(Self { face, rays, by })
    }

    /// The moves from its point `p`: into the face, and along the two edges, which may bend nearer
    /// where the face does not.
    fn lies(&self, p: Point3, n: Vec3, work: &mut Work<'_>) -> Result<Vec<Lie>, BodyqError> {
        let [start, _] = self.rays;
        let into = in_face(self.face, p, Some((start.run, self.by)), n, work)?;
        let mut out: Vec<Lie> = into.into_iter().collect();
        out.extend(self.rays.map(|r| r.lie(n)));
        Ok(out)
    }
}

/// The way from its vertex along the use `u`, which starts there, or ends there for `end`.
fn leaves(u: Use<'_>, end: bool) -> Option<Ray> {
    let e = u.edge();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    // a use that starts at the vertex leaves it along its run, and one that ends there against it
    let forward = u.sense() == Sense::Forward;
    if forward == end {
        Ray::of(curve, interval.max(), true)
    } else {
        Ray::of(curve, interval.min(), false)
    }
}

/// The corners of the faces searched at the vertex `v`.
fn corners<'a>(s: &Stand<'a>, v: Vertex<'a>) -> Vec<Corner<'a>> {
    let mut out = Vec::new();
    for &id in s.faces {
        let Some(f) = s.body.face(id) else { continue };
        if has_apex(f, v.id()) {
            // no tangent plane: its straight lines are read by [`spokes`]
            continue;
        }
        for u in f.uses() {
            if u.start().id() != v.id() || is_collapsed(u) {
                continue;
            }
            // the use before, past one that stays at the vertex: the pole of a sphere
            let mut before = u.prev();
            let pole = is_collapsed(before);
            if pole {
                before = before.prev();
            }
            let (Some(start), Some(end)) = (leaves(u, false), leaves(before, true)) else {
                continue;
            };
            // back along the edge it came by: a seam or a slit, with the face all round. (One
            // closed edge alone is before itself, and has its corner where it closes.)
            let back = before.edge().id() == u.edge().id() && before.sense() != u.sense();
            let round = pole && end.run.dot(start.run) > 0.0 && {
                end.run.cross(start.run).length() <= LEVEL
            };
            out.extend(Corner::of(f, s.point, [start, end], back || round));
        }
    }
    out
}

/// Whether the vertex `id` is the apex of the cone the face `f` lies on.
fn has_apex(f: Face<'_>, id: VertexId) -> bool {
    matches!(Shape::of_surface(f.surface()), Some(Shape::Cone { .. }))
        && f.uses().any(|u| u.start().id() == id && is_collapsed(u))
}

/// The natural normal of `f` at its point `p`.
fn normal_at(f: Face<'_>, p: Point3) -> Option<Vec3> {
    let mut own = scx_num::budget::Budget::unlimited();
    // perf: a closed form for the kinds a face is mostly on; once a sector of a vertex
    let (uv, _, _) = surface_foot(f, p, &mut own, &scx_num::budget::Stop::new()).ok()?;
    f.surface().normal(uv, ABOVE).map(UnitVec3::as_vec)
}

/// The most a unit move gains along `m` on the straight lines that leave a vertex at the apex of a
/// cone; 0 at any other point.
fn spokes(s: &Stand<'_>, m: Vec3) -> f64 {
    let Entity::Vertex(id) = s.entity else {
        return 0.0;
    };
    let mut most = 0.0_f64;
    for f in s.faces.iter().filter_map(|&f| s.body.face(f)) {
        if has_apex(f, id) {
            let Some(uv) = f.uv_box() else { continue };
            let v = 0.5 * (uv.y_min() + uv.y_max());
            // the lines of the cone run along v, away from the apex into the box
            let (u0, u1) = (uv.x_min(), uv.x_max());
            for k in 0..=SPOKES {
                let at = u0 + (u1 - u0) * k as f64 / SPOKES as f64;
                let at = Point2::new(at, v);
                let (p, side) = (f.surface().point(at), f.contains_uv(at));
                if matches!(side, Some(UvSide::Inside | UvSide::Near))
                    && let Some(w) = (p - s.point).normalized()
                {
                    most = most.max(w.as_vec().dot(m));
                }
            }
        }
    }
    most
}
