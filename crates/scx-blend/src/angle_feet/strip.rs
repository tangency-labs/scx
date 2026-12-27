// Written for solidcorex. Apache-2.0.
//! Whether a chamfer's foot, measured on its own face's surface run on, has passed a smooth edge
//! onto another surface along the picked edge (rows `PF9530`, `PF9531`, review 1319R).
//!
//! The offsets of a distance and an angle are those of the edge's own two surfaces. They are the
//! chamfer asked at every station whose feet stand on those surfaces, and another chamfer at one whose
//! foot has passed a smooth edge onto a surface that turns away. So before an ask is left to them
//! the strip of each face between the edge and its foot is looked at: no smooth edge onto another
//! surface comes into it. A smooth edge between two faces of *one* surface (a wall split in two)
//! changes nothing, and the strip goes on over the face beyond it, however short that edge is.
//!
//! Nor does the joint at which the picked edge ends and the next edge of the same foot begins, where the
//! wall turns smoothly onto the next one ([`Own::joint`]): the chamfer of this edge ends there, by the
//! rules of an end. Such a joint may lean into the strip, a little (the walls of a boss on a round rod
//! run along the boss, and the stations fan out from the rod's axis) or much (a leaning boss).
//!
//! The strip is bounded by the surfaces square to the section at the edge and at the foot (planes
//! along a line, balls about a point of a circle's axis) and by the edge's ends. Beside any other
//! edge, neither a line nor a circle's arc, it is looked at in the plane at the edge's middle alone: a
//! transition that comes under the foot at another station only is not seen there.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Property, Zero};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use core::f64::consts::PI;

use super::{Piece, edges_of, halted, landing_on, read_off, surface};
use crate::InsertError;
use crate::plan::Character;

/// Under this much of a unit across the axis, a direction runs along it.
const LEVEL: f64 = 1e-6;

/// How the edge runs.
#[derive(Clone, Copy, Debug)]
enum Course {
    /// Along a unit direction, between two places of it from the middle.
    Line(Vec3, [f64; 2]),
    /// About a point's axis, between two angles from the middle; the whole turn where `None`.
    Turn(Point3, Vec3, Option<[f64; 2]>),
    /// Some other way: read at its middle.
    Other,
}

/// One bound of the strip: the side its value is above zero on is away from the edge.
#[derive(Clone, Copy, Debug)]
enum Bound {
    Plane(Point3, Vec3),
    Ball(Point3, f64, f64),
}

impl Bound {
    fn value(&self, x: Point3) -> f64 {
        match *self {
            Self::Plane(o, n) => (x - o).dot(n),
            Self::Ball(c, r, way) => way * ((x - c).length() - r),
        }
    }

    /// Itself moved by `near` into the strip, which it is above zero on the side `way` of, with that
    /// side; `None` for a ball drawn in to nothing.
    fn drawn(&self, near: f64, way: f64) -> Option<(Self, f64)> {
        let by = way * near;
        Some(match *self {
            Self::Plane(o, n) => (Self::Plane(o + n * by, n), way),
            Self::Ball(c, r, out) => {
                let r = r + out * by;
                if r <= 0.0 {
                    return None;
                }
                (Self::Ball(c, r, out), way)
            }
        })
    }

    fn property(&self) -> Option<Property> {
        Some(match *self {
            Self::Plane(origin, n) => Property::Plane {
                origin,
                normal: n.normalized()?,
            },
            Self::Ball(center, radius, _) => Property::Sphere { center, radius },
        })
    }
}

/// The edge's own two surfaces in the section at its middle, each run on without end, the asked
/// face's first.
pub(crate) struct Own {
    edge: EdgeId,
    p: Point3,
    x: Vec3,
    y: Vec3,
    lines: [Piece; 2],
    faces: [FaceId; 2],
    course: Course,
    tol: f64,
    scale: f64,
}

/// The faces of a strip ([`Own::walked`]).
#[derive(Default)]
struct Walked {
    /// The first smooth edge onto another surface, or one not told.
    passed: Option<EdgeId>,
    /// The faces of the same surface it goes on over, each with the edge it is entered by.
    on: Vec<(EdgeId, FaceId)>,
}

/// What a foot on a surface run on past its face has passed ([`passed`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Passed {
    /// No smooth edge that was read, or only ones between faces of the surface the foot is on.
    Nothing,
    /// This smooth edge, over which the face goes on where the foot does not follow it.
    Smooth(EdgeId),
    /// Not told.
    Untold,
}

/// What the foot `at` of a chamfer on edge `e`, solved on the surface of `face` run on past it,
/// has passed on its way from the edge; `n` is that surface's normal there. `face` is one of the edge's
/// own or one its side rolled over onto, `at` in the plane at the edge's middle unless the edge is a
/// line, `scale` the size asked.
///
/// It is read in one section, and a smooth edge within sixteen zones of the edge or of the foot is not
/// read, nor any past such a one. A foot over a face of the same surface is held to that face's support
/// surface, not to its trim.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn passed(
    body: &Brep,
    e: EdgeId,
    face: FaceId,
    foot: (Point3, Vec3),
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Passed, InsertError> {
    match Own::read(body, e, None, scale, budget, stop)? {
        Some(own) => own.gone(body, face, foot, budget, stop),
        None => Ok(Passed::Untold),
    }
}

impl Own {
    /// Read at the middle of `e`; `None` where the edge or a face's bend does not read.
    pub(crate) fn read(
        body: &Brep,
        e: EdgeId,
        along: Option<FaceId>,
        scale: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let Some((_, at)) = crate::insert::edge_ball(body, e, scale, budget, stop)? else {
            return Ok(None);
        };
        let Ok(r) = &at.reading else {
            return Ok(None);
        };
        let Ok(Some((_, [k0, k1]))) = crate::chamfer_section::bends_at(body, e, r) else {
            return Ok(None);
        };
        let ([f0, f1], [i0, i1]) = (r.faces, r.into);
        let (faces, [x, z], [ka, kb]) = if along == Some(f1) {
            ([f1, f0], [i1, i0], [k1, k0])
        } else {
            ([f0, f1], [i0, i1], [k0, k1])
        };
        let Some(y) = (z - x * x.dot(z)).normalized().map(|y| *y) else {
            return Ok(None);
        };
        let side = |t: Vec2, m: Vec2, kappa: f64| Piece {
            q: Vec2::new(0.0, 0.0),
            t,
            m,
            kappa,
            from: 0.0,
            len: f64::INFINITY,
        };
        let t = Vec2::new(z.dot(x), z.dot(y));
        let tol = body.resolution().zone().mm();
        Ok(Some(Self {
            edge: e,
            p: r.p,
            x,
            y,
            lines: [
                side(Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0), ka),
                side(t, Vec2::new(t.y, -t.x), kb),
            ],
            faces,
            course: course(body, e, r.p, tol),
            tol,
            scale,
        }))
    }

    /// How far from the edge the feet of the chamfer of `d` at `angle` stand on the two surfaces;
    /// `None` where it has none there.
    pub(crate) fn feet(&self, d: f64, angle: f64) -> Option<[f64; 2]> {
        let [a, b] = &self.lines;
        let lines = [core::slice::from_ref(a), core::slice::from_ref(b)];
        landing_on(lines, d, angle, self.tol).map(|at| [d, at.second])
    }

    /// Whether a smooth edge onto another surface comes between the edge and a foot of `feet`, on
    /// either side, or whether it does is not told: all along a line or a circle's arc, at the middle
    /// alone of any other edge.
    pub(crate) fn crossed(
        &self,
        body: &Brep,
        feet: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        for ((line, face), foot) in self.lines.iter().zip(self.faces).zip(feet) {
            if self.strip(body, line, face, foot, budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    // perf: each edge of the face met with the strip's bounds, and read smooth or not only where
    // it comes into the strip
    fn strip(
        &self,
        body: &Brep,
        line: &Piece,
        face: FaceId,
        foot: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let bounds = [self.bound(line, 0.0), self.bound(line, foot)];
        let walked = self.walked(body, (&bounds, foot), face, budget, stop)?;
        Ok(walked.passed.is_some())
    }

    /// The strip between `bounds` followed from `face` over the smooth edges in it onto faces of one
    /// surface, to the first onto another.
    fn walked(
        &self,
        body: &Brep,
        (bounds, foot): (&[Bound; 2], f64),
        face: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Walked, InsertError> {
        // a face the edge's own was rolled over onto is not left back over that edge
        let mut seen = if self.faces.contains(&face) {
            vec![face]
        } else {
            vec![self.faces[0], self.faces[1], face]
        };
        let mut next = seen.len() - 1;
        let mut out = Walked::default();
        while let Some(&f) = seen.get(next) {
            next += 1;
            for x in edges_of(body, f) {
                let Some(edge) = body.edge(x) else {
                    continue;
                };
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let Some(g) = edge.fins().map(|fin| fin.face).find(|g| *g != f) else {
                    continue;
                };
                if self.faces.contains(&g) && self.faces.contains(&f)
                    || seen.contains(&g)
                    || f == face && self.joint(body, x, f, g)
                    || !self.enters(curve, *interval, (bounds, foot), budget, stop)?
                {
                    continue;
                }
                match crate::plan::character(body, x, self.scale, budget, stop) {
                    Ok(Character::Smooth) => {}
                    Ok(_) => continue,
                    Err(cause) => {
                        if let Some(x) = halted(cause) {
                            return Err(x);
                        }
                        out.passed = Some(x);
                        return Ok(out);
                    }
                }
                if !one_surface(body, [f, g], self.p, self.tol, budget, stop)? {
                    out.passed = Some(x);
                    return Ok(out);
                }
                seen.push(g);
                out.on.push((x, g));
            }
        }
        Ok(out)
    }

    /// Where the foot `at`, on the surface of `face` run on, has gone from the edge ([`passed`]);
    /// `n` is that surface's normal there.
    fn gone(
        &self,
        body: &Brep,
        face: FaceId,
        (at, n): (Point3, Vec3),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Passed, InsertError> {
        let near = 16.0 * self.tol;
        let square = self.x.cross(self.y);
        let v = at - self.p;
        let level = v.dot(square).abs() <= near;
        let sides = self.lines.iter().zip(self.faces);
        // the edge's face the run on one belongs to: its own, or the one on whose side the foot is
        let flat = Vec2::new(v.dot(self.x), v.dot(self.y));
        let line = sides.clone().find(|(_, f)| *f == face).or_else(|| {
            sides.min_by(|(a, _), (b, _)| {
                let off = |l: &Piece| (l.point(l.along(flat, near)) - flat).length();
                off(a).total_cmp(&off(b))
            })
        });
        let Some((line, _)) = line.filter(|_| level || matches!(self.course, Course::Line(..)))
        else {
            return Ok(Passed::Untold);
        };
        // away from the edge along the surface, at the foot
        let [out, _] = line.directions(line.along(flat, near));
        let Some(t) = n
            .cross(square)
            .normalized()
            .map(|t| Vec2::new(t.dot(self.x), t.dot(self.y)))
        else {
            return Ok(Passed::Untold);
        };
        let t = if t.dot(out) < 0.0 { t * -1.0 } else { t };
        let there = Piece {
            q: flat,
            t,
            m: Vec2::new(-t.y, t.x),
            kappa: 0.0,
            from: 0.0,
            len: f64::INFINITY,
        };
        let bounds = [self.bound(line, 0.0), self.bound(&there, 0.0)];
        let walked = self.walked(body, (&bounds, flat.length()), face, budget, stop)?;
        if let Some(x) = walked.passed {
            return Ok(Passed::Smooth(x));
        }
        // over faces of one surface: a net run on past its end need not be that surface, so the foot is
        // held to a face it has come over
        let Some(&(x, _)) = walked.on.first() else {
            return Ok(Passed::Nothing);
        };
        for (_, g) in walked.on {
            let Some(s) = surface(body, g, false, budget, stop)? else {
                continue;
            };
            match s.invert(at, None, None, budget, stop) {
                Ok(i) if (s.point(i.foot().at) - at).length() <= near => {
                    return Ok(Passed::Nothing);
                }
                Err(scx_surface::SurfaceError::Exhausted(x)) => {
                    return Err(InsertError::Exhausted(x));
                }
                Err(scx_surface::SurfaceError::Stopped) => return Err(InsertError::Stopped),
                _ => {}
            }
        }
        Ok(Passed::Smooth(x))
    }

    /// Whether edge `x`, between the edge's own face `f` and face `g`, starts at an end of the edge where
    /// another edge goes on between `g` and the edge's other face: the joint of two walls on one foot.
    fn joint(&self, body: &Brep, x: EdgeId, f: FaceId, g: FaceId) -> bool {
        let ends = |e: EdgeId| body.edge(e).map(scx_brep::Edge::ends);
        let (Some(own), Some(at)) = (ends(self.edge), ends(x)) else {
            return false;
        };
        let Some(foot) = self.faces.into_iter().find(|o| *o != f) else {
            return false;
        };
        own.into_iter()
            .filter(|v| at.contains(v))
            .filter_map(|v| body.vertex(v))
            .any(|v| {
                v.edges().any(|y| {
                    let on = |face: FaceId| y.fins().any(|fin| fin.face == face);
                    y.id() != self.edge && y.id() != x && on(g) && on(foot)
                })
            })
    }

    /// The bound of the strip `s` along `line`.
    fn bound(&self, line: &Piece, s: f64) -> Bound {
        let (q, [t, _]) = (line.point(s), line.directions(s));
        let q = self.p + self.x * q.x + self.y * q.y;
        let t = self.x * t.x + self.y * t.y;
        if let Course::Turn(o, a, _) = self.course {
            let w = q - o;
            let out = w - a * w.dot(a);
            let across = out.normalized().map_or(0.0, |u| t.dot(*u));
            if across.abs() > LEVEL {
                // the ball about the axis that `t` is square to at `q`
                let l = -out.length() / across;
                return Bound::Ball(q + t * l, l.abs(), -l.signum());
            }
        }
        Bound::Plane(q, t)
    }

    /// Whether `curve` over `over` comes into the strip, more than sixteen zones inside each bound and
    /// each end of the edge; `true` where that is not told.
    ///
    /// The curve is cut where it meets the *drawn in* bounds, the ones it is then held against, so
    /// that between two cuts it is on one side of each and one point tells which, however its
    /// parameter runs.
    fn enters(
        &self,
        curve: &Curve,
        over: Extent1d,
        (bounds, far): (&[Bound; 2], f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let near = 16.0 * self.tol;
        let [start, foot] = bounds;
        // each above zero inside the strip
        let mut inside = Vec::with_capacity(4);
        for bound in [start.drawn(near, 1.0), foot.drawn(near, -1.0)] {
            match bound {
                Some(b) => inside.push(b),
                // a ball drawn in to nothing: no point is inside it
                None => return Ok(false),
            }
        }
        match self.course {
            Course::Line(d, [lo, hi]) => {
                inside.push((Bound::Plane(self.p + d * (lo + near), d), 1.0));
                inside.push((Bound::Plane(self.p + d * (hi - near), d), -1.0));
            }
            // by the angle, as its two planes run on past the axis ([`Self::beside`])
            Course::Turn(..) | Course::Other => {}
        }
        let mut met: Vec<Bound> = inside.iter().map(|(b, _)| *b).collect();
        if let Course::Turn(o, a, Some([lo, hi])) = self.course {
            let slack = self.slack(o, a, near);
            met.extend([lo + slack, hi - slack].map(|s| Bound::Plane(o, self.round(o, a, s)[1])));
        }
        let mut at = vec![over.min(), over.max()];
        for bound in met {
            let Some(zeros) = self.zeros(curve, over, &bound, budget, stop)? else {
                return Ok(true);
            };
            at.extend(zeros.iter().flat_map(|z| [z.start(), z.end()]));
        }
        // a stretch along a drawn in bound is within the zone of it: possibly inside
        let within = |x: Point3| {
            inside
                .iter()
                .all(|(b, way)| way * b.value(x) > -2.0 * self.tol)
                && self.beside(x, near)
        };
        if matches!(self.course, Course::Other) {
            // where it crosses the plane at the middle, before the foot: a point there is no farther
            // from the edge than the foot
            let square = Bound::Plane(self.p, self.x.cross(self.y));
            let Some(crossed) = self.zeros(curve, over, &square, budget, stop)? else {
                return Ok(true);
            };
            let there = |u: f64| {
                let x = curve.point(u);
                within(x) && (x - self.p).length() <= far
            };
            return Ok(crossed.iter().any(|z| {
                let (a, b) = (z.start(), z.end());
                let mut on: Vec<f64> = at.iter().copied().filter(|u| *u > a && *u < b).collect();
                on.extend([a, b]);
                on.sort_by(f64::total_cmp);
                on.iter().any(|u| there(*u))
                    || on
                        .windows(2)
                        .any(|w| matches!(*w, [a, b] if there(0.5 * (a + b))))
            }));
        }
        at.sort_by(f64::total_cmp);
        Ok(at.windows(2).any(|w| {
            let &[a, b] = w else {
                return false;
            };
            let mid = 0.5 * (a + b);
            // no number between two cuts apart in space: what lies between is not told
            let unread = a < b
                && !(mid > a && mid < b)
                && (curve.point(a) - curve.point(b)).length() > self.tol;
            unread || within(curve.point(mid))
        }))
    }

    /// Where `curve` over `over` meets `bound`; `None` where a search of it gives no answer.
    fn zeros(
        &self,
        curve: &Curve,
        over: Extent1d,
        bound: &Bound,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Zero>>, InsertError> {
        let Some(property) = bound.property() else {
            return Ok(None);
        };
        read_off(curve.property_zeros(over, property, self.tol, budget, stop))
    }

    /// The angle of `near` at the edge, turning about the axis through `o` along `a`.
    fn slack(&self, o: Point3, a: Vec3, near: f64) -> f64 {
        near / a.cross(self.p - o).length()
    }

    /// Whether `x` is between the ends of an edge that turns, by `near` less two zones; `true` beside
    /// any other, whose ends are bounds of the strip or are not read.
    fn beside(&self, x: Point3, near: f64) -> bool {
        let Course::Turn(o, a, Some([lo, hi])) = self.course else {
            return true;
        };
        let ([u, v], w) = (self.round(o, a, 0.0), x - o);
        let s = fmath::atan2(w.dot(v), w.dot(u));
        // two zones let in at `x` itself, as at every other bound: a stretch along an end's plane
        let slack = self.slack(o, a, near) - 2.0 * self.tol / a.cross(w).length();
        [s - 2.0 * PI, s, s + 2.0 * PI]
            .iter()
            .any(|s| *s > lo + slack && *s < hi - slack)
    }

    /// Away from the axis, and the way of the turn, `s` round from the middle.
    fn round(&self, o: Point3, a: Vec3, s: f64) -> [Vec3; 2] {
        let w = self.p - o;
        let u = (w - a * w.dot(a)).normalized().map_or(self.x, |u| *u);
        let v = a.cross(u);
        let (sn, c) = fmath::sin_cos(s);
        [u * c + v * sn, v * c - u * sn]
    }
}

/// How `e` runs from its middle `p`.
fn course(body: &Brep, e: EdgeId, p: Point3, tol: f64) -> Course {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Course::Other;
    };
    if let Some((_, d)) = crate::flat::line_of(curve, *interval, tol) {
        let [a, b] = [interval.min(), interval.max()].map(|u| (curve.point(u) - p).dot(d));
        return Course::Line(d, [a.min(b), a.max(b)]);
    }
    let Curve::Circle(c) = curve else {
        return Course::Other;
    };
    let f = c.frame();
    let turn = interval.max() - interval.min();
    let ends = (turn < 2.0 * PI - 1e-9).then_some([-0.5 * turn, 0.5 * turn]);
    Course::Turn(f.origin(), *f.z(), ends)
}

/// Whether two faces lie on one surface, as far as the body tells two points apart by `p`: read as
/// the analytic surfaces they stand for whatever the setting, which only compares them.
pub(crate) fn one_surface(
    body: &Brep,
    [f, g]: [FaceId; 2],
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let (Some(a), Some(b)) = (
        surface(body, f, true, budget, stop)?,
        surface(body, g, true, budget, stop)?,
    ) else {
        return Ok(false);
    };
    let reach = body
        .face(g)
        .into_iter()
        .flat_map(|g| g.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .filter_map(|x| match body.edge(x)?.shape() {
            EdgeShape::Curve { curve, interval } => Some(
                [interval.min(), 0.5 * (interval.min() + interval.max())]
                    .map(|u| (curve.point(u) - p).length())
                    .into_iter()
                    .fold(0.0, f64::max),
            ),
            EdgeShape::Collapsed => None,
        })
        .fold(0.0, f64::max);
    let near = 16.0 * tol;
    let turned = |u: Vec3, v: Vec3| u.cross(v).length() * reach <= near;
    let off = |o: Point3, a: Vec3, q: Point3| a.cross(q - o).length();
    // the point of the line through `o` along `a` by `p`
    let by = |o: Point3, a: Vec3| o + a * (p - o).dot(a);
    Ok(match (&a, &b) {
        (Surface::Plane(a), Surface::Plane(b)) => {
            let (n, m) = (*a.frame().z(), *b.frame().z());
            let q = p - m * (p - b.frame().origin()).dot(m);
            turned(n, m) && (q - a.frame().origin()).dot(n).abs() <= near
        }
        (Surface::Cylinder(a), Surface::Cylinder(b)) => {
            let ([n, m], [o, q]) = (
                [*a.frame().z(), *b.frame().z()],
                [a.frame().origin(), b.frame().origin()],
            );
            turned(n, m)
                && off(o, n, by(q, m)) <= near
                && (a.radius().mm() - b.radius().mm()).abs() <= near
        }
        (Surface::Sphere(a), Surface::Sphere(b)) => {
            (a.frame().origin() - b.frame().origin()).length() <= near
                && (a.radius().mm() - b.radius().mm()).abs() <= near
        }
        (a, b) => a == b,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// The strip beside the edge along X from -10 to 10, on the wall `y = 0`, up to a foot at 0.95.
    fn strip() -> (Own, [Bound; 2]) {
        let side = |t: Vec2, m: Vec2| Piece {
            q: Vec2::new(0.0, 0.0),
            t,
            m,
            kappa: 0.0,
            from: 0.0,
            len: f64::INFINITY,
        };
        let own = Own {
            edge: EdgeId::from_raw(0),
            p: Point3::ORIGIN,
            x: Vec3::Y,
            y: Vec3::Z,
            lines: [
                side(Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0)),
                side(Vec2::new(0.0, 1.0), Vec2::new(1.0, 0.0)),
            ],
            faces: [FaceId::from_raw(0), FaceId::from_raw(1)],
            course: Course::Line(Vec3::X, [-10.0, 10.0]),
            tol: 1e-5,
            scale: 1.0,
        };
        let bounds = [0.0, 0.95].map(|s| Bound::Plane(Point3::new(0.0, 0.0, s), Vec3::Z));
        (own, bounds)
    }

    fn enters(from: [f64; 3], to: [f64; 3], weights: [f64; 2]) -> bool {
        let (own, bounds) = strip();
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsCurve::new(knots, vec![from, to], Some(weights.to_vec())).unwrap();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let (curve, mut budget) = (Curve::Nurbs(Arc::new(net)), Budget::unlimited());
        own.enters(&curve, over, (&bounds, 0.95), &mut budget, &Stop::new())
            .unwrap()
    }

    /// Review 1327J: a joint that leans from 0.8 up at one end of the edge to 1.2 at the other is in the
    /// strip up to 0.95 for the first three eighths of the edge, whatever its parameter does. Weights
    /// a million apart crowd that part into a millionth of it, and it was missed.
    #[test]
    fn a_joint_in_the_strip_is_found_however_its_parameter_runs() {
        for weights in [[1.0, 1.0], [1e6, 1.0], [1.0, 1e6], [1e12, 1.0]] {
            assert!(
                enters([-10.0, 0.0, 0.8], [10.0, 0.0, 1.2], weights),
                "{weights:?}"
            );
            assert!(
                enters([10.0, 0.0, 1.2], [-10.0, 0.0, 0.8], weights),
                "{weights:?}"
            );
            // above the foot, and past the edge's end
            assert!(
                !enters([-10.0, 0.0, 0.96], [10.0, 0.0, 1.2], weights),
                "{weights:?}"
            );
            assert!(
                !enters([10.0, 0.0, 0.2], [30.0, 0.0, 0.8], weights),
                "{weights:?}"
            );
        }
    }

    /// The same where the edge turns: a joint square to it all along the drawn in end is possibly in the
    /// strip whatever the last bits say, one ten zones nearer the end is not.
    #[test]
    fn a_joint_along_the_drawn_in_end_of_an_arc_is_not_told_out() {
        let (mut own, _) = strip();
        own.p = Point3::new(10.0, 0.0, 0.0);
        let bounds = [10.0, 9.05].map(|r| Bound::Ball(Point3::ORIGIN, r, -1.0));
        let mut found = |ends: [f64; 2], s: f64| {
            own.course = Course::Turn(Point3::ORIGIN, Vec3::Z, Some(ends));
            let (sn, c) = fmath::sin_cos(s);
            let at = |r: f64| [r * c, r * sn, 0.0];
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = NurbsCurve::new(knots, vec![at(9.9), at(9.5)], None).unwrap();
            let (curve, mut budget) = (Curve::Nurbs(Arc::new(net)), Budget::unlimited());
            let over = Extent1d::new(0.0, 1.0).unwrap();
            own.enters(&curve, over, (&bounds, 0.95), &mut budget, &Stop::new())
                .unwrap()
        };
        let zone = 1e-5 / 10.0;
        for k in 1..=40 {
            let end = 0.07 * f64::from(k);
            let ends = [-end, end];
            for way in [-1.0, 1.0] {
                assert!(found(ends, way * (end - 16.0 * zone)), "{end} {way}");
                assert!(!found(ends, way * (end - 6.0 * zone)), "{end} {way}");
            }
        }
    }
}
