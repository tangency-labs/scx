// Written for solidcorex. Apache-2.0.
//! Whether a chamfer's foot, measured on its own face's surface run on, has passed a smooth edge
//! onto another surface anywhere along the picked edge (rows `PF9530`, `PF9531`, review 1319R).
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
//! edge it is looked at in the plane at the edge's middle alone.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Property};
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
    /// either side, or whether it does is not told.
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
        let mut seen = vec![face];
        let mut next = 0;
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
                    || !self.enters(curve, *interval, (&bounds, foot), budget, stop)?
                {
                    continue;
                }
                match crate::plan::character(body, x, self.scale, budget, stop) {
                    Ok(Character::Smooth) => {}
                    Ok(_) => continue,
                    Err(cause) => return halted(cause).map_or(Ok(true), Err),
                }
                if !one_surface(body, [f, g], self.p, self.tol, budget, stop)? {
                    return Ok(true);
                }
                seen.push(g);
            }
        }
        Ok(false)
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

    /// Whether `curve` over `over` comes between the bounds and the edge's ends; `true` where a
    /// search of it gives no answer.
    fn enters(
        &self,
        curve: &Curve,
        over: Extent1d,
        ([start, foot], far): (&[Bound; 2], f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let near = 16.0 * self.tol;
        let within = |x: Point3| start.value(x) > near && foot.value(x) < -near;
        let square = self.x.cross(self.y);
        let mut met = vec![start.property(), foot.property()];
        match self.course {
            Course::Line(d, ends) => {
                met.extend(ends.map(|s| Bound::Plane(self.p + d * s, d).property()));
            }
            Course::Turn(o, a, Some(ends)) => {
                met.extend(ends.map(|s| Bound::Plane(o, self.round(o, a, s)[1]).property()));
            }
            Course::Turn(_, _, None) => {}
            Course::Other => met = vec![Bound::Plane(self.p, square).property()],
        }
        let mut at = vec![over.min(), over.max()];
        for property in met {
            let Some(property) = property else {
                return Ok(true);
            };
            let zeros = curve.property_zeros(over, property, self.tol, budget, stop);
            let Some(zeros) = read_off(zeros)? else {
                return Ok(true);
            };
            at.extend(zeros.iter().flat_map(|z| [z.start(), z.end()]));
        }
        if matches!(self.course, Course::Other) {
            // where it crosses the plane, on the edge's own side of it
            return Ok(at.iter().skip(2).any(|u| {
                let x = curve.point(*u);
                // a point of the section before the foot is no farther than the foot
                within(x) && (x - self.p).length() <= far
            }));
        }
        at.sort_by(f64::total_cmp);
        Ok(at.windows(2).any(|w| match *w {
            [a, b] => {
                let x = curve.point(0.5 * (a + b));
                within(x) && self.beside(x, near)
            }
            _ => false,
        }))
    }

    /// Whether `x` is between the edge's ends, by more than `near`.
    fn beside(&self, x: Point3, near: f64) -> bool {
        match self.course {
            Course::Line(d, [lo, hi]) => {
                let s = (x - self.p).dot(d);
                s > lo + near && s < hi - near
            }
            Course::Turn(o, a, Some([lo, hi])) => {
                let ([u, v], w) = (self.round(o, a, 0.0), x - o);
                let s = fmath::atan2(w.dot(v), w.dot(u));
                let slack = near / a.cross(self.p - o).length();
                [s - 2.0 * PI, s, s + 2.0 * PI]
                    .iter()
                    .any(|s| *s > lo + slack && *s < hi - slack)
            }
            Course::Turn(_, _, None) | Course::Other => true,
        }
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
