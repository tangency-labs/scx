// Written for solidcorex. Apache-2.0.
//! A concave chamfer that fills past a wall's rim (row `PF2081`, the pin's
//! `blend::fill_past_rim`, SolidCraft #2695, #26004, #26110, #28426): the planner query an
//! application calls before it builds a chamfer whose leg along the wall would stand proud of
//! the outside surface past the rim (a groove's floor edges chamfered wider than the groove is
//! deep). The chamfer is what would be built on the walls carried on past the rim, less what
//! then stands outside the outside surface; the application builds it from the plan.
//!
//! | Rust                   | What                                                        |
//! |------------------------|-------------------------------------------------------------|
//! | [`fill_past_rim`]      | the query: the plan, or the [`Unplanned`] reason             |
//! | [`FillPastRim`]        | the plan: walls, rims, profile, levels and the bounds        |
//! | [`RimBound`]           | a bound: the solid behind a plane or within a cylinder       |
//! | [`Ruling`]             | how a wall is ruled: a plane, or a cylinder about an axis    |
//! | [`ruling_of`]          | a face's ruling: its plane or cylinder, exact or proved      |
//! | [`walls_direction`]    | the one direction every wall holds                           |
//! | [`Outside`]            | a plane or a cylinder holding the material, its depth        |
//! | [`frame_square_to`]    | the profile's frame square to the walls' direction           |
//! | [`floor_profile`]      | the floor's outline seen along the direction, a [`Region`]   |
//!
//! **Surfaces.** A wall, the floor and the outside surface are read from their surfaces'
//! kinds, exact, or, for another surface, from the plane or cylinder
//! [`scx_surface::recognize`] proves it within the body's approximation accuracy over the
//! face (a thin cut's corner walls can come out as rational B-splines that are cylinders).
//! The pin reads the same through its `analytic_of` within the face's tolerance.
//!
//! **The profile.** Each edge of the floor's boundary gives the trace its wall leaves in the
//! plane square to the direction: a line on a plane wall's own plane, an arc on a cylinder
//! wall's own circle, so the column the application extrudes from it has the walls' own
//! surfaces for sides. The edge's ends and middle lie on that trace within the edge's
//! accuracy, or no profile is read. The pin puts each piece's ends on its own trace and
//! chains the pieces within twice the largest allowance; here the loops' joints are the
//! traces' own meeting points (two lines' crossing, a line's or a circle's crossing with a
//! circle, the touching point where they touch), so each joint lies on both traces and the
//! profile is a [`Region`] whose segments meet exactly. The loops come in the face's own
//! order, each use from its start vertex to its end, so no piece is turned round by guess;
//! the outer loop is the largest, and [`Region::new`] orients it counter-clockwise and the
//! holes clockwise, as the pin does by their signed areas.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::Surface;

use crate::floor_section::CarriedOn;

/// How far from 0 the cosine between two directions may be for them to be square to each
/// other (a wall's normal and the walls' direction), or from 1 for them to be parallel (two
/// axes): the pin's `SQUARE`.
pub(crate) const SQUARE: f64 = 1e-9;

/// The least cosine between the walls' direction and the outside surface's outward normal
/// where the walls rise out through it, and between the direction and the way down a wall at
/// its rim: a wall leans at most 60 degrees from square to the outside surface (the pin's
/// `RISE`).
pub(crate) const RISE: f64 = 0.5;

/// Why reading the walls or the floor stopped short of an answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Halt {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The call was stopped.
    Stopped,
}

/// How a face is ruled: a plane through `origin` with unit `normal` (a direction it holds is
/// square to the normal), or a cylinder about the unit `axis` through `origin` of `radius`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Ruling {
    /// A plane.
    Plane {
        /// A point of it.
        origin: Point3,
        /// Its unit normal.
        normal: Vec3,
    },
    /// A cylinder.
    Axis {
        /// A point of its axis.
        origin: Point3,
        /// Its unit axis.
        axis: Vec3,
        /// Its radius.
        radius: f64,
    },
}

impl Ruling {
    /// Of an analytic surface: a plane's or a cylinder's. `None` for another kind.
    pub(crate) fn of(surface: &Surface) -> Option<Self> {
        match surface {
            Surface::Plane(p) => Some(Self::Plane {
                origin: p.frame().origin(),
                normal: p.frame().z().into(),
            }),
            Surface::Cylinder(c) => {
                let radius = c.radius().mm();
                (radius > 0.0).then(|| Self::Axis {
                    origin: c.frame().origin(),
                    axis: c.frame().z().into(),
                    radius,
                })
            }
            _ => None,
        }
    }

    /// Whether the face holds the unit direction `d` ([`SQUARE`]).
    pub(crate) fn holds(&self, d: Vec3) -> bool {
        match *self {
            Self::Plane { normal, .. } => normal.dot(d).abs() <= SQUARE,
            Self::Axis { axis, .. } => axis.cross(d).length() <= SQUARE,
        }
    }
}

/// The plane or cylinder face `face` lies on: its surface as it is, or the one
/// [`scx_surface::recognize`] proves it within the body's approximation accuracy over the
/// face's uv box (the pin's `implicit_of`, `analytic_of` within the face's tolerance). `None`
/// for a face of no such surface, or one not proved.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn analytic_of(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    if matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)) {
        return Ok(Some(f.surface().clone()));
    }
    let Some(acc) = Accuracy::new(body.resolution().approx()) else {
        return Ok(None);
    };
    let Ok(read) = scx_bodyq::face_surface(body, face) else {
        return Ok(None);
    };
    match read.recognized(acc, budget, stop) {
        Ok(Some(r)) if r.deviation <= acc.length() => Ok(Some(r.surface)),
        Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
            Err(Halt::Exhausted(Exhausted { limit }))
        }
        Err(scx_bodyq::BodyqError::Cancelled) => Err(Halt::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// How face `face` is ruled ([`analytic_of`], [`Ruling::of`]): the pin's `ruling`.
///
/// # Errors
///
/// As [`analytic_of`].
pub(crate) fn ruling_of(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ruling>, Halt> {
    Ok(analytic_of(body, face, budget, stop)?
        .as_ref()
        .and_then(Ruling::of))
}

/// A unit direction square to the unit `n`: the coordinate axis `n` leans along least, less
/// its part along `n` (the pin's `any_square_to`).
pub(crate) fn any_square_to(n: Vec3) -> Option<Vec3> {
    let pick = if n.x.abs() <= n.y.abs() && n.x.abs() <= n.z.abs() {
        Vec3::X
    } else if n.y.abs() <= n.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    (pick - n * pick.dot(n)).normalized().map(Vec3::from)
}

/// The direction the walls are ruled along: a cylinder wall's axis; else the line two planar
/// walls share; else, all walls parallel planes, the way up the first wall square to its edge
/// (`up`). Every wall holds it ([`SQUARE`]). `None` where no direction does (the pin's
/// `walls_direction`).
pub(crate) fn walls_direction(rulings: &[Ruling], up: Vec3) -> Option<Vec3> {
    let axis = rulings.iter().find_map(|r| match *r {
        Ruling::Axis { axis, .. } => Some(axis),
        Ruling::Plane { .. } => None,
    });
    let found = if let Some(axis) = axis {
        axis
    } else {
        let normals: Vec<Vec3> = rulings
            .iter()
            .filter_map(|r| match *r {
                Ruling::Plane { normal, .. } => Some(normal),
                Ruling::Axis { .. } => None,
            })
            .collect();
        let first = *normals.first()?;
        // two planes that are not parallel share one line; parallel ones, the way up the wall
        normals
            .iter()
            .map(|n| first.cross(*n))
            .find(|c| c.length() > SQUARE.sqrt())
            .unwrap_or_else(|| up - first * up.dot(first))
    };
    let d: Vec3 = found.normalized()?.into();
    rulings.iter().all(|r| r.holds(d)).then_some(d)
}

/// A surface holding the material: a plane with its outward normal, or a cylinder with the
/// material inside it (the pin's `Outside`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Outside {
    /// The material behind the plane.
    Plane {
        /// A point of it.
        origin: Point3,
        /// Its unit outward normal.
        normal: Vec3,
    },
    /// The material inside the cylinder.
    Cylinder {
        /// A point of its axis.
        origin: Point3,
        /// Its unit axis.
        axis: Vec3,
        /// Its radius.
        radius: f64,
    },
}

impl Outside {
    /// Of a face's surface ruled as `ruling`, the material side read from the face's outward
    /// normal `n` at a point `p` of it. `None` for a cylinder with the material outside it (a
    /// bore's wall).
    pub(crate) fn of(ruling: Ruling, p: Point3, n: Vec3) -> Option<Self> {
        match ruling {
            Ruling::Plane { origin, normal } => Some(Self::Plane {
                origin,
                normal: if normal.dot(n) < 0.0 { -normal } else { normal },
            }),
            Ruling::Axis {
                origin,
                axis,
                radius,
            } => {
                let v = p - origin;
                let radial = v - axis * v.dot(axis);
                (radial.dot(n) > 0.0).then_some(Self::Cylinder {
                    origin,
                    axis,
                    radius,
                })
            }
        }
    }

    /// The unit outward normal at `p`; `None` on a cylinder's axis.
    pub(crate) fn normal(&self, p: Point3) -> Option<Vec3> {
        match *self {
            Self::Plane { normal, .. } => Some(normal),
            Self::Cylinder { origin, axis, .. } => {
                let v = p - origin;
                (v - axis * v.dot(axis)).normalized().map(Vec3::from)
            }
        }
    }

    /// How far `p` lies inside the surface (negative outside).
    pub(crate) fn depth(&self, p: Point3) -> f64 {
        match *self {
            Self::Plane { origin, normal } => (origin - p).dot(normal),
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let v = p - origin;
                radius - (v - axis * v.dot(axis)).length()
            }
        }
    }

    /// Whether `other` is the same surface with the material on the same side, within `tol`.
    pub(crate) fn same(&self, other: &Self, tol: f64) -> bool {
        match (*self, *other) {
            (
                Self::Plane { origin, normal },
                Self::Plane {
                    origin: o,
                    normal: n,
                },
            ) => normal.dot(n) > 1.0 - SQUARE && (o - origin).dot(normal).abs() <= tol,
            (
                Self::Cylinder {
                    origin,
                    axis,
                    radius,
                },
                Self::Cylinder {
                    origin: o,
                    axis: a,
                    radius: r,
                },
            ) => {
                let v = o - origin;
                axis.cross(a).length() <= SQUARE
                    && (v - axis * v.dot(axis)).length() <= tol
                    && (radius - r).abs() <= tol
            }
            _ => false,
        }
    }
}

/// The profile's frame square to the unit `d` through `origin`: its z axis `d`, its x axis
/// [`any_square_to`] `d` (the pin's `frame_square_to`).
pub(crate) fn frame_square_to(origin: Point3, d: Vec3) -> Option<Frame> {
    Frame::new(origin, d, any_square_to(d)?)
}

/// `p` seen along the frame's z axis, in the frame's (x, y).
pub(crate) fn seen(frame: &Frame, p: Point3) -> Point2 {
    let v = p - frame.origin();
    Point2::new(v.dot(frame.x().into()), v.dot(frame.y().into()))
}

/// The trace a wall leaves in the profile's plane: a line through `at` square to the unit
/// `normal`, or the circle about `centre` of `radius`.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Trace {
    Line { at: Point2, normal: Vec2 },
    Circle { centre: Point2, radius: f64 },
}

impl Trace {
    /// Of a wall ruled as `wall`, seen in `frame`. `None` for a plane wall square to the
    /// frame's plane.
    fn of(wall: Ruling, frame: &Frame) -> Option<Self> {
        match wall {
            Ruling::Plane { origin, normal } => {
                let n = Vec2::new(normal.dot(frame.x().into()), normal.dot(frame.y().into()));
                let unit = n.normalized()?;
                (n.length() > SQUARE).then(|| Self::Line {
                    at: seen(frame, origin),
                    normal: unit.as_vec(),
                })
            }
            Ruling::Axis { origin, radius, .. } => Some(Self::Circle {
                centre: seen(frame, origin),
                radius,
            }),
        }
    }

    /// The line through `at` along the unit `dir`, square to the frame's z axis; `None` along
    /// that axis.
    fn through(at: Point3, dir: Vec3, frame: &Frame) -> Option<Self> {
        let d = Vec2::new(dir.dot(frame.x().into()), dir.dot(frame.y().into()));
        Some(Self::Line {
            at: seen(frame, at),
            normal: Vec2::new(-d.y, d.x).normalized()?.as_vec(),
        })
    }

    /// How far `p` is off the trace.
    fn off(&self, p: Point2) -> f64 {
        match *self {
            Self::Line { at, normal } => (p - at).dot(normal).abs(),
            Self::Circle { centre, radius } => (p.distance(centre) - radius).abs(),
        }
    }

    /// The point of the trace nearest `p`; `p` itself at a circle's centre.
    fn foot(&self, p: Point2) -> Point2 {
        match *self {
            Self::Line { at, normal } => p - normal * (p - at).dot(normal),
            Self::Circle { centre, radius } => match (p - centre).normalized() {
                Some(u) => centre + u.as_vec() * radius,
                None => p,
            },
        }
    }

    /// Where this trace and `other` meet nearest `p`: their crossing, or where they touch
    /// (two lines that are one, a line or a circle tangent to a circle), on a circle where
    /// either is one. `None` where they neither cross nor touch within `reach` of `p`.
    fn meet(&self, other: &Self, p: Point2, reach: f64) -> Option<Point2> {
        let near = |q: Point2| (q.distance(p) <= reach).then_some(q);
        let nearest = |a: Point2, b: Point2| if a.distance(p) <= b.distance(p) { a } else { b };
        match (*self, *other) {
            (Self::Line { at: a, normal: n }, Self::Line { at: b, normal: m }) => {
                let det = n.cross(m);
                if det.abs() <= SQUARE {
                    // one line: the foot of `p` on it
                    return near(self.foot(p));
                }
                // n·x = n·a, m·x = m·b
                let (c, d) = (n.dot(a.to_vec()), m.dot(b.to_vec()));
                let x = (c * m.y - d * n.y) / det;
                let y = (n.x * d - m.x * c) / det;
                near(Point2::new(x, y))
            }
            (Self::Line { at, normal }, Self::Circle { centre, radius })
            | (Self::Circle { centre, radius }, Self::Line { at, normal }) => {
                let f = centre + normal * (at - centre).dot(normal);
                let h2 = radius * radius - f.distance_squared(centre);
                let along = normal.perp();
                let q = if h2 > 0.0 {
                    let h = h2.sqrt();
                    nearest(f + along * h, f - along * h)
                } else {
                    f
                };
                // on the circle, where the arc's ends must lie
                near(Self::Circle { centre, radius }.foot(q))
            }
            (
                Self::Circle {
                    centre: c0,
                    radius: r0,
                },
                Self::Circle {
                    centre: c1,
                    radius: r1,
                },
            ) => {
                let d = c0.distance(c1);
                if d <= SQUARE {
                    // one circle (a wall parted at its seam): the foot of `p` on it
                    return near(self.foot(p));
                }
                let u = (c1 - c0).normalized()?.as_vec();
                let a = (d * d + r0 * r0 - r1 * r1) / (2.0 * d);
                let h2 = r0 * r0 - a * a;
                let f = c0 + u * a;
                let q = if h2 > 0.0 {
                    let h = h2.sqrt();
                    nearest(f + u.perp() * h, f - u.perp() * h)
                } else {
                    f
                };
                near(self.foot(q))
            }
        }
    }
}

/// One use of the floor's boundary: its wall's trace, the points of its start and end
/// vertices and of its edge's middle seen in the frame, how far they may stand off the trace,
/// and whether it is a whole closed edge.
struct Side {
    trace: Trace,
    start: Point2,
    end: Point2,
    middle: Point2,
    allow: f64,
    closed: bool,
}

/// The floor's outline seen along the frame's z axis (the walls' direction), as a region
/// (module docs): each boundary edge's piece on its wall's trace, the loops' joints where the
/// traces meet, the largest loop the outer one. `None` where an edge's points lie off its
/// wall's trace by more than its accuracy, two traces do not meet near their vertex, or the
/// loops do not bound a region ([`Region::new`]) (the pin's `floor_profile` and `piece`).
///
/// # Errors
///
/// [`Unplanned::NotRuled`] with the first face along the boundary that is not a plane or a
/// cylinder holding the direction ([`ruling_of`]); else as [`analytic_of`].
pub(crate) fn floor_profile(
    body: &Brep,
    floor: FaceId,
    frame: &Frame,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Region>, FillPastRimError> {
    let Some(f) = body.face(floor) else {
        return Ok(None);
    };
    let d: Vec3 = frame.z().into();
    let zone = body.resolution().zone().mm();
    let mut loops: Vec<(f64, Vec<Segment>)> = Vec::new();
    for lp in f.loops() {
        let mut sides: Vec<Side> = Vec::new();
        for u in lp.uses() {
            let edge = u.edge();
            let Some(wall) = edge.uses().map(|x| x.face().id()).find(|&w| w != floor) else {
                return Ok(None);
            };
            let not_ruled = Unplanned::NotRuled { face: wall };
            let ruling = ruling_of(body, wall, budget, stop)?.ok_or(not_ruled)?;
            if !ruling.holds(d) {
                return Err(not_ruled.into());
            }
            let Some(trace) = Trace::of(ruling, frame) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Ok(None);
            };
            let middle = seen(frame, curve.point(interval.evaluate(0.5)));
            let (start, end) = (u.start(), u.end());
            let allow = crate::chain::accuracy(body, edge)
                .max(start.accuracy().map_or(zone, |r| r.acc.length().mm()))
                .max(end.accuracy().map_or(zone, |r| r.acc.length().mm()));
            let side = Side {
                trace,
                start: seen(frame, start.point()),
                end: seen(frame, end.point()),
                middle,
                allow,
                closed: start.id() == end.id(),
            };
            if [side.start, side.end, side.middle]
                .into_iter()
                .any(|p| side.trace.off(p) > side.allow)
            {
                return Ok(None);
            }
            sides.push(side);
        }
        let Some(segments) = loop_segments(&sides) else {
            return Ok(None);
        };
        let Ok(curve) = Polycurve::new(segments.clone(), body.resolution()) else {
            return Ok(None);
        };
        loops.push((curve.signed_area().abs(), segments));
    }
    let Some(outer) = loops
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.0.total_cmp(&b.1.0))
        .map(|(i, _)| i)
    else {
        return Ok(None);
    };
    let outer_loop = loops.swap_remove(outer).1;
    let holes = loops.into_iter().map(|(_, s)| s).collect();
    Ok(Region::new(outer_loop, holes, body.resolution()).ok())
}

/// [`floor_profile`] of a floor held as several faces of one surface (a turned surface's
/// seam crossing it parts it in two), each face beside the boundary read exactly
/// ([`Ruling::of`] of its own surface: a B-spline face is not read, the pin's
/// `exact_ruling`, #31193): the sides of the edges between a face of `faces` and a face not
/// among them, the edges between two of them left out, chained into loops by their vertices
/// (each use from its start to its end in its face's order, so a side's end vertex is the
/// next side's start), the largest loop the outer one. `None` where [`floor_profile`] gives
/// none or names a face, or where a side's end starts no other side or starts more than one
/// (the pin's `faces_profile`).
pub(crate) fn faces_profile(body: &Brep, faces: &[FaceId], frame: &Frame) -> Option<Region> {
    let d: Vec3 = frame.z().into();
    let zone = body.resolution().zone().mm();
    let mut left: Vec<(VertexId, VertexId, Side)> = Vec::new();
    for &floor in faces {
        let f = body.face(floor)?;
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            let edge = u.edge();
            let mut beside = edge.uses().map(|x| x.face().id());
            if beside.clone().all(|g| faces.contains(&g)) {
                continue;
            }
            let wall = beside.find(|g| !faces.contains(g))?;
            let ruling = Ruling::of(body.face(wall)?.surface())?;
            if !ruling.holds(d) {
                return None;
            }
            let trace = Trace::of(ruling, frame)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            let (start, end) = (u.start(), u.end());
            let allow = crate::chain::accuracy(body, edge)
                .max(start.accuracy().map_or(zone, |r| r.acc.length().mm()))
                .max(end.accuracy().map_or(zone, |r| r.acc.length().mm()));
            let side = Side {
                trace,
                start: seen(frame, start.point()),
                end: seen(frame, end.point()),
                middle: seen(frame, curve.point(interval.evaluate(0.5))),
                allow,
                closed: start.id() == end.id(),
            };
            if [side.start, side.end, side.middle]
                .into_iter()
                .any(|p| side.trace.off(p) > side.allow)
            {
                return None;
            }
            left.push((start.id(), end.id(), side));
        }
    }
    let mut loops: Vec<(f64, Vec<Segment>)> = Vec::new();
    while let Some((from, mut to, first)) = left.pop() {
        let mut sides = vec![first];
        while to != from {
            let mut next = left.iter().enumerate().filter(|(_, s)| s.0 == to);
            let (i, _) = next.next()?;
            if next.next().is_some() {
                return None;
            }
            let (_, end, side) = left.swap_remove(i);
            sides.push(side);
            to = end;
        }
        let segments = loop_segments(&sides)?;
        let curve = Polycurve::new(segments.clone(), body.resolution()).ok()?;
        loops.push((curve.signed_area().abs(), segments));
    }
    let outer = loops
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.0.total_cmp(&b.1.0))
        .map(|(i, _)| i)?;
    let outer_loop = loops.swap_remove(outer).1;
    let holes = loops.into_iter().map(|(_, s)| s).collect();
    Region::new(outer_loop, holes, body.resolution()).ok()
}

/// The outline of a flat floor held as `faces` of one plane, the loop `rim` lies on alone, seen
/// along `frame`'s z axis (the plane's normal): [`faces_profile`] with each side on its own
/// edge's line or circle where that is one, so what stands on a rim the caller does not ask of
/// may lean, and with the loop's holes left out; and the edges the loop runs along. `None` where `rim` is not between `faces` and a
/// face not among them, a side of its loop is neither a line, a circle nor on a wall that holds the
/// direction, or the loop bounds no region. `up`: the rims across which the floor runs on up
/// into another blend, none of which ends it; the sides beside them are carried on under that
/// blend as far as `reach` from the frame's origin ([`carried_under`]). `step` pays for each rim before it
/// is read or walked, `None` where that is halted.
pub(crate) fn outline_at(
    body: &Brep,
    faces: &[FaceId],
    rim: EdgeId,
    frame: &Frame,
    (up, reach): (&BTreeSet<EdgeId>, f64),
    step: &mut dyn FnMut() -> Option<()>,
) -> Option<(Region, Vec<EdgeId>, Vec<CarriedOn>)> {
    let d: Vec3 = frame.z().into();
    let zone = body.resolution().zone().mm();
    let mut left = Vec::new();
    // the uses not walked yet that start at each vertex, and the one the walk begins with
    let mut starts: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    let mut first = None;
    for &floor in faces {
        for u in body.face(floor)?.loops().flat_map(scx_brep::Loop::uses) {
            step()?;
            let edge = u.edge();
            let mut beside = edge.uses().map(|x| x.face().id());
            if beside.clone().all(|g| faces.contains(&g)) {
                continue;
            }
            if first.is_none() && edge.id() == rim {
                first = Some(left.len());
            }
            starts.entry(u.start().id()).or_default().push(left.len());
            left.push((
                u.start().id(),
                u.end().id(),
                u,
                beside.find(|g| !faces.contains(g))?,
            ));
        }
    }
    let first = first?;
    let (mut sides, mut along) = (Vec::new(), Vec::new());
    let mut stands = Vec::new();
    let mut over = false;
    let mut next = Some(first);
    let from = left.get(first)?.0;
    while let Some(i) = next {
        step()?;
        let (start, end, u, wall) = *left.get(i)?;
        if let Some(on) = starts.get_mut(&start) {
            on.retain(|k| *k != i);
        }
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let trace = match curve {
            Curve::Line(l) => Trace::through(l.origin(), l.direction(), frame),
            Curve::Circle(c) if Vec3::from(c.frame().z()).cross(d).length() <= SQUARE => {
                Some(Trace::Circle {
                    centre: seen(frame, c.frame().origin()),
                    radius: c.radius().mm(),
                })
            }
            _ => Ruling::of(body.face(wall)?.surface())
                .filter(|r| r.holds(d))
                .and_then(|r| Trace::of(r, frame)),
        }?;
        let (start, stop) = (u.start(), u.end());
        let side = Side {
            trace,
            start: seen(frame, start.point()),
            end: seen(frame, stop.point()),
            middle: seen(frame, curve.point(interval.evaluate(0.5))),
            allow: crate::chain::accuracy(body, edge)
                .max(start.accuracy().map_or(zone, |r| r.acc.length().mm()))
                .max(stop.accuracy().map_or(zone, |r| r.acc.length().mm())),
            closed: start.id() == stop.id(),
        };
        if [side.start, side.end, side.middle]
            .into_iter()
            .any(|p| side.trace.off(p) > side.allow)
        {
            return None;
        }
        sides.push(side);
        along.push(edge.id());
        over |= up.contains(&edge.id());
        // a side carried on under another blend is its wall's: that wall stands square
        stands.push(match body.face(wall)?.surface() {
            Surface::Plane(p) => Vec3::from(p.frame().z()).dot(d).abs() <= SQUARE,
            _ => false,
        });
        next = if end == from {
            None
        } else {
            match starts.get(&end)?.as_slice() {
                [i] => Some(*i),
                _ => return None,
            }
        };
    }
    let mut on: Vec<CarriedOn> = Vec::new();
    if over {
        let mut told = Vec::with_capacity(sides.len());
        for ((side, e), stands) in sides.into_iter().zip(&along).zip(stands) {
            // for this step, and the one that carries the side on
            step()?;
            step()?;
            told.push((side, up.contains(e), stands));
        }
        let (all, lines) = carried_under(told, reach)?;
        sides = all;
        let at = |p: Point2| frame.origin() + frame.x() * p.x + frame.y() * p.y;
        for (k, line) in lines {
            on.push((*along.get(k)?, line.map(at)));
        }
    }
    let region = Region::new(loop_segments(&sides)?, Vec::new(), body.resolution()).ok()?;
    Some((region, along, on))
}

/// The place of a side in a loop, and the piece of its line it is carried on over.
type Added = (usize, [Point2; 2]);

/// The sides of a floor's outline where some of them end nothing (row `PF10873`: another boss's
/// foot, across whose contact line the floor runs on up): each run of those is left out, and the two
/// sides beside it are carried on along their own lines, to each other where they are one line or
/// meet, else as far as `reach` from the frame's origin, where a line past everything the caller
/// asks of joins them. `sides` in the loop's order, each with whether it ends nothing and
/// whether its wall is a plane square to the floor. `None` where a side to carry on is no such plane's,
/// or the join comes within `reach`. And each side carried on, by its place in `sides`, with the piece added
/// to it: whether the body has a wall there is the caller's to read ([`crate::floor_section`]).
fn carried_under(sides: Vec<(Side, bool, bool)>, reach: f64) -> Option<(Vec<Side>, Vec<Added>)> {
    let first = sides.iter().position(|(_, up, _)| !up)?;
    let mut left: Vec<_> = sides.into_iter().enumerate().collect();
    let mut on: Vec<Added> = Vec::new();
    let mut place = first;
    left.rotate_left(first);
    let mut out: Vec<Side> = Vec::with_capacity(left.len() + 1);
    // the side before a run left out, by whether it may be carried on
    let mut before = false;
    let mut gap = false;
    let mut opens = false;
    for (k, (side, up, stands)) in left {
        if up {
            gap = true;
            continue;
        }
        if gap {
            let from = out.last_mut()?;
            let ends = (from.end, side.start);
            let (to, join) = joined(from, side, before && stands, reach)?;
            on.extend([(place, [ends.0, from.end]), (k, [to.start, ends.1])]);
            out.extend(join);
            out.push(to);
        } else {
            if out.is_empty() {
                opens = stands;
            }
            out.push(side);
        }
        (before, gap, place) = (stands, false, k);
    }
    // the run left out that closes the loop
    if gap {
        if out.len() < 2 {
            return None;
        }
        let to = out.remove(0);
        let from = out.last_mut()?;
        let ends = (from.end, to.start);
        let (to, join) = joined(from, to, before && opens, reach)?;
        on.extend([(place, [ends.0, from.end]), (first, [to.start, ends.1])]);
        out.extend(join);
        out.push(to);
    }
    Some((out, on))
}

/// `from`'s end and `to`'s start carried on along their lines to each other ([`carried_under`]):
/// `to` as it then starts, and the side between them where they do not meet.
fn joined(from: &mut Side, mut to: Side, stand: bool, reach: f64) -> Option<(Side, Option<Side>)> {
    let along = |s: &Side| (s.end - s.start).normalized().map(UnitVec2::as_vec);
    if !stand
        || !matches!(from.trace, Trace::Line { .. })
        || !matches!(to.trace, Trace::Line { .. })
    {
        return None;
    }
    // on past the end of the one, and back before the start of the other
    let (on, back) = (along(from)?, along(&to)? * -1.0);
    let gap = to.start - from.end;
    let turn = on.x * back.y - on.y * back.x;
    let allow = from.allow + to.allow;
    if turn.abs() <= SQUARE {
        let apart = (on.x * gap.y - on.y * gap.x).abs();
        if on.dot(back) < 0.0 && gap.dot(on) > 0.0 && apart <= allow {
            // one line, cut by the other blend: carried on through
            from.end = to.start;
            return Some((to, None));
        }
    } else {
        let s = (gap.x * back.y - gap.y * back.x) / turn;
        let t = (gap.x * on.y - gap.y * on.x) / turn;
        if s > 0.0 && t > 0.0 {
            let at = from.end + on * s;
            (from.end, to.start) = (at, at);
            return Some((to, None));
        }
    }
    let origin = Point2::new(0.0, 0.0);
    let far = 2.0 * (reach + from.end.distance(origin) + to.start.distance(origin));
    let (a, b) = (from.end + on * far, to.start + back * far);
    let u = (b - a).normalized()?.as_vec();
    let normal = Vec2::new(-u.y, u.x);
    if (a - origin).dot(normal).abs() <= reach {
        return None;
    }
    (from.end, to.start) = (a, b);
    let join = Side {
        trace: Trace::Line { at: a, normal },
        start: a,
        end: b,
        middle: a + (b - a) * 0.5,
        allow,
        closed: false,
    };
    Some((to, Some(join)))
}

/// A loop's segments from its sides in order: a whole circle for a lone closed circular
/// side; else each side's piece between the joints where its trace meets the one before and
/// the one after, an arc running through its edge's middle.
fn loop_segments(sides: &[Side]) -> Option<Vec<Segment>> {
    if let [one] = sides {
        return match one.trace {
            Trace::Circle { centre, radius } if one.closed => {
                Segment::circle_seamed_at(centre, radius, one.start, Sense::Forward)
                    .map(|s| vec![s])
            }
            _ => None,
        };
    }
    let n = sides.len();
    // the joint before side i: where side i - 1's trace meets side i's, near side i's start
    let mut joints = Vec::with_capacity(n);
    for (i, side) in sides.iter().enumerate() {
        let before = sides.get((i + n - 1) % n)?;
        let reach = 2.0 * (side.allow + before.allow);
        joints.push(before.trace.meet(&side.trace, side.start, reach)?);
    }
    let mut out = Vec::with_capacity(n);
    for (i, side) in sides.iter().enumerate() {
        let (a, z) = (*joints.get(i)?, *joints.get((i + 1) % n)?);
        out.push(match side.trace {
            Trace::Line { .. } => Segment::line(a, z),
            Trace::Circle { centre, .. } => {
                // counter-clockwise where the middle lies on the way from a to z that way
                let angle = |p: Point2| (p - centre).angle();
                let tau = std::f64::consts::TAU;
                let ccw = |from: f64, to: f64| (to - from).rem_euclid(tau);
                let (a0, am, a1) = (angle(a), angle(side.middle), angle(z));
                let sense = if ccw(a0, am) <= ccw(a0, a1) {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                Segment::arc(centre, a, z, sense)
            }
        });
    }
    Some(out)
}

/// The solid inside a surface holding the material, within the plan's box: what the
/// application intersects or subtracts (the pin's `Bound`).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RimBound {
    /// What lies behind a plane: the square of half-width `half` about `frame`'s origin in
    /// its (x, y), swept along its z axis (the plane's outward normal) from `from` to `to`.
    Prism {
        /// The frame: its origin on the plane, its z axis the plane's outward normal.
        frame: Frame,
        /// The square's half-width.
        half: f64,
        /// Where the prism starts along the outward normal (behind the plane).
        from: f64,
        /// Where it ends: the plane.
        to: f64,
    },
    /// What lies within a cylinder: from `base` along the unit `axis`, `height` long.
    Cylinder {
        /// The centre of its start.
        base: Point3,
        /// Its unit axis.
        axis: Vec3,
        /// Its radius.
        radius: f64,
        /// Its length along the axis.
        height: f64,
    },
}

impl Outside {
    /// The solid inside the surface within the box `bounds` of diagonal `diag`: a prism or a
    /// cylinder reaching past the box every way (the pin's `Outside::bound`).
    fn bound(&self, bounds: &Extent3d, diag: f64) -> Option<RimBound> {
        let centre = bounds.mid();
        match *self {
            Self::Plane { origin, normal } => {
                let at = centre - normal * (centre - origin).dot(normal);
                Some(RimBound::Prism {
                    frame: Frame::new(at, normal, any_square_to(normal)?)?,
                    half: diag,
                    from: -2.0 * diag,
                    to: 0.0,
                })
            }
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let h = (centre - origin).dot(axis);
                Some(RimBound::Cylinder {
                    base: origin + axis * (h - diag),
                    axis,
                    radius,
                    height: 2.0 * diag,
                })
            }
        }
    }
}

/// Where a concave chamfer fills past its walls' rims, and the solids that carry the walls on
/// and clip what the chamfer adds (the pin's `FillPastRim`; module docs). The application:
///
/// 1. builds the groove's column: [`FillPastRim::profile`] in [`FillPastRim::frame`]
///    extruded along [`FillPastRim::direction`] between [`FillPastRim::levels`]; its sides are
///    the walls' own surfaces;
/// 2. fills the groove (the column within [`FillPastRim::inside`]), joins on the box
///    ([`FillPastRim::bounds`], cut back to each of [`FillPastRim::ends`]) less what lies
///    inside the outside surface, and cuts the groove again: the column less
///    [`FillPastRim::below`]. Each wall is then one face from the floor up past its rim;
/// 3. chamfers the edges on that body: the walls go on past where the chamfer reaches;
/// 4. keeps, of what the chamfer adds, what lies inside the outside surface, and joins it to
///    the body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct FillPastRim {
    /// The face the edges share.
    pub floor: FaceId,
    /// The chamfered edges' other faces, in the edges' order without repeats.
    pub walls: Vec<FaceId>,
    /// The faces the walls meet across their rims, on the outside surface.
    pub outside: Vec<FaceId>,
    /// The unit direction the walls are ruled along, out through the outside surface.
    pub direction: Vec3,
    /// The profile's frame: its z axis [`FillPastRim::direction`].
    pub frame: Frame,
    /// The floor's outline seen along the direction, in the frame's (x, y).
    pub profile: Region,
    /// The column's extent along the direction from the frame's origin, across the box.
    pub levels: [f64; 2],
    /// The box: the edges' box grown each way by four times the reach, and a margin.
    pub bounds: Extent3d,
    /// What lies inside the outside surface, within the box.
    pub inside: RimBound,
    /// What lies below the floor's surface, within the box.
    pub below: RimBound,
    /// What lies behind each plane the floor meets past the chain's ends (a slot's end on
    /// the part's end face), each holding the whole chain behind it: the box is cut back to
    /// these.
    pub ends: Vec<RimBound>,
}

/// Why the construction does not apply to the edges: the chamfer is then built as any other
/// (the pin's `None`, each cause named).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unplanned {
    /// The edge is not a concave sharp edge between two faces.
    NotConcave {
        /// The edge.
        edge: EdgeId,
    },
    /// No face is shared by every edge, or two are, and both give a plan or neither does.
    NoFloor,
    /// A face beside the floor's boundary, or a wall, is not a plane or a cylinder
    /// (exact, or proved), or does not hold the walls' direction.
    NotRuled {
        /// The face.
        face: FaceId,
    },
    /// The walls hold no one direction, or the edge's wall does not rise along it within
    /// 60 degrees.
    NoDirection,
    /// A face across a wall's rim is the floor, another wall, not on the outside surface
    /// (one plane or one cylinder holding the material), or the walls do not rise out
    /// through it within 60 degrees.
    Rim {
        /// The face across the rim.
        face: FaceId,
    },
    /// No wall has a rim the walls' direction leaves through.
    NoRim,
    /// The floor is not a plane or a cylinder holding the material facing out up the
    /// direction within 60 degrees at every edge.
    Floor,
    /// An edge does not lie below the outside surface.
    NotBelow,
    /// The floor's outline seen along the direction is not read as a region.
    Profile,
}

impl Unplanned {
    /// The cause in words, at the operation level (the edge or face stays a field).
    const fn reason(self) -> &'static str {
        match self {
            Self::NotConcave { .. } => "an edge is not a concave sharp edge between two faces",
            Self::NoFloor => "no one face beside the edges serves as the floor",
            Self::NotRuled { .. } => {
                "a face beside the floor or a wall is not a plane or a cylinder along the walls"
            }
            Self::NoDirection => "the walls do not rise along one direction",
            Self::Rim { .. } => "a face across a wall's rim is not on one outside surface",
            Self::NoRim => "no wall has a rim the walls' direction leaves through",
            Self::Floor => "the floor is not a plane or a cylinder facing up the walls",
            Self::NotBelow => "an edge does not lie below the outside surface",
            Self::Profile => "the floor's outline is not read as a region",
        }
    }
}

/// Why [`fill_past_rim`] gave no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum FillPastRimError {
    /// No edges were given.
    NoEdges,
    /// The reach is not finite and positive.
    Reach,
    /// The construction does not apply.
    Unplanned(Unplanned),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The call was stopped.
    Stopped,
}

impl core::fmt::Display for FillPastRimError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoEdges => write!(f, "no edges were given"),
            Self::Reach => write!(f, "the reach is not finite and positive"),
            Self::Unplanned(why) => {
                write!(f, "the chamfer does not fill past a rim: {}", why.reason())
            }
            Self::Exhausted(_) => write!(f, "the budget ran out"),
            Self::Stopped => write!(f, "the call was stopped"),
        }
    }
}

impl core::error::Error for FillPastRimError {}

impl From<Halt> for FillPastRimError {
    fn from(h: Halt) -> Self {
        match h {
            Halt::Exhausted(e) => Self::Exhausted(e),
            Halt::Stopped => Self::Stopped,
        }
    }
}

impl From<Unplanned> for FillPastRimError {
    fn from(u: Unplanned) -> Self {
        Self::Unplanned(u)
    }
}

/// A face's reading at a point of one of its edges: the point, the face's outward unit
/// normal there, and the unit direction into the face square to the edge.
struct OnFace {
    point: Point3,
    outward: Vec3,
    into: Vec3,
}

/// Face `face` read at parameter `t` of its edge `e` (the pin's `outward` and
/// `evaluate_binormal` on the face's use): the edge's point, the surface's normal at its
/// foot, turned out of the material, and the normal crossed with the edge's way along the
/// face's use, which has the face on its left seen from the front. `None` where a normal or
/// the edge's tangent is not read.
fn on_face(
    body: &Brep,
    face: FaceId,
    e: EdgeId,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OnFace>, Halt> {
    let (Some(f), Some(edge)) = (body.face(face), body.edge(e)) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(None);
    };
    let Some(fin) = edge.fins().find(|x| x.face == face) else {
        return Ok(None);
    };
    let point = curve.point(t);
    let along = curve.jet::<1>(t, Approach::Above).d[0];
    let along = if fin.sense == Sense::Forward {
        along
    } else {
        -along
    };
    let halt = |e: scx_bodyq::BodyqError| match e {
        scx_bodyq::BodyqError::Exhausted { limit } => Err(Halt::Exhausted(Exhausted { limit })),
        scx_bodyq::BodyqError::Cancelled => Err(Halt::Stopped),
        _ => Ok(None),
    };
    let read = match scx_bodyq::face_surface(body, face) {
        Ok(r) => r,
        Err(e) => return halt(e),
    };
    let foot = match read.closest_point(point, None, budget, stop) {
        Ok(c) => c,
        Err(e) => return halt(e),
    };
    let Ok(Some(front)) = read.normal(foot.uv) else {
        return Ok(None);
    };
    let Some(into) = front.cross(along).normalized() else {
        return Ok(None);
    };
    let outward = if f.shell(FaceSide::Front).region().is_solid() {
        -front
    } else {
        front
    };
    Ok(Some(OnFace {
        point,
        outward,
        into: into.into(),
    }))
}

/// The parameter at `s` of the way along edge `e`'s interval; `None` for a collapsed edge.
fn along(body: &Brep, e: EdgeId, s: f64) -> Option<f64> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve { interval, .. } => Some(interval.evaluate(s)),
        EdgeShape::Collapsed => None,
    }
}

/// The surface holding the material face `face` is, read at `at` ([`analytic_of`],
/// [`Outside::of`]); `None` where it is not a plane or a cylinder so.
fn outside_of(
    body: &Brep,
    face: FaceId,
    at: &OnFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Outside>, Halt> {
    Ok(ruling_of(body, face, budget, stop)?.and_then(|r| Outside::of(r, at.point, at.outward)))
}

/// The edges of `face`.
fn edges_of(body: &Brep, face: FaceId) -> Vec<EdgeId> {
    body.face(face).map_or_else(Vec::new, |f| {
        f.loops()
            .flat_map(scx_brep::Loop::uses)
            .map(|u| u.edge().id())
            .collect()
    })
}

/// [`fill_past_rim`] with `floor` the face the edges share (the pin's `plan_with_floor`).
#[allow(clippy::too_many_lines)] // the pin's one reading, step by step
fn plan_with_floor(
    body: &Brep,
    edges: &[EdgeId],
    floor: FaceId,
    reach: f64,
    [tol, size]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FillPastRim, FillPastRimError> {
    // each edge's wall, the way up it at the edge's middle, and the edge's points
    let mut walls: Vec<FaceId> = Vec::new();
    let mut ups = Vec::new();
    let mut points = Vec::new();
    let mut floor_side: Option<OnFace> = None;
    for &e in edges {
        let not_concave = Unplanned::NotConcave { edge: e };
        let Some(edge) = body.edge(e) else {
            return Err(not_concave.into());
        };
        let Some(wall) = edge.fins().map(|f| f.face).find(|&f| f != floor) else {
            return Err(not_concave.into());
        };
        let middle = along(body, e, 0.5).ok_or(not_concave)?;
        if floor_side.is_none() {
            floor_side = Some(on_face(body, floor, e, middle, budget, stop)?.ok_or(not_concave)?);
        }
        if !walls.contains(&wall) {
            walls.push(wall);
        }
        ups.push(
            on_face(body, wall, e, middle, budget, stop)?
                .ok_or(not_concave)?
                .into,
        );
        for s in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let t = along(body, e, s).ok_or(not_concave)?;
            let EdgeShape::Curve { curve, .. } = edge.shape() else {
                return Err(not_concave.into());
            };
            points.push(curve.point(t));
        }
    }
    let mut rulings = Vec::new();
    for &w in &walls {
        rulings.push(ruling_of(body, w, budget, stop)?.ok_or(Unplanned::NotRuled { face: w })?);
    }
    let up = *ups.first().ok_or(Unplanned::NoDirection)?;
    let mut direction = walls_direction(&rulings, up).ok_or(Unplanned::NoDirection)?;
    if direction.dot(up) < 0.0 {
        direction = -direction;
    }
    // the walls go up the direction from each edge
    if ups.iter().any(|u| u.dot(direction) < RISE) {
        return Err(Unplanned::NoDirection.into());
    }
    // the faces the walls meet across their rims (the walls' edges where the way down the
    // wall is down the direction), and the outside surface they lie on
    let mut outside: Vec<FaceId> = Vec::new();
    let mut surface: Option<Outside> = None;
    for &w in &walls {
        for e in edges_of(body, w) {
            if edges.contains(&e) {
                continue;
            }
            let Some(t) = along(body, e, 0.5) else {
                continue;
            };
            let Some(on_wall) = on_face(body, w, e, t, budget, stop)? else {
                continue;
            };
            if on_wall.into.dot(direction) > -RISE {
                continue;
            }
            let Some(o) = body
                .edge(e)
                .and_then(|x| x.fins().map(|f| f.face).find(|&f| f != w))
            else {
                return Err(Unplanned::NoRim.into());
            };
            let rim = Unplanned::Rim { face: o };
            if o == floor || walls.contains(&o) {
                return Err(rim.into());
            }
            let at = on_face(body, o, e, t, budget, stop)?.ok_or(rim)?;
            let here = outside_of(body, o, &at, budget, stop)?.ok_or(rim)?;
            match surface {
                Some(ref known) if !known.same(&here, tol) => return Err(rim.into()),
                Some(_) => {}
                None => surface = Some(here),
            }
            match here.normal(at.point) {
                Some(out) if out.dot(direction) >= RISE => {}
                _ => return Err(rim.into()),
            }
            if !outside.contains(&o) {
                outside.push(o);
            }
        }
    }
    let surface = surface.ok_or(Unplanned::NoRim)?;
    // the floor's surface, a plane or a cylinder holding the material, its way out up the
    // direction at every edge
    let floor_at = floor_side.ok_or(Unplanned::Floor)?;
    let floor_surface =
        outside_of(body, floor, &floor_at, budget, stop)?.ok_or(Unplanned::Floor)?;
    if points.iter().any(|q| {
        floor_surface
            .normal(*q)
            .is_none_or(|m| m.dot(direction) < RISE)
    }) {
        return Err(Unplanned::Floor.into());
    }
    // the planes the floor meets that are not walls, holding every edge behind them
    let mut ends: Vec<Outside> = Vec::new();
    for e in edges_of(body, floor) {
        if edges.contains(&e) {
            continue;
        }
        let Some(o) = body
            .edge(e)
            .and_then(|x| x.fins().map(|f| f.face).find(|&f| f != floor))
        else {
            continue;
        };
        if walls.contains(&o) {
            continue;
        }
        let Some(t) = along(body, e, 0.5) else {
            continue;
        };
        let Some(at) = on_face(body, o, e, t, budget, stop)? else {
            continue;
        };
        if let Some(end @ Outside::Plane { .. }) = outside_of(body, o, &at, budget, stop)?
            && points.iter().all(|q| end.depth(*q) >= -1e3 * tol)
            && !ends.iter().any(|x| x.same(&end, tol))
        {
            ends.push(end);
        }
    }
    // every edge lies below the outside surface
    if points.iter().any(|p| surface.depth(*p) <= 1e3 * tol) {
        return Err(Unplanned::NotBelow.into());
    }
    // the box: the edges' boxes grown by four times the reach and a margin
    let mut boxes = edges.iter().filter_map(|&e| body.edge(e)?.bounding_box());
    let first = boxes.next().ok_or(Unplanned::Profile)?;
    let edges_box = boxes.fold(first, Extent3d::union);
    let grow = 4.0 * reach + size * 1e-3;
    let pad = Vec3::new(grow, grow, grow);
    let bounds = Extent3d::from_corners(edges_box.min() - pad, edges_box.max() + pad)
        .ok_or(Unplanned::Profile)?;
    let diag = (bounds.max() - bounds.min()).length();
    let origin = *points.first().ok_or(Unplanned::Profile)?;
    let frame = frame_square_to(origin, direction).ok_or(Unplanned::NoDirection)?;
    let profile = floor_profile(body, floor, &frame, budget, stop)?.ok_or(Unplanned::Profile)?;
    // the column across the box: the box's corners' levels along the direction
    let mut levels = [f64::INFINITY, f64::NEG_INFINITY];
    for c in bounds.corners() {
        let l = (c - origin).dot(direction);
        levels = [levels[0].min(l), levels[1].max(l)];
    }
    let margin = size * 1e-3 + reach;
    let bound = |o: &Outside| o.bound(&bounds, diag).ok_or(Unplanned::Profile);
    Ok(FillPastRim {
        floor,
        walls,
        outside,
        direction,
        frame,
        profile,
        levels: [levels[0] - margin, levels[1] + margin],
        bounds,
        inside: bound(&surface)?,
        below: bound(&floor_surface)?,
        ends: ends.iter().map(bound).collect::<Result<_, _>>()?,
    })
}

/// Where a concave chamfer of the chain `edges`, reaching `reach` from them (its larger
/// distance), fills past its walls' rims, and the solids that build it (module docs; the
/// pin's `plan` and ops `fill_past_rim_ordered`, row `PF2081`). The floor is the face every
/// edge has; a lone edge whose two faces both qualify is planned only where exactly one of
/// them gives a plan, as the pin does. The work is the faces' and edges' reads: a foot
/// inversion per read, and a certified recognition per face that is not a plane or a
/// cylinder.
///
/// # Errors
///
/// [`FillPastRimError::NoEdges`], [`FillPastRimError::Reach`];
/// [`FillPastRimError::Unplanned`] naming why the construction does not apply (the pin's
/// `None`): the chamfer is then built as any other; [`FillPastRimError::Exhausted`] and
/// [`FillPastRimError::Stopped`].
pub fn fill_past_rim(
    body: &Brep,
    edges: &[EdgeId],
    reach: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FillPastRim, FillPastRimError> {
    if edges.is_empty() {
        return Err(FillPastRimError::NoEdges);
    }
    let reach = reach.mm();
    if !(reach.is_finite() && reach > 0.0) {
        return Err(FillPastRimError::Reach);
    }
    let size = body
        .bounding_box()
        .map_or(0.0, |b| (b.max() - b.min()).length());
    if !(size > 0.0 && size.is_finite()) {
        return Err(Unplanned::NoFloor.into());
    }
    let tol = (size * SQUARE).max(1e-9);
    // the faces every edge has
    let mut common: Option<Vec<FaceId>> = None;
    for &e in edges {
        let concave = match crate::plan::character(body, e, reach, budget, stop) {
            Ok(c) => c == crate::plan::Character::Sharp(crate::plan::Bend::Concave),
            Err(crate::PlanError::Exhausted(x)) => return Err(FillPastRimError::Exhausted(x)),
            Err(crate::PlanError::Stopped) => return Err(FillPastRimError::Stopped),
            Err(_) => false,
        };
        let faces: Vec<FaceId> = body
            .edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect());
        let ([f0, f1], true) = (faces.as_slice(), concave) else {
            return Err(Unplanned::NotConcave { edge: e }.into());
        };
        if f0 == f1 {
            return Err(Unplanned::NotConcave { edge: e }.into());
        }
        common = Some(match common {
            None => faces,
            Some(c) => c.into_iter().filter(|f| faces.contains(f)).collect(),
        });
    }
    let sizes = [tol, size];
    match common.unwrap_or_default().as_slice() {
        [floor] => plan_with_floor(body, edges, *floor, reach, sizes, budget, stop),
        [a, c] => {
            let first = plan_with_floor(body, edges, *a, reach, sizes, budget, stop);
            let second = plan_with_floor(body, edges, *c, reach, sizes, budget, stop);
            match (first, second) {
                (Err(e @ (FillPastRimError::Exhausted(_) | FillPastRimError::Stopped)), _)
                | (_, Err(e @ (FillPastRimError::Exhausted(_) | FillPastRimError::Stopped))) => {
                    Err(e)
                }
                (Ok(p), Err(_)) | (Err(_), Ok(p)) => Ok(p),
                // neither face is more the floor than the other, so neither one's reason is given:
                // which comes first is only the order of the edge's fins
                (Ok(_), Ok(_)) | (Err(_), Err(_)) => Err(Unplanned::NoFloor.into()),
            }
        }
        _ => Err(Unplanned::NoFloor.into()),
    }
}

impl scx_brep::Located for FillPastRimError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Unplanned(c0) => c0.loci(),
            Self::NoEdges | Self::Reach | Self::Exhausted(..) | Self::Stopped => Vec::new(),
        }
    }
}

impl scx_brep::Located for Unplanned {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotConcave { edge } => edge.loci(),
            Self::NotRuled { face } | Self::Rim { face } => face.loci(),
            Self::NoFloor
            | Self::NoDirection
            | Self::NoRim
            | Self::Floor
            | Self::NotBelow
            | Self::Profile => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    const O: Point3 = Point3::new(0.0, 0.0, 0.0);

    fn flat(normal: Vec3) -> Ruling {
        Ruling::Plane { origin: O, normal }
    }

    fn about(axis: Vec3) -> Ruling {
        Ruling::Axis {
            origin: O,
            axis,
            radius: 1.0,
        }
    }

    /// Straight sides through `points`, in order: each with whether it ends nothing, and that its
    /// wall stands square.
    fn sides(points: &[(f64, f64)], up: &[usize]) -> Vec<(Side, bool, bool)> {
        let at = |k: usize| {
            let (x, y) = points[k % points.len()];
            Point2::new(x, y)
        };
        (0..points.len())
            .map(|k| {
                let (start, end) = (at(k), at(k + 1));
                let u = (end - start).normalized().unwrap().as_vec();
                let side = Side {
                    trace: Trace::Line {
                        at: start,
                        normal: Vec2::new(-u.y, u.x),
                    },
                    start,
                    end,
                    middle: start + (end - start) * 0.5,
                    allow: 1e-7,
                    closed: false,
                };
                (side, up.contains(&k), true)
            })
            .collect()
    }

    fn corners(of: Option<(Vec<Side>, Vec<Added>)>) -> Vec<(f64, f64)> {
        let round = |x: f64| (x * 1e9).round() / 1e9;
        (of.unwrap().0.iter())
            .map(|s| (round(s.start.x), round(s.start.y)))
            .collect()
    }

    /// Row `PF10873`: sides on both sides of another blend's contact line go on under it, through,
    /// to their corner, or past the reach, wherever the loop starts.
    #[test]
    fn a_floors_sides_go_on_under_another_blend() {
        // a notch the blend cuts out of the lower side: one line again
        let notch = [
            (0.0, 0.0),
            (4.0, 0.0),
            (5.0, 1.0),
            (6.0, 0.0),
            (9.0, 0.0),
            (9.0, 9.0),
            (0.0, 9.0),
        ];
        let through = corners(carried_under(sides(&notch, &[1, 2]), 5.0));
        assert_eq!(through.len(), 5);
        assert!(!through.contains(&(5.0, 1.0)));
        // a corner under the blend, met inside the list and where the loop closes
        let corner = [(0.0, 0.0), (9.0, 0.0), (9.0, 6.0), (6.0, 9.0), (0.0, 9.0)];
        for turn in 0..5 {
            let mut points = corner;
            points.rotate_left(turn);
            let up = (2 + 5 - turn) % 5;
            let met = corners(carried_under(sides(&points, &[up]), 5.0));
            assert_eq!(met.len(), 4, "{turn}");
            assert!(met.contains(&(9.0, 9.0)), "{turn}: {met:?}");
        }
        // the end of a strip: its two sides run on past the reach, and are joined there
        let strip = [(0.0, 0.0), (9.0, 0.0), (9.0, 4.0), (0.0, 4.0)];
        let on = corners(carried_under(sides(&strip, &[1]), 20.0));
        assert_eq!(on.len(), 4);
        assert_eq!(on.iter().filter(|p| p.0 > 20.0).count(), 2, "{on:?}");
        // a leaning wall is not carried on, nor a loop with no side left
        let mut leaning = sides(&strip, &[1]);
        leaning[0].2 = false;
        assert!(carried_under(leaning, 20.0).is_none());
        assert!(carried_under(sides(&strip, &[0, 1, 2, 3]), 20.0).is_none());
    }

    /// The pin's `the_walls_direction_is_their_common_line`.
    #[test]
    fn the_walls_direction_is_their_common_line() {
        let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
        // two planar walls, normals x and y: the walls hold z
        let d = walls_direction(&[flat(x), flat(y)], z).unwrap();
        assert!(d.cross(z).length() < 1e-15);
        // a cylinder about z and a plane of normal x
        let d = walls_direction(&[about(z), flat(x)], z).unwrap();
        assert!(d.cross(z).length() < 1e-15);
        // parallel planes: up the wall
        let d = walls_direction(&[flat(y), flat(-y)], z).unwrap();
        assert!(d.cross(z).length() < 1e-15);
        // a cylinder about z and a plane of normal z: no common line
        assert!(walls_direction(&[about(z), flat(z)], x).is_none());
        // cylinders about x and about z
        assert!(walls_direction(&[about(x), about(z)], x).is_none());
    }

    /// The pin's `a_cylinder_outside_surface_holds_the_material_inside`.
    #[test]
    fn a_cylinder_outside_surface_holds_the_material_inside() {
        let cyl = Ruling::Axis {
            origin: O,
            axis: Vec3::Z,
            radius: 10.0,
        };
        let p = Point3::new(10.0, 0.0, 3.0);
        let out = Outside::of(cyl, p, Vec3::X).unwrap();
        assert!((out.depth(Point3::new(9.5, 0.0, 0.0)) - 0.5).abs() < 1e-15);
        assert!((out.depth(Point3::new(0.0, 10.25, 7.0)) + 0.25).abs() < 1e-15);
        // a bore: the material outside the cylinder
        assert!(Outside::of(cyl, p, -Vec3::X).is_none());
        // a plane's outward normal is the face's
        let down = Outside::of(flat(Vec3::Z), O, -Vec3::Z).unwrap();
        assert!((down.depth(Point3::new(0.0, 0.0, 2.0)) - 2.0).abs() < 1e-15);
    }

    /// Two traces meet where they cross, nearest the vertex, on the circle where one is: two
    /// lines at (1, 2); a line through a circle at its nearer crossing; a line tangent to a
    /// circle at the tangent point, though the vertex given stands off it; two circles at
    /// their nearer crossing; and nothing where the meeting is out of reach.
    #[test]
    fn traces_meet_where_they_cross_or_touch() {
        let line = |at: [f64; 2], n: [f64; 2]| Trace::Line {
            at: Point2::new(at[0], at[1]),
            normal: Vec2::new(n[0], n[1]),
        };
        let circle = |c: [f64; 2], r: f64| Trace::Circle {
            centre: Point2::new(c[0], c[1]),
            radius: r,
        };
        let p = |x: f64, y: f64| Point2::new(x, y);
        let q = line([1.0, 0.0], [1.0, 0.0]).meet(&line([0.0, 2.0], [0.0, 1.0]), p(1.0, 2.0), 1e-6);
        assert!(q.unwrap().distance(p(1.0, 2.0)) < 1e-15);
        // x = 3 through the circle of radius 5 about the origin: (3, 4) and (3, -4)
        let q = line([3.0, 0.0], [1.0, 0.0]).meet(&circle([0.0, 0.0], 5.0), p(3.0, 4.0), 1e-6);
        assert!(q.unwrap().distance(p(3.0, 4.0)) < 1e-14);
        // y = 5 on the same circle: tangent at (0, 5), the vertex 1e-7 off
        let q = circle([0.0, 0.0], 5.0).meet(&line([0.0, 5.0], [0.0, 1.0]), p(1e-7, 5.0), 1e-6);
        let q = q.unwrap();
        assert!(q.distance(p(0.0, 5.0)) < 1e-12 && (q.distance(p(0.0, 0.0)) - 5.0).abs() < 1e-15);
        // circles of radius 5 about (0, 0) and (6, 0): (3, ±4)
        let q = circle([0.0, 0.0], 5.0).meet(&circle([6.0, 0.0], 5.0), p(3.0, -4.0), 1e-6);
        assert!(q.unwrap().distance(p(3.0, -4.0)) < 1e-14);
        assert!(
            line([3.0, 0.0], [1.0, 0.0])
                .meet(&circle([0.0, 0.0], 5.0), p(3.0, 3.0), 1e-6)
                .is_none()
        );
    }

    fn less(part: &Brep, tool: &Brep) -> Brep {
        with_cx(|cx| {
            scx_boolean::boolean(part, tool, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
        })
    }
    fn with_cx<T>(f: impl FnOnce(&mut scx_brep::op::Cx<'_>) -> T) -> T {
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        let doc = scx_brep::Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }
    /// The block 100 by 60 by 20 less `tool`.
    fn pocketed(tool: &Brep) -> Brep {
        less(&block_tool(O, [100.0, 60.0, 20.0]), tool)
    }

    /// The plane face of `body` at height `z` facing up or down.
    fn floor_at(body: &Brep, z: f64) -> FaceId {
        body.faces()
            .find(|f| match f.surface() {
                Surface::Plane(p) => {
                    (p.frame().origin().z - z).abs() < 1e-9
                        && Vec3::from(p.frame().z()).cross(Vec3::Z).length() < 1e-12
                }
                _ => false,
            })
            .unwrap()
            .id()
    }

    fn profile_of(body: &Brep, floor: FaceId) -> Region {
        let frame = frame_square_to(Point3::new(0.0, 0.0, 10.0), Vec3::Z).unwrap();
        floor_profile(body, floor, &frame, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap()
    }

    /// A rectangular pocket 60 by 40, 10 deep, in a block 100 by 60 by 20: the floor's
    /// profile seen down its walls is the 60 by 40 rectangle, area 2400, one loop.
    #[test]
    fn a_rectangular_pocket_s_floor_profile_is_its_rectangle() {
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(20.0, 10.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let tool = scx_testkit::bodies::made::block(
            &at,
            [mm(60.0), mm(40.0), mm(20.0)],
            &scx_brep::Document::default(),
        )
        .unwrap()
        .body;
        let body = pocketed(&tool);
        let region = profile_of(&body, floor_at(&body, 10.0));
        assert!(region.holes().is_empty());
        assert_eq!(region.outer().segments().len(), 4);
        assert!((region.area() - 2400.0).abs() < 1e-9, "{}", region.area());
    }

    /// A round pocket of radius 15, 10 deep: the floor's profile is the whole circle of its
    /// wall, area 225 pi.
    #[test]
    fn a_round_pocket_s_floor_profile_is_its_wall_s_circle() {
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(50.0, 30.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let tool = scx_testkit::bodies::made::cylinder(
            &at,
            mm(15.0),
            mm(20.0),
            &scx_brep::Document::default(),
        )
        .unwrap()
        .body;
        let body = pocketed(&tool);
        let region = profile_of(&body, floor_at(&body, 10.0));
        let want = 225.0 * std::f64::consts::PI;
        assert!(
            (region.area() - want).abs() < 1e-9,
            "{} against {want}",
            region.area()
        );
    }

    /// Seen along x, the pocket's floor has no profile: its end walls (normals along x) do
    /// not hold that direction, and one of them is named.
    #[test]
    fn a_floor_whose_walls_do_not_hold_the_direction_has_no_profile() {
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(20.0, 10.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let tool = scx_testkit::bodies::made::block(
            &at,
            [mm(60.0), mm(40.0), mm(20.0)],
            &scx_brep::Document::default(),
        )
        .unwrap()
        .body;
        let body = pocketed(&tool);
        let frame = frame_square_to(Point3::new(0.0, 0.0, 10.0), Vec3::X).unwrap();
        let got = floor_profile(
            &body,
            floor_at(&body, 10.0),
            &frame,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let Err(FillPastRimError::Unplanned(Unplanned::NotRuled { face })) = got else {
            panic!("{got:?}");
        };
        let Surface::Plane(end) = body.face(face).unwrap().surface() else {
            panic!("{face:?} is no plane");
        };
        assert!(Vec3::from(end.frame().z()).cross(Vec3::X).length() < 1e-12);
    }

    fn block_tool(at: Point3, size: [f64; 3]) -> Brep {
        let mm = Length::from_mm;
        let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        scx_testkit::bodies::made::block(&at, size.map(mm), &scx_brep::Document::default())
            .unwrap()
            .body
    }
    fn floor_edges(body: &Brep, floor: FaceId) -> Vec<EdgeId> {
        edges_of(body, floor)
    }
    fn query(body: &Brep, edges: &[EdgeId], reach: f64) -> Result<FillPastRim, FillPastRimError> {
        fill_past_rim(
            body,
            edges,
            Length::from_mm(reach),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }
    /// The plane bound's frame origin height and outward normal.
    fn prism_at(b: &RimBound) -> (f64, Vec3) {
        match *b {
            RimBound::Prism { frame, .. } => (frame.origin().z, frame.z().into()),
            RimBound::Cylinder { .. } => panic!("a cylinder bound: {b:?}"),
        }
    }

    /// The app's pocket chamfer wider than the pocket is deep (the pin's ops
    /// `fill_past_rim_ordered` on a pocket floor): the floor's four edges plan with the four
    /// walls, the top face across their rims, the walls' direction straight up, the column the
    /// floor's rectangle, the top's material below z 20 and the floor's below z 10.
    #[test]
    fn a_pocket_floor_chamfer_fills_past_the_top() {
        let body = pocketed(&block_tool(
            Point3::new(20.0, 10.0, 10.0),
            [60.0, 40.0, 20.0],
        ));
        let floor = floor_at(&body, 10.0);
        let top = floor_at(&body, 20.0);
        let edges = floor_edges(&body, floor);
        assert_eq!(edges.len(), 4);
        let plan = query(&body, &edges, 15.0).unwrap();
        assert_eq!(plan.floor, floor);
        assert_eq!(plan.walls.len(), 4);
        assert_eq!(plan.outside, vec![top]);
        assert!(
            (plan.direction - Vec3::Z).length() < 1e-12,
            "{:?}",
            plan.direction
        );
        assert!((plan.profile.area() - 2400.0).abs() < 1e-9);
        assert!(plan.ends.is_empty());
        let (h, n) = prism_at(&plan.inside);
        assert!(
            (h - 20.0).abs() < 1e-9 && (n - Vec3::Z).length() < 1e-12,
            "{h} {n:?}"
        );
        let (h, n) = prism_at(&plan.below);
        assert!(
            (h - 10.0).abs() < 1e-9 && (n - Vec3::Z).length() < 1e-12,
            "{h} {n:?}"
        );
        // the column runs across the box: past the floor and past the top by the reach
        let base = plan.frame.origin().z;
        assert!(base + plan.levels[0] < 10.0 - 15.0 && base + plan.levels[1] > 20.0 + 15.0);
        for c in plan.bounds.corners() {
            assert!(c.z < 10.0 - 4.0 * 15.0 + 1e-9 || c.z > 10.0 + 4.0 * 15.0 - 1e-9);
        }
    }

    /// One floor edge of the pocket: its two faces both qualify as the floor, and only the
    /// floor plans (the wall as floor has the other wall across its rim, facing in).
    #[test]
    fn a_lone_floor_edge_plans_on_the_floor() {
        let body = pocketed(&block_tool(
            Point3::new(20.0, 10.0, 10.0),
            [60.0, 40.0, 20.0],
        ));
        let floor = floor_at(&body, 10.0);
        let edge = floor_edges(&body, floor)[0];
        let plan = query(&body, &[edge], 5.0).unwrap();
        assert_eq!(plan.floor, floor);
        assert_eq!(plan.walls.len(), 1);
        assert_eq!(plan.outside, vec![floor_at(&body, 20.0)]);
    }

    /// A round pocket's floor circle: one cylinder wall, its axis the direction, the column
    /// its circle.
    #[test]
    fn a_round_pocket_floor_chamfer_fills_past_the_top() {
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(50.0, 30.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let tool = scx_testkit::bodies::made::cylinder(
            &at,
            mm(15.0),
            mm(20.0),
            &scx_brep::Document::default(),
        )
        .unwrap()
        .body;
        let body = pocketed(&tool);
        let floor = floor_at(&body, 10.0);
        let plan = query(&body, &floor_edges(&body, floor), 12.0).unwrap();
        assert_eq!(plan.floor, floor);
        assert_eq!(plan.walls.len(), 1);
        assert!(plan.direction.dot(Vec3::Z) > 1.0 - 1e-12);
        let want = 225.0 * std::f64::consts::PI;
        assert!((plan.profile.area() - want).abs() < 1e-9);
        assert!((prism_at(&plan.inside).0 - 20.0).abs() < 1e-9);
    }

    /// A slot through the part: its floor meets the part's two end faces past the chain's
    /// ends, so the box is cut back to both; the profile is the floor's own rectangle, its
    /// ends on the end faces.
    #[test]
    fn a_through_slot_s_floor_plans_with_both_end_faces() {
        let body = pocketed(&block_tool(
            Point3::new(-10.0, 20.0, 10.0),
            [120.0, 20.0, 20.0],
        ));
        let floor = floor_at(&body, 10.0);
        let walls: Vec<EdgeId> = floor_edges(&body, floor)
            .into_iter()
            .filter(|&e| {
                body.edge(e)
                    .and_then(scx_brep::Edge::bounding_box)
                    .is_some_and(|b| b.max().x - b.min().x > 50.0)
            })
            .collect();
        assert_eq!(walls.len(), 2);
        let plan = query(&body, &walls, 15.0).unwrap();
        assert_eq!(plan.walls.len(), 2);
        assert_eq!(plan.ends.len(), 2);
        assert!(
            (plan.profile.area() - 2000.0).abs() < 1e-9,
            "{}",
            plan.profile.area()
        );
        for end in &plan.ends {
            let RimBound::Prism { frame, .. } = *end else {
                panic!("{end:?}");
            };
            let n: Vec3 = frame.z().into();
            assert!(n.dot(Vec3::X).abs() > 1.0 - 1e-12, "{n:?}");
        }
    }

    /// The pocket's top rim edges are convex: no plan, the edge named; no edges and a
    /// zero reach are refused.
    #[test]
    fn convex_edges_no_edges_and_no_reach_are_refused() {
        let body = pocketed(&block_tool(
            Point3::new(20.0, 10.0, 10.0),
            [60.0, 40.0, 20.0],
        ));
        let floor = floor_at(&body, 10.0);
        let top = floor_at(&body, 20.0);
        let rim = edges_of(&body, top)
            .into_iter()
            .find(|&e| {
                body.edge(e)
                    .and_then(scx_brep::Edge::bounding_box)
                    .is_some_and(|b| b.min().x > 10.0 && b.max().x < 90.0)
            })
            .unwrap();
        assert_eq!(
            query(&body, &[rim], 5.0),
            Err(FillPastRimError::Unplanned(Unplanned::NotConcave {
                edge: rim
            }))
        );
        assert_eq!(query(&body, &[], 5.0), Err(FillPastRimError::NoEdges));
        let edge = floor_edges(&body, floor)[0];
        assert_eq!(query(&body, &[edge], 0.0), Err(FillPastRimError::Reach));
    }

    /// The outline `points` (x, z) across y from `y[0]` to `y[1]`.
    fn along_y(points: &[[f64; 2]], y: [f64; 2]) -> Brep {
        let at = |k: usize| {
            let [x, z] = points[k % points.len()];
            Point2::new(x, z)
        };
        let ring = (0..points.len())
            .map(|k| Segment::line(at(k), at(k + 1)))
            .collect();
        ring_along_y(ring, y)
    }
    /// The outline `ring` in (x, z) across y from `y[0]` to `y[1]`.
    fn ring_along_y(ring: Vec<Segment>, y: [f64; 2]) -> Brep {
        let frame = Frame::new(Point3::new(0.0, y[1], 0.0), -Vec3::Y, Vec3::X).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(y[1] - y[0]));
        with_cx(|cx| {
            let region = Region::new(ring, Vec::new(), cx.doc.resolution()).unwrap();
            scx_make::extrude(&region, &frame, span, cx).unwrap().body
        })
    }
    /// A cone about the vertical at (50, 30) from z 10 up to 30, its radii there.
    fn cone_tool(radii: [f64; 2]) -> Brep {
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(50.0, 30.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        with_cx(|cx| {
            scx_make::cone(&at, radii.map(mm), mm(20.0), cx)
                .unwrap()
                .body
        })
    }
    /// The one face of `body` whose surface `is`.
    fn face_with(body: &Brep, is: impl Fn(&Surface) -> bool) -> FaceId {
        let found: Vec<FaceId> = (body.faces())
            .filter(|f| is(f.surface()))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(found.len(), 1);
        found[0]
    }
    /// The edges of `of` whose box `is` (its least and greatest corner), `n` of them.
    fn edges_where(
        body: &Brep,
        of: FaceId,
        n: usize,
        is: impl Fn(Point3, Point3) -> bool,
    ) -> Vec<EdgeId> {
        let found: Vec<EdgeId> = edges_of(body, of)
            .into_iter()
            .filter(|&e| {
                let b = body.edge(e).and_then(scx_brep::Edge::bounding_box).unwrap();
                is(b.min(), b.max())
            })
            .collect();
        assert_eq!(found.len(), n);
        found
    }
    fn unplanned(why: Unplanned) -> Result<FillPastRim, FillPastRimError> {
        Err(FillPastRimError::Unplanned(why))
    }

    /// The floor circle of a round pocket under a conical wall: the floor names the cone, the cone taken as
    /// the floor has no rim, and neither is the answer. No floor, whichever way the cone opens, and also
    /// where a tunnel parts the circle in two arcs that share both faces.
    #[test]
    fn edges_with_no_plan_on_either_of_two_faces_have_no_floor() {
        for radii in [[15.0, 17.0], [17.0, 15.0]] {
            let body = pocketed(&cone_tool(radii));
            let floor = floor_at(&body, 10.0);
            let edges = floor_edges(&body, floor);
            assert_eq!(edges.len(), 1);
            let cone = (body.edge(edges[0]).unwrap().fins())
                .map(|f| f.face)
                .find(|&f| f != floor)
                .unwrap();
            let on = |f: FaceId| {
                let (sizes, stop) = ([1e-7, 118.0], Stop::new());
                plan_with_floor(
                    &body,
                    &edges,
                    f,
                    5.0,
                    sizes,
                    &mut Budget::unlimited(),
                    &stop,
                )
            };
            assert_eq!(on(floor), unplanned(Unplanned::NotRuled { face: cone }));
            assert_eq!(on(cone), unplanned(Unplanned::NoRim));
            assert_eq!(query(&body, &edges, 5.0), unplanned(Unplanned::NoFloor));

            let tunnel = block_tool(Point3::new(-1.0, 25.0, 10.0), [102.0, 10.0, 5.0]);
            let body = less(&body, &tunnel);
            let arcs: Vec<EdgeId> = floor_edges(&body, floor_at(&body, 10.0))
                .into_iter()
                .filter(|&e| {
                    let mut faces = body.edge(e).unwrap().fins().map(|f| f.face);
                    faces.any(|f| matches!(body.face(f).unwrap().surface(), Surface::Cone(_)))
                })
                .collect();
            assert_eq!(arcs.len(), 2);
            assert_eq!(query(&body, &arcs, 5.0), unplanned(Unplanned::NoFloor));
        }
    }

    /// A budget that runs out or a stop is the answer, not a missing floor: both faces of the edge give no
    /// plan here.
    #[test]
    fn a_spent_budget_or_a_stop_is_no_missing_floor() {
        let body = pocketed(&cone_tool([15.0, 17.0]));
        let edges = floor_edges(&body, floor_at(&body, 10.0));
        let ask = |budget: &mut Budget, stop: &Stop| {
            fill_past_rim(&body, &edges, Length::from_mm(5.0), budget, stop)
        };
        let mut all = Budget::unlimited();
        let whole = ask(&mut all, &Stop::new());
        assert_eq!(whole, unplanned(Unplanned::NoFloor));
        let used = all.used();
        assert!(used > 0);
        assert_eq!(ask(&mut Budget::new(used), &Stop::new()), whole);
        for limit in [0, used / 2, used - 1] {
            let got = ask(&mut Budget::new(limit), &Stop::new());
            assert!(
                matches!(got, Err(FillPastRimError::Exhausted(_))),
                "{limit} of {used}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let got = ask(&mut Budget::unlimited(), &stop);
        assert_eq!(got, Err(FillPastRimError::Stopped));
    }

    /// A step along the whole part: its floor and its wall each hold the edge between them, and each gives
    /// a plan with the other as its wall.
    #[test]
    fn an_edge_that_plans_on_both_faces_has_no_floor() {
        let body = pocketed(&block_tool(
            Point3::new(50.0, -1.0, 10.0),
            [51.0, 62.0, 11.0],
        ));
        let edges = edges_where(&body, floor_at(&body, 10.0), 1, |_, hi| hi.x < 51.0);
        let (sizes, stop) = ([1e-7, 118.0], Stop::new());
        for f in body.edge(edges[0]).unwrap().fins().map(|f| f.face) {
            let plan = plan_with_floor(
                &body,
                &edges,
                f,
                5.0,
                sizes,
                &mut Budget::unlimited(),
                &stop,
            );
            assert_eq!(plan.unwrap().floor, f);
        }
        assert_eq!(query(&body, &edges, 5.0), unplanned(Unplanned::NoFloor));
    }

    /// Edges with no face in common: the floor's edge at one wall, and the upright one between two
    /// others.
    #[test]
    fn edges_that_share_no_face_have_no_floor() {
        let body = pocketed(&block_tool(
            Point3::new(20.0, 10.0, 10.0),
            [60.0, 40.0, 20.0],
        ));
        let floor = floor_at(&body, 10.0);
        let mut edges = edges_where(&body, floor, 1, |_, hi| hi.x < 21.0);
        let far = edges_where(&body, floor, 1, |lo, _| lo.x > 79.0)[0];
        let wall = (body.edge(far).unwrap().fins())
            .map(|f| f.face)
            .find(|&f| f != floor)
            .unwrap();
        edges.extend(edges_where(&body, wall, 1, |lo, hi| {
            lo.y > 49.0 && hi.z - lo.z > 5.0
        }));
        assert_eq!(query(&body, &edges, 5.0), unplanned(Unplanned::NoFloor));
    }

    /// The walls' rims lie on a stepped top: no one outside surface, a face of it named.
    #[test]
    fn a_pocket_under_a_stepped_top_names_a_face_across_the_rim() {
        let step = pocketed(&block_tool(
            Point3::new(-1.0, -1.0, 15.0),
            [51.0, 62.0, 10.0],
        ));
        let body = less(
            &step,
            &block_tool(Point3::new(20.0, 10.0, 8.0), [60.0, 40.0, 20.0]),
        );
        let edges = floor_edges(&body, floor_at(&body, 8.0));
        assert_eq!(edges.len(), 4);
        let got = query(&body, &edges, 15.0);
        let tops = [15.0, 20.0].map(|z| {
            unplanned(Unplanned::Rim {
                face: floor_at(&body, z),
            })
        });
        assert!(tops.contains(&got), "{got:?}");
    }

    /// A pocket partly of a cone and partly of a block: the conical wall is named.
    #[test]
    fn a_conical_wall_beside_the_floor_is_named() {
        let body = less(
            &pocketed(&cone_tool([15.0, 17.0])),
            &block_tool(Point3::new(50.0, 25.0, 10.0), [30.0, 10.0, 20.0]),
        );
        let edges = floor_edges(&body, floor_at(&body, 10.0));
        assert_eq!(edges.len(), 4);
        let face = face_with(&body, |s| matches!(s, Surface::Cone(_)));
        assert_eq!(
            query(&body, &edges, 5.0),
            unplanned(Unplanned::NotRuled { face })
        );
    }

    /// Two walls lean apart and two stand upright: no one direction lies in all four.
    #[test]
    fn walls_that_lean_apart_have_no_direction() {
        let body = pocketed(&along_y(
            &[[30.0, 10.0], [70.0, 10.0], [74.0, 30.0], [26.0, 30.0]],
            [10.0, 50.0],
        ));
        let edges = floor_edges(&body, floor_at(&body, 10.0));
        assert_eq!(edges.len(), 4);
        assert_eq!(query(&body, &edges, 5.0), unplanned(Unplanned::NoDirection));
    }

    /// A hollow inside the part under a steep gable: the way up leaves its end walls through no edge
    /// within 60 degrees.
    #[test]
    fn walls_that_run_up_to_a_point_have_no_rim() {
        let body = pocketed(&along_y(
            &[[46.0, 4.0], [54.0, 4.0], [50.0, 16.0]],
            [10.0, 50.0],
        ));
        let ends = edges_where(&body, floor_at(&body, 4.0), 2, |lo, hi| hi.y - lo.y < 1.0);
        assert_eq!(query(&body, &ends, 2.0), unplanned(Unplanned::NoRim));
    }

    /// A trough's floor is a cylinder with the material outside it.
    #[test]
    fn a_hollow_cylinder_is_no_floor() {
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(20.0, 30.0, 20.0), Vec3::X, Vec3::Z).unwrap();
        let body = pocketed(&with_cx(|cx| {
            scx_make::cylinder(&at, mm(8.0), mm(60.0), cx).unwrap().body
        }));
        let trough = face_with(&body, |s| matches!(s, Surface::Cylinder(_)));
        let ends = edges_where(&body, trough, 2, |lo, hi| hi.x - lo.x < 1.0);
        assert_eq!(query(&body, &ends, 5.0), unplanned(Unplanned::Floor));
    }

    /// A ramp from a pocket's bottom up to the top: its long edges end on the outside surface.
    #[test]
    fn an_edge_that_comes_up_to_the_top_is_not_below_it() {
        let body = pocketed(&along_y(
            &[[20.0, 10.0], [90.0, 22.0], [90.0, 30.0], [20.0, 30.0]],
            [20.0, 40.0],
        ));
        let ramp = face_with(&body, |s| match s {
            Surface::Plane(p) => (0.5..0.999).contains(&Vec3::from(p.frame().z()).z.abs()),
            _ => false,
        });
        let edges = edges_where(&body, ramp, 3, |lo, _| lo.z < 19.0);
        assert_eq!(query(&body, &edges, 5.0), unplanned(Unplanned::NotBelow));
    }

    /// Three upright walls asked, and the fourth, not asked, leans: it is named. One edge of the three alone
    /// has two faces to be the floor, and neither serves.
    #[test]
    fn a_leaning_wall_beside_the_floor_is_named() {
        let body = pocketed(&along_y(
            &[[30.0, 10.0], [70.0, 10.0], [74.0, 30.0], [30.0, 30.0]],
            [10.0, 50.0],
        ));
        let edges = edges_where(&body, floor_at(&body, 10.0), 3, |lo, _| lo.x < 69.0);
        let face = face_with(&body, |s| match s {
            Surface::Plane(p) => (0.1..0.9).contains(&Vec3::from(p.frame().z()).z.abs()),
            _ => false,
        });
        assert_eq!(
            query(&body, &edges, 5.0),
            unplanned(Unplanned::NotRuled { face })
        );
        for edge in edges {
            assert_eq!(query(&body, &[edge], 5.0), unplanned(Unplanned::NoFloor));
        }
    }

    /// Two upright walls asked, and both walls between them lean: one of the two is named.
    #[test]
    fn one_of_two_leaning_walls_beside_the_floor_is_named() {
        let body = pocketed(&along_y(
            &[[30.0, 10.0], [70.0, 10.0], [74.0, 30.0], [26.0, 30.0]],
            [10.0, 50.0],
        ));
        let floor = floor_at(&body, 10.0);
        let edges = edges_where(&body, floor, 2, |lo, hi| hi.y - lo.y < 1.0);
        let Err(FillPastRimError::Unplanned(Unplanned::NotRuled { face })) =
            query(&body, &edges, 5.0)
        else {
            panic!("no face is named");
        };
        let Surface::Plane(wall) = body.face(face).unwrap().surface() else {
            panic!("{face:?} is no plane");
        };
        assert!((0.1..0.9).contains(&Vec3::from(wall.frame().z()).z.abs()));
    }

    /// The fourth wall, not asked, is a spline bowed outward: it is named. Reading it is paid for: a budget
    /// that runs out while the outline is read, or a stop, is the answer then.
    #[test]
    fn a_spline_wall_beside_the_floor_is_named_or_the_budget_runs_out() {
        let p = Point2::new;
        let ring = vec![
            Segment::line(p(30.0, 10.0), p(70.0, 10.0)),
            Segment::cubic(p(70.0, 10.0), p(73.0, 16.0), p(73.0, 24.0), p(70.0, 30.0)),
            Segment::line(p(70.0, 30.0), p(30.0, 30.0)),
            Segment::line(p(30.0, 30.0), p(30.0, 10.0)),
        ];
        let body = pocketed(&ring_along_y(ring, [10.0, 50.0]));
        let floor = floor_at(&body, 10.0);
        let edges = edges_where(&body, floor, 3, |lo, _| lo.x < 69.0);
        let face = face_with(&body, |s| !matches!(s, Surface::Plane(_)));
        let named = Unplanned::NotRuled { face };
        assert_eq!(query(&body, &edges, 5.0), unplanned(named));

        let frame = frame_square_to(Point3::new(0.0, 0.0, 10.0), Vec3::Z).unwrap();
        let read =
            |budget: &mut Budget, stop: &Stop| floor_profile(&body, floor, &frame, budget, stop);
        let mut all = Budget::unlimited();
        let whole = read(&mut all, &Stop::new());
        assert_eq!(whole, Err(named.into()));
        let used = all.used();
        assert!(used > 0);
        assert_eq!(read(&mut Budget::new(used), &Stop::new()), whole);
        for limit in [0, used - 1] {
            let got = read(&mut Budget::new(limit), &Stop::new());
            assert!(
                matches!(got, Err(FillPastRimError::Exhausted(_))),
                "{limit} of {used}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(
            read(&mut Budget::unlimited(), &stop),
            Err(FillPastRimError::Stopped)
        );
    }

    /// The walls asked are upright, and a cone or a sphere beside the floor is not asked: it is named, on
    /// the floor's outer loop (a pocket partly of a cone) and on an inner one (a conical boss or a dome
    /// standing in the pocket).
    #[test]
    fn a_round_face_beside_the_floor_is_named_where_it_is_not_asked() {
        let partly = less(
            &pocketed(&cone_tool([15.0, 17.0])),
            &block_tool(Point3::new(50.0, 25.0, 10.0), [30.0, 10.0, 20.0]),
        );
        let pocket = block_tool(Point3::new(20.0, 10.0, 10.0), [60.0, 40.0, 20.0]);
        let around = pocketed(&less(&pocket, &cone_tool([12.0, 10.0])));
        let at = Frame::new(Point3::new(50.0, 30.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let ball = scx_testkit::bodies::made::sphere(
            &at,
            Length::from_mm(8.0),
            &scx_brep::Document::default(),
        )
        .unwrap()
        .body;
        let domed = pocketed(&less(&pocket, &ball));
        for (body, loops, walls) in [(partly, 1, 3), (around, 2, 4), (domed, 2, 4)] {
            let floor = floor_at(&body, 10.0);
            assert_eq!(body.face(floor).unwrap().loops().count(), loops);
            let face = face_with(&body, |s| {
                matches!(s, Surface::Cone(_) | Surface::Sphere(_))
            });
            let round = edges_of(&body, face);
            let mut edges = floor_edges(&body, floor);
            edges.retain(|e| !round.contains(e));
            assert_eq!(edges.len(), walls);
            assert_eq!(
                query(&body, &edges, 5.0),
                unplanned(Unplanned::NotRuled { face })
            );
        }
    }

    /// A half round bar along a wall, taken for the floor: every face beside it holds the way up, and seen
    /// along that its upper and lower edges are one line. No face is to blame, and the outline is no region.
    /// The edge asked alone has two faces to be the floor, and neither serves.
    #[test]
    fn a_floor_seen_as_a_line_has_no_outline() {
        let p = Point2::new;
        let ring = vec![
            Segment::line(p(0.0, 0.0), p(50.0, 0.0)),
            Segment::line(p(50.0, 0.0), p(50.0, 15.0)),
            Segment::arc(p(50.0, 20.0), p(50.0, 15.0), p(50.0, 25.0), Sense::Forward),
            Segment::line(p(50.0, 25.0), p(50.0, 40.0)),
            Segment::line(p(50.0, 40.0), p(0.0, 40.0)),
            Segment::line(p(0.0, 40.0), p(0.0, 0.0)),
        ];
        let body = ring_along_y(ring, [0.0, 60.0]);
        let bar = face_with(&body, |s| matches!(s, Surface::Cylinder(_)));
        let edges = edges_where(&body, bar, 1, |lo, _| lo.z > 24.0);
        let got = plan_with_floor(
            &body,
            &edges,
            bar,
            5.0,
            [1e-7, 90.0],
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(got, unplanned(Unplanned::Profile));
        assert_eq!(query(&body, &edges, 5.0), unplanned(Unplanned::NoFloor));
    }

    /// One outside surface: a plane or a cylinder of the same kind in the same place, the material on the
    /// same side.
    #[test]
    fn an_outside_surface_is_the_same_only_in_place_and_side() {
        let plane = |z: f64, normal: Vec3| Outside::Plane {
            origin: Point3::new(3.0, z, z),
            normal,
        };
        let tube = |x: f64, axis: Vec3, radius: f64| Outside::Cylinder {
            origin: Point3::new(x, 0.0, 7.0 * x),
            axis,
            radius,
        };
        let (tol, top) = (1e-6, plane(20.0, Vec3::Z));
        assert!(top.same(&top, tol) && top.same(&plane(20.0 + 0.5e-6, Vec3::Z), tol));
        assert!(!top.same(&plane(25.0, Vec3::Z), tol));
        assert!(!top.same(&plane(20.0 + 2e-6, Vec3::Z), tol));
        assert!(!top.same(&plane(20.0, -Vec3::Z), tol));
        let round = tube(0.0, Vec3::Z, 10.0);
        assert!(round.same(&tube(0.0, -Vec3::Z, 10.0), tol));
        assert!(round.same(&tube(0.0, Vec3::Z, 10.0 + 0.5e-6), tol));
        assert!(!round.same(&tube(0.0, Vec3::Z, 10.0 + 2e-6), tol));
        assert!(round.same(&tube(0.5e-6, Vec3::Z, 10.0), tol));
        assert!(!round.same(&tube(2e-6, Vec3::Z, 10.0), tol));
        assert!(!round.same(&tube(0.0, Vec3::X, 10.0), tol));
        assert!(!top.same(&round, tol) && !round.same(&top, tol));
        // along its axis a cylinder is the same anywhere
        let along = Outside::Cylinder {
            origin: Point3::new(0.0, 0.0, 40.0),
            axis: Vec3::Z,
            radius: 10.0,
        };
        assert!(round.same(&along, tol));
    }
}
