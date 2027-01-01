// Written for solidcorex. Apache-2.0.
//! Two convex extrusions on a common plane. Their rims run opposite ways.
//! In section each wall is a graph, turning towards its own material. Offsetting
//! outwards leaves it a graph turning the same way, so there are at most two
//! crossings. We need both, with room for material between the two balls.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Hull3d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::super::lid::Work;
use super::super::{LEAST_ZONES, material, radius, rounds_asked};
use super::{Asked, BetweenAsk, BetweenError, Filled, face_paid, paid, poles};
use BetweenError::{Definition, Wall};

mod join;

/// A whole wall of the extrusion. Its bottom and top rims run on the net's
/// own u, so the two edges can be parted at the very same parameters.
struct WallFace<'a> {
    face: Face<'a>,
    rim: NurbsCurve<3>,
    edges: [EdgeId; 2],
    ends: [FaceId; 2],
    v: [f64; 2],
    up: Vec3,
}

impl<'a> WallFace<'a> {
    fn read(
        body: &'a Brep,
        id: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, BetweenError> {
        let four = |f: &Face<'_>| f.loops().len() == 1 && f.loops().all(|l| l.uses().len() == 4);
        let Some(face) = body.face(id).filter(four) else {
            return Ok(None);
        };
        let Surface::Nurbs(net) = face.surface() else {
            return Ok(None);
        };
        if net.degree(ParamAxis::V) != 1
            || net.weights().is_some()
            || material(body, id).is_none_or(|(front, _)| front)
        {
            return Ok(None);
        }
        // the net for its axis, and the edges' curves
        face_paid(face, budget, stop)?;
        let Some(up) = net.extrusion_axis() else {
            return Ok(None);
        };
        // both rims cut from it, and compared with the edges
        paid(net.points().points().len(), budget, stop)?;
        Ok(Self::between(body, (id, face), net, up))
    }

    /// The wall between two planes square to `up`.
    fn between(
        body: &'a Brep,
        (id, face): (FaceId, Face<'a>),
        net: &NurbsSurface<3>,
        up: Vec3,
    ) -> Option<Self> {
        let over = net.domain();
        let v = [over.y_min(), over.y_max()];
        let rim = net.iso(ParamAxis::V, v[0]).ok()?;
        let top = net.iso(ParamAxis::V, v[1]).ok()?;
        let across = |curve: &NurbsCurve<3>, sense| {
            let e = face
                .uses()
                .find(|u| {
                    u.sense() == sense
                        && matches!(
                            u.edge().shape(),
                            EdgeShape::Curve { curve: Curve::Nurbs(c), interval }
                                if c.as_ref() == curve && *interval == curve.domain()
                        )
                })?
                .edge();
            if e.fins().len() != 2 {
                return None;
            }
            let [other] = e
                .fins()
                .filter(|fin| fin.face != id)
                .map(|fin| fin.face)
                .collect::<Vec<_>>()[..]
            else {
                return None;
            };
            let Surface::Plane(p) = body.face(other)?.surface() else {
                return None;
            };
            (up.cross(p.frame().z().into()).length() <= 32.0 * f64::EPSILON)
                .then_some((e.id(), other))
        };
        let (lo, floor) = across(&rim, Sense::Forward)?;
        let (hi, cap) = across(&top, Sense::Reversed)?;
        Some(Self {
            face,
            rim,
            edges: [lo, hi],
            ends: [floor, cap],
            v,
            up,
        })
    }

    fn at(&self, t: f64) -> Point3 {
        self.face
            .surface()
            .point(scx_num::vector2d::Point2::new(t, self.v[0]))
    }

    fn rise(&self) -> Vec3 {
        let t = self.rim.domain().min();
        self.face
            .surface()
            .point(scx_num::vector2d::Point2::new(t, self.v[1]))
            - self.at(t)
    }

    /// The control polygon advances along y and turns strictly left. Variation
    /// diminution gives the same convex graph on the curve. No knot is a crease.
    fn convex(
        &self,
        y: Vec3,
        margin: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BetweenError> {
        paid(self.rim.points().len(), budget, stop)?;
        let mut last: Option<Vec3> = None;
        for &[a, b] in self.rim.points().array_windows() {
            let d = Point3::from_array(b) - Point3::from_array(a);
            if d.dot(y) <= margin
                || last.is_some_and(|p| p.cross(d).dot(self.up) <= margin * p.length())
            {
                return Ok(false);
            }
            last = Some(d);
        }
        Ok(self.rim.c0_knots().is_empty() && self.rim.degree() >= 2)
    }

    /// Point of the offset and its derivative. With unit tangent T the
    /// outward normal is T cross up. Its derivative is parallel to T.
    fn offset(&self, u: f64, r: f64) -> Option<(Point3, Vec3)> {
        let [p, d, dd] = self.rim.derivs::<3>(u, Approach::Above).ok()?;
        let d = Vec3::from_array(d);
        let dd = Vec3::from_array(dd);
        let (speed, t) = d.length_and_unit()?;
        let t = t.as_vec();
        let n = t.cross(self.up);
        Some((
            Point3::from_array(p) + n * r,
            t * (speed - r * dd.dot(n) / speed),
        ))
    }
}

struct Round {
    centre: Point3,
    /// In order of the sides of the ask.
    u: [f64; 2],
    radius: f64,
}

fn contact(face: FaceId, cx: &Cx<'_>) -> BetweenError {
    BetweenError::Contact {
        face,
        limit: cx.doc.resolution().approx(),
    }
}

/// Newton on the offset crossing, seeded from opposite ends for the two
/// solutions. The residual only locates a candidate. The two actual edge
/// images on each contact are enclosed separately after trimming.
fn crossing(
    [a, b]: &[WallFace<'_>; 2],
    r: f64,
    seed: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Round, BetweenError> {
    let start = |w: &WallFace<'_>, t| {
        let span = w.rim.domain();
        span.min() + (span.max() - span.min()) * t
    };
    let (mut u, mut v) = (start(a, seed), start(b, 1.0 - seed));
    let up = a.up;
    for _ in 0..32 {
        cx.stop.check()?;
        budget.charge(2).map_err(BetweenError::Exhausted)?;
        let (p, d) = a.offset(u, r).ok_or_else(|| contact(a.face.id(), cx))?;
        let (q, e) = b.offset(v, r).ok_or_else(|| contact(b.face.id(), cx))?;
        let diff = q - p;
        if diff.length() <= cx.doc.resolution().approx().mm() * 1e-4 {
            return Ok(Round {
                centre: p + diff * 0.5,
                u: [u, v],
                radius: r,
            });
        }
        let det = d.cross(e).dot(up);
        let du = diff.cross(e).dot(up) / det;
        let dv = diff.cross(d).dot(up) / det;
        let advance = |w: &WallFace<'_>, t: f64, change: f64| {
            let domain = w.rim.domain();
            t + change.clamp((domain.min() - t) * 0.5, (domain.max() - t) * 0.5)
        };
        if !du.is_finite() || !dv.is_finite() {
            break;
        }
        u = advance(a, u, du);
        v = advance(b, v, dv);
    }
    Err(contact(a.face.id(), cx))
}

/// The distance between the two walls, where a chord square to both is found within them. Each
/// wall is convex towards the other, so it lies behind its tangent at the chord's end: the two
/// parallel tangents hold the walls apart by the chord's whole length.
fn across(
    [a, b]: &[WallFace<'_>; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<f64>, BetweenError> {
    let mid = |w: &WallFace<'_>| w.rim.domain().mid();
    let (mut u, mut v) = (mid(a), mid(b));
    for _ in 0..32 {
        cx.stop.check()?;
        budget.charge(2).map_err(BetweenError::Exhausted)?;
        let at = |w: &WallFace<'_>, t| w.rim.derivs::<3>(t, Approach::Above).ok();
        let (Some(p), Some(q)) = (at(a, u), at(b, v)) else {
            return Ok(None);
        };
        let ([p, d, dd], [q, e, ee]) = (p.map(Vec3::from_array), q.map(Vec3::from_array));
        let chord = q - p;
        // both vanish where the chord is square to the walls
        let (f, g) = (chord.dot(d), chord.dot(e));
        let long = chord.length();
        if f.abs() <= 1e-12 * long * d.length() && g.abs() <= 1e-12 * long * e.length() {
            return Ok(Some(long));
        }
        let (fu, fv) = (chord.dot(dd) - d.dot(d), e.dot(d));
        let (gu, gv) = (-d.dot(e), chord.dot(ee) + e.dot(e));
        let det = fu * gv - fv * gu;
        let within = |w: &WallFace<'_>, t: f64, change: f64| {
            let domain = w.rim.domain();
            t + change.clamp((domain.min() - t) * 0.5, (domain.max() - t) * 0.5)
        };
        let (du, dv) = ((fv * g - gv * f) / det, (gu * f - fu * g) / det);
        if !du.is_finite() || !dv.is_finite() {
            return Ok(None);
        }
        (u, v) = (within(a, u, du), within(b, v, dv));
    }
    Ok(None)
}

/// The portion added is inside the hull of the trimmed rims and the two
/// minor arcs. Each arc lies inside the triangle of its endpoints and the
/// intersection of their tangents. Refuse even a possible obstruction.
fn clear(
    body: &Brep,
    walls: &[WallFace<'_>; 2],
    rounds: &[Round; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), BetweenError> {
    let [a, b] = walls;
    let [front, back] = rounds;
    let [af, bf] = front.u;
    let [ab, bb] = back.u;
    let mut hull = Hull3d::EMPTY;
    let mut include = |p: Point3| {
        hull.add(p);
        hull.add(p + a.rise());
    };
    for (w, lo, hi) in [(a, ab, af), (b, bf, bb)] {
        let over = Extent1d::new(lo, hi).ok_or(BetweenError::NoBall)?;
        paid(w.rim.points().len(), budget, cx.stop)?;
        for &p in w
            .rim
            .trimmed(over)
            .map_err(|_| BetweenError::NoBall)?
            .points()
        {
            include(Point3::from_array(p));
        }
    }
    for round in rounds {
        let [u, v] = round.u;
        let bisector = (a.at(u) - round.centre) + (b.at(v) - round.centre);
        let factor = 2.0 * round.radius * round.radius / bisector.length_squared();
        if !factor.is_finite() {
            return Err(BetweenError::NoBall);
        }
        include(round.centre + bisector * factor);
    }
    let area = hull.finish().ok_or(Definition)?;
    let margin = body.resolution().zone().mm() * LEAST_ZONES;
    let mut work = Work {
        budget,
        stop: cx.stop,
    };
    let faces = work.faces(body)?;
    for face in faces.into_iter().filter_map(|f| body.face(f)) {
        paid(1, budget, cx.stop)?;
        if walls
            .iter()
            .any(|w| w.face.id() == face.id() || w.ends.contains(&face.id()))
        {
            continue;
        }
        face_paid(face, budget, cx.stop)?;
        if !face
            .bounding_box()
            .is_some_and(|other| area.are_disjoint(&other, margin))
        {
            return Err(BetweenError::InTheWay { face: face.id() });
        }
    }
    Ok(())
}

pub(super) fn fill(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    gap: &[Asked],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Filled, BetweenError> {
    let mut read = |s: &[FaceId]| {
        let &face = s.first().ok_or(BetweenError::NoFaces)?;
        if s.len() != 1 {
            return Err(Wall { face });
        }
        WallFace::read(body, face, budget, cx.stop)?.ok_or(Wall { face })
    };
    let [left, right] = sides;
    let walls = [read(left)?, read(right)?];
    let [a, b] = &walls;
    let (first, second) = (a.face.id(), b.face.id());
    if material(body, first) != material(body, second) {
        return Err(BetweenError::TwoSolids);
    }
    let zone = body.resolution().zone().mm();
    let margin = LEAST_ZONES * zone;
    let span = a.rim.domain();
    let y = (a.at(span.max()) - a.at(span.min()))
        .normalized()
        .ok_or(Wall { face: first })?
        .as_vec();
    let x = y.cross(a.up);
    let at = a.at(span.min());
    let along_x = |p: &[f64; 3]| (Point3::from_array(*p) - at).dot(x);
    for w in &walls {
        paid(w.rim.points().len(), budget, cx.stop)?;
    }
    let gap_width = b
        .rim
        .points()
        .iter()
        .map(along_x)
        .fold(f64::INFINITY, f64::min)
        - a.rim
            .points()
            .iter()
            .map(along_x)
            .fold(f64::NEG_INFINITY, f64::max);
    if a.ends[0] != b.ends[0]
        || a.ends[1] == b.ends[1]
        || a.face.record().sides != b.face.record().sides
        || a.rise().length() <= margin
        || (a.rise() - b.rise()).length() > zone * 0.01
        || !a.convex(y, margin, budget, cx.stop)?
        || !b.convex(-y, margin, budget, cx.stop)?
        || gap_width <= margin
    {
        return Err(Wall { face: second });
    }
    let [ask, _] = rounds_asked(
        zone,
        |_, _| Err(Wall { face: first }),
        gap,
        asks,
        budget,
        cx.stop,
    )?;
    let r = radius(asks, ask);
    // no centre is as far from both walls as a ball that does not reach across
    if let Some(gap) = across(&walls, budget, cx)?
        && 2.0 * r <= gap
    {
        return Err(BetweenError::TooSmall {
            ask,
            gap: Length::from_mm(gap),
            fits: None,
        });
    }
    let rounds = [
        crossing(&walls, r, 0.8, budget, cx)?,
        crossing(&walls, r, 0.2, budget, cx)?,
    ];
    let [front, back] = &rounds;
    if (front.centre - back.centre).dot(y) <= 2.0 * r + margin {
        return Err(BetweenError::RollsThrough {
            asks: [ask; 2],
            ask,
            fits: None,
        });
    }
    for (round, sign) in [(front, 1.0), (back, -1.0)] {
        for (wall, u) in walls.iter().zip(round.u) {
            if (round.centre - wall.at(u)).dot(y) * sign <= margin {
                return Err(BetweenError::NoBall);
            }
        }
    }
    clear(body, &walls, &rounds, budget, cx)?;
    join::close(body, &walls, &rounds, ask, budget, cx)
}
