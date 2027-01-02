// Written for solidcorex. Apache-2.0.
//! An edge of a cylinder against a round standing off it except along its outer
//! circle (#2064). Work on the circle, as on a stated rail, before asking the
//! face's net. A small radial error of a fitted mouth against a tangent face
//! moves a root by the square root of the error. Near the end of a dimple
//! even the two sides of the crossing can then be lost.

use core::f64::consts::TAU;

use scx_brep::{Edge, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::Clamp;
use scx_num::extent1d::Extent1d;
use scx_num::tol::rounding_of_copies;
use scx_surface::{Contact as Hit, CurveSurfaceHit, Surface, TorusPart, intersect_curve};

use super::{Contact, Member, On, spindle_torus};
use crate::error::BooleanError;
use crate::geom::{Operands, Side, edge_foot, recorded};
use crate::given::of_edge_face;

/// The cylinder, the apple and a circular edge of the apple at its widest
/// parallel. In a meridian, (rho - R)^2 + h^2 = r^2 at rho = R + r gives
/// only h = 0. Check the actual rail, too: the round may have been trimmed.
fn pair(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    f: FaceId,
) -> Option<(Edge<'_>, Edge<'_>, &Surface)> {
    let own = ops.of(side);
    let ed = own.edge(e)?;
    let face = ops.of(side.other()).face(f)?;
    if !matches!(face.surface(), Surface::Procedural(_)) {
        return None;
    }
    if !matches!(
        ed.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_) | Curve::Nurbs(_),
            ..
        }
    ) {
        return None;
    }
    let [a, b] = own.edge_face_pair(e)?;
    let (a, b) = (own.face(a)?.surface(), own.face(b)?.surface());
    let ((Surface::Cylinder(wall), other) | (other, Surface::Cylinder(wall))) = (a, b) else {
        return None;
    };
    let torus = spindle_torus(face.surface(), &face.uv_box()?)?;
    let r = wall.radius().mm();
    let z = wall.frame().z().as_vec();
    let eps = rounding_of_copies(ops.size() + r).mm();
    if torus.part != TorusPart::Apple
        || torus.within > own.resolution().zone().mm()
        || (torus.major + torus.minor - r).abs() > eps
        || torus.axis.cross(z).length() * r > eps
        || (torus.origin - wall.frame().origin()).cross(z).length() > eps
    {
        return None;
    }
    let rail = face.uses().map(scx_brep::Use::edge).find(|edge| {
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = edge.shape()
        else {
            return false;
        };
        (c.radius().mm() - r).abs() <= eps
            && c.frame().z().as_vec().cross(z).length() * r <= eps
            && c.frame().origin().distance(torus.origin) <= eps
    })?;
    Some((ed, rail, other))
}

/// All meetings where the rail places every one on both trimmed edges.
/// Otherwise leave the whole pair to the ordinary edge-face test.
pub(super) fn meet(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Contact>>, BooleanError> {
    let Some((ed, rail, other)) = pair(ops, side, e, f) else {
        return Ok(None);
    };
    stop.check()?;
    budget.charge(1)?;
    let EdgeShape::Curve {
        curve: rc,
        interval: ri,
    } = rail.shape()
    else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(None);
    };
    let reach = ops.coincidence(recorded(ed.accuracy()), recorded(rail.accuracy()));
    let at_end = |edge: Edge<'_>, point| {
        [edge.start(), edge.end()]
            .iter()
            .any(|v| v.point().distance(point) <= reach)
    };
    // A straight ruling (in particular the drum's seam) has just one
    // possible height. At a rail end the vertex-edge test owns the meeting.
    if let (Curve::Line(line), Curve::Circle(c)) = (curve, rc) {
        let z = c.frame().z().as_vec();
        let dir = line.direction();
        let eps = rounding_of_copies(ops.size()).mm();
        if dir.cross(z).length() * interval.length() > eps || dir.dot(z) == 0.0 {
            return Ok(None);
        }
        let t = (c.frame().origin() - line.point(0.0)).dot(z) / dir.dot(z);
        if !interval.contains_value(t, 0.0) {
            return Ok(None);
        }
        let p = line.point(t);
        if [rail.start(), rail.end()]
            .iter()
            .any(|v| v.point().distance(p) <= eps)
        {
            return Ok(Some(Vec::new()));
        }
        let Some(q) = edge_foot(rail, side.other(), p, reach, budget, stop)? else {
            return Ok(None);
        };
        if q.distance > eps {
            return Ok(None);
        }
        if at_end(rail, p) || at_end(ed, p) {
            return Ok(Some(Vec::new()));
        }
        return Ok(Some(vec![Contact::of(
            side,
            Member {
                on: On::Edge { edge: e, t },
                point: p,
            },
            Member {
                on: On::Edge {
                    edge: rail.id(),
                    t: q.t,
                },
                point: q.point,
            },
            reach,
            false,
        )]));
    }
    // A dimple's mouth is on both the cylinder and the ball. Intersect
    // the whole parallel with the ball first. Keep both crossings or
    // neither: a cut through a trim end needs the ordinary boundary tests.
    if !matches!((curve, other), (Curve::Nurbs(_), Surface::Sphere(_))) {
        return Ok(None);
    }
    let Some(full) = Extent1d::new(ri.min(), ri.min() + TAU) else {
        return Ok(None);
    };
    let whole = other.domain().working(Clamp::Sample, Clamp::Sample);
    let hits = intersect_curve(rc, &full, other, &whole, ops.a.resolution(), budget, stop)
        .map_err(|x| of_edge_face(x, side, e, curve, f))?;
    let [
        CurveSurfaceHit::Point { point: a, .. },
        CurveSurfaceHit::Point { point: b, .. },
    ] = hits.as_slice()
    else {
        return Ok(None);
    };
    if a.distance(*b) <= reach {
        return Ok(None);
    }
    let mut met = Vec::with_capacity(2);
    for hit in hits {
        let CurveSurfaceHit::Point {
            t,
            point,
            contact: Hit::Crossing,
            ..
        } = hit
        else {
            return Ok(None);
        };
        if !ri.contains_value(t, 0.0) || at_end(rail, point) || at_end(ed, point) {
            return Ok(None);
        }
        let Some(q) = edge_foot(ed, side, point, reach, budget, stop)? else {
            return Ok(None);
        };
        if q.distance > reach {
            return Ok(None);
        }
        met.push(
            Contact::of(
                side,
                Member {
                    on: On::Edge { edge: e, t: q.t },
                    point: q.point,
                },
                Member {
                    on: On::Edge { edge: rail.id(), t },
                    point,
                },
                reach,
                false,
            )
            .placed_by(Some(side.other()))
            .owing(q.owed, side, e),
        );
    }
    Ok(Some(met))
}
