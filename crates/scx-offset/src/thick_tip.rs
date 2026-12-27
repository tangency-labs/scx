// Written for solidcorex. Apache-2.0.
//! A cone's tip on the rim of a thickened sheet (the pin's `side_walls_at_cone_tips`, #37421,
//! solidcraft#36969, row `PF9352`): a part turn of a cone that reaches its apex, alone or as the
//! round corner of a strip between flats.
//!
//! The tip is one point with a fan of normals, one for each ruling of the face. Moved along them
//! it is an arc about the cone's axis, the end of the moved cone's face, and the solid closes
//! there on one more wall: the cone ruled from the arc to the tip. The two walls of the rim edges
//! beside the tip each end at their own end of the arc.
//!
//! Only the way that takes the moved cone's apex away from the face. The other way the rulings
//! cross: the sheet is refused by the tip, or by the fold of the face's own offset
//! ([`crate::Part::Apex`]). Grown both ways one of the layers is moved so, and it is refused.
//!
//! A cone turned the whole way round has no rim at its tip and is not read here
//! (`crate::thick_section`).

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, Vertex, VertexId};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Surface};

/// The tip of a part turn of a cone, on the sheet's rim.
#[derive(Debug, Clone)]
pub(crate) struct Tip {
    /// The cone's face.
    pub(crate) face: FaceId,
    /// Its collapsed edge there.
    pub(crate) edge: EdgeId,
    /// The tip.
    pub(crate) point: Point3,
    /// The cone's axis, from the tip into the face.
    axis: Vec3,
    /// The face's natural normals along its first and last ruling, as the collapsed edge runs.
    pub(crate) ups: [Vec3; 2],
    /// Which way the first normal turns as the collapsed edge runs: a unit vector.
    along: Vec3,
    /// How far it turns, radians, less than a whole turn.
    turn: f64,
    /// Which ruling each other edge at the tip has its normal from.
    pub(crate) sides: BTreeMap<EdgeId, usize>,
}

/// The cone `s` is where `p` is its tip.
pub(crate) fn cone_to(s: &Surface, p: Point3, zone: f64) -> Option<&Cone> {
    match s {
        Surface::Cone(c) if (c.pole().point - p).length() <= zone => Some(c),
        _ => None,
    }
}

/// Whether `p` is the tip of the cone `s`, where it has no normal.
pub(crate) fn at_tip(s: &Surface, p: Point3, zone: f64) -> bool {
    cone_to(s, p, zone).is_some()
}

/// How far `p`, whose nearest point of a sheet is the cone's tip, is along the natural normal of
/// the ruling it is least along, negative against it; 0 where it is along one ruling's normal and
/// against another's, and so on no one side of the tip.
pub(crate) fn side(cone: &Cone, p: Point3) -> Option<f64> {
    let (pole, axis) = (cone.pole(), cone.frame().z().as_vec());
    let tip = pole.point;
    // any point of the cone past its tip: every ruling's normal leans alike
    let on = pole.v + cone.half_angle().signum();
    let n = cone.normal(Point2::new(0.0, on))?.as_vec();
    let across = |w: Vec3| (w - axis * w.dot(axis)).length();
    let along = (p - tip).dot(axis) * n.dot(axis);
    let least = along.abs() - across(p - tip) * across(n);
    Some(if least > 0.0 {
        least.copysign(along)
    } else {
        0.0
    })
}

/// Whether the edge `e` runs straight to a cone's tip between two flat or conical faces: along a
/// ruling of each, on which its normal is one direction.
pub(crate) fn still(body: &Brep, e: scx_brep::Edge<'_>, zone: f64) -> bool {
    let faces: Vec<&Surface> = e
        .fins()
        .filter_map(|f| Some(body.face(f.face)?.surface()))
        .collect();
    let straight = matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    );
    straight
        && faces
            .iter()
            .all(|s| matches!(s, Surface::Plane(_) | Surface::Cone(_)))
        && [e.start(), e.end()]
            .iter()
            .any(|v| faces.iter().any(|s| at_tip(s, v.point(), zone)))
}

/// The cone faces that come to a point at `v`, each with its collapsed edge there.
fn collapsed_at(body: &Brep, v: Vertex<'_>) -> Vec<(FaceId, EdgeId)> {
    let zone = body.resolution().zone().mm();
    v.edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .flat_map(|e| e.fins().map(move |f| (f.face, e.id())))
        .filter(|(f, _)| {
            body.face(*f)
                .is_some_and(|f| at_tip(f.surface(), v.point(), zone))
        })
        .collect()
}

/// The first point a cone of `body` comes to with no rim there: a whole turn's.
pub(crate) fn lone(body: &Brep) -> Option<VertexId> {
    body.vertices()
        .find(|&v| {
            !collapsed_at(body, v).is_empty()
                && v.edges()
                    .all(|e| matches!(e.shape(), EdgeShape::Collapsed) || e.fins().len() > 1)
        })
        .map(Vertex::id)
}

/// The tip at `v`, its [`Tip::sides`] still to be read; `None` where no cone comes to a point
/// there, and [`Err`] where one does that this does not read: more than one, a tip off the rim,
/// or a whole turn slit along one ruling.
pub(crate) fn tip_at(body: &Brep, v: Vertex<'_>) -> Result<Option<Tip>, VertexId> {
    let found = collapsed_at(body, v);
    let &[(face, edge)] = found.as_slice() else {
        return if found.is_empty() {
            Ok(None)
        } else {
            Err(v.id())
        };
    };
    read(body, v, face, edge).map(Some).ok_or_else(|| v.id())
}

fn read(body: &Brep, v: Vertex<'_>, face: FaceId, edge: EdgeId) -> Option<Tip> {
    if !v.edges().any(|e| e.fins().len() == 1 && e.id() != edge) {
        return None;
    }
    let f = body.face(face)?;
    let Surface::Cone(cone) = f.surface() else {
        return None;
    };
    let (from, to) = f.uses().find_map(|u| match u.geom() {
        UseGeom::Pcurve { curve, interval } if u.edge().id() == edge => {
            Some((curve.point(interval.min()).x, curve.point(interval.max()).x))
        }
        _ => None,
    })?;
    let over = f.uv_extent()?;
    let mid = 0.5 * (over.y_min() + over.y_max());
    let at = |u: f64| Some(cone.normal(Point2::new(u, mid))?.as_vec());
    let point = cone.pole().point;
    let into = cone.frame().z().as_vec();
    let axis = if (cone.point(Point2::new(from, mid)) - point).dot(into) > 0.0 {
        into
    } else {
        -into
    };
    let ups = [at(from)?, at(to)?];
    // `u` runs a quarter of its span to a quarter turn but is no angle between: the angle is read
    // off the normals, to the turn nearest the span.
    let near = (to - from) * core::f64::consts::TAU;
    let part = atan2(ups[0].cross(ups[1]).dot(axis), {
        let [a, b] = ups.map(|n| n - axis * n.dot(axis));
        a.dot(b)
    });
    let part = if (cone.point(Point2::new(from + 0.25, mid)) - point)
        .cross(cone.point(Point2::new(from + 0.5, mid)) - point)
        .dot(axis)
        < 0.0
    {
        -part
    } else {
        part
    };
    let turn = part + ((near - part) / core::f64::consts::TAU).round() * core::f64::consts::TAU;
    if turn == 0.0 || turn.abs() >= core::f64::consts::TAU * (1.0 - f64::EPSILON.sqrt()) {
        return None;
    }
    // `S_u` along the first ruling: the axis' turn carries the ruling's foot that way.
    let quarter =
        cone.point(Point2::new(from + 0.25, mid)) - cone.point(Point2::new(from - 0.25, mid));
    let along = (quarter * turn.signum()).normalized()?.as_vec();
    Some(Tip {
        face,
        edge,
        point,
        axis,
        ups,
        along,
        turn: turn.abs(),
        sides: BTreeMap::new(),
    })
}

/// A tip moved: the arc its normals sweep out, and the wall from it to the tip.
#[derive(Debug, Clone)]
pub(crate) struct Moved {
    /// The arc's ends, as the collapsed edge runs.
    pub(crate) ends: [Point3; 2],
    /// The arc.
    pub(crate) arc: EdgeShape,
    /// The cone ruled from the arc to the tip, its front towards its own axis's outside: into the
    /// solid.
    pub(crate) wall: Surface,
    /// Whether the arc runs the way the wall's `u` does.
    pub(crate) forward: bool,
}

impl Tip {
    /// The tip moved by `h` along the face's natural normals, or `None` where that takes the
    /// moved cone's apex into the face.
    pub(crate) fn moved(&self, h: f64) -> Option<Moved> {
        let ends = self.ups.map(|n| self.point + n * h);
        let first = ends[0] - self.point;
        let up = first.dot(self.axis);
        if up >= 0.0 {
            return None;
        }
        let centre = self.point + self.axis * up;
        let out = ends[0] - centre;
        let radius = out.length();
        let about = out.cross(self.along);
        let circle = Circle::new(
            Frame::new(centre, about, out)?,
            Length::from_mm(radius),
            Sense::Forward,
        )
        .ok()?;
        let wall = Cone::new(
            Frame::new(self.point, -self.axis, out)?,
            Length::from_mm(0.0),
            atan2(radius, -up),
            Sense::Forward,
        )
        .ok()?;
        Some(Moved {
            ends,
            arc: EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval: Extent1d::new(0.0, self.turn)?,
            },
            wall: Surface::Cone(wall),
            forward: about.dot(self.axis) < 0.0,
        })
    }
}
