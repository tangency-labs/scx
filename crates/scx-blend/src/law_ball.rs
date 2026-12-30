// Written for solidcorex. Apache-2.0.
//! Three rolling-ball law rounds at a convex corner whose end balls are one ball (row
//! `PF1244`, ruled 12-06: each round keeps the law as asked up to its trim).
//!
//! Between planes along a line a linear rolling-ball law makes the round a cone
//! ([`scx_surface::blend::law_cone`]): the union of its balls, each touching it along a
//! parallel. A constant radius is the law of slope 0 (a constant law is read as its radius,
//! `Size::law`), its round a cylinder; beside at least one law it joins the corner as such a
//! leg ([`Leg::law`] false), and three radii stay the constant-radius corner. At a corner of three such rounds the ball tangent to all three supports, of
//! radius `R` about `c = v + R w` (`w` from the supports' inward normals, `n_j . w = 1`),
//! is a ball of round `i` exactly where its law at the station of `c` along its edge,
//! `k_i R` from the vertex, is `R`. For linear laws that is one linear equation per round;
//! where all three hold at one `R` the three rounds share their end ball, each cone touches
//! its sphere along a parallel through the ball's feet on the round's two supports, and the
//! corner is that sphere, bounded by the three parallels' arcs: exact, and G1 to each cone
//! along the whole arc (a cone and the sphere it is tangent to share their normals along the
//! touch circle). [`corner_ball`] reads that ball from the asks and the edges before any
//! trace; [`solve`] trims each cone at its parallel and gives the sphere.
//!
//! The pin (`solidcore::blend::fillet_corner::p3::FilletCorner::create_corner_patch_default`)
//! holds each law at its vertex value while it finds the corner (`SmTemporaryRadiusChange`),
//! stretches the law over the trimmed span, and fills the corner with a bicubic Coons patch
//! (`BSplineSurface::create_corner_blend_on_faces`): scx keeps the asked law, so the rounds
//! and the corner differ from the pin's (`bug:variable-law-corner-stretched-law`). Corners
//! whose end balls are not one ball need that patch on the asked laws: not built here (they
//! stay refused as the vertex blend's, `SizeNotRadius`).

// `!(gap <= reach)` refuses a NaN gap too, as the ball corner's checks do
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_brep::{Brep, EdgeShape, VertexId};
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::corner::{At, CornerError, CornerFace, SidesFrom, arc, end_on, ends_at, face_at};
use crate::plan::{Bend, Corner, CornerKind, Plan};
use crate::{BlendAsk, BlendFace, Size};

/// The ball three law rounds at a corner end on: its centre and radius (mm).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct EndBall {
    pub(crate) centre: Point3,
    pub(crate) radius: f64,
}

/// One blended edge at the corner: its unit direction away from the vertex, its length, and
/// the asked radius at `s` from the vertex.
pub(crate) struct Leg {
    pub(crate) dir: Vec3,
    pub(crate) length: f64,
    /// The law's value at the vertex and its change per millimetre along the edge.
    pub(crate) at_vertex: f64,
    pub(crate) slope: f64,
    /// Whether the round is asked by a radius law; a constant radius is a law of slope `0`
    /// (its round a cylinder, the cone of that slope).
    pub(crate) law: bool,
    /// Whether the round's section is a Gⁿ one ([`Section::Smooth`]), of a constant radius
    /// only: its feet are the ball's, as a circle's, its section between them not an arc
    /// (row `PF2327`).
    pub(crate) smooth: bool,
}

/// The leg of `e` at `v` sized by a one-piece linear rolling-ball radius law of a circle
/// section, or by a constant radius (slope `0`: a constant law is read as its radius,
/// `Size::law`) of a circle or a Gⁿ section, the edge a line; `None` otherwise.
pub(crate) fn leg(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    e: scx_brep::EdgeId,
    v: VertexId,
) -> Option<Leg> {
    let ask = crate::corner::ask_of(plan, asks, e)?;
    let smooth = matches!(ask.section, Section::Smooth { .. });
    if !(ask.section == Section::Circle || smooth) || !crate::corner::plane_round(body, e) {
        return None;
    }
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let vertex = body.vertex(v)?.point();
    let (ta, tb) = (interval.min(), interval.max());
    let (pa, pb) = (curve.point(ta), curve.point(tb));
    let tol = body.resolution().approx().mm();
    let (va, vb) = (edge.start().id(), edge.end().id());
    let (near, far, t_near, t_far) = if (pa - vertex).length() <= tol {
        (pa, pb, ta, tb)
    } else if (pb - vertex).length() <= tol {
        (pb, pa, tb, ta)
    } else {
        return None;
    };
    let length = (far - near).length();
    let dir = (far - near).normalized()?.as_vec();
    let law = match &ask.size {
        Size::Law(law) => law,
        Size::Radius(r) => {
            return Some(Leg {
                dir,
                length,
                at_vertex: r.mm(),
                slope: 0.0,
                law: false,
                smooth,
            });
        }
        Size::Touches(_) | Size::ChordWidth(_) | Size::Chamfer(_) => return None,
    };
    if smooth
        || law.measure() != Measure::Radius
        || law.round() != LawRound::RollingBall
        || law.pieces() != 1
        || !crate::law_turn::analytic_round(ask)
    {
        return None;
    }
    let on = law.on(e, curve, [ta, tb], [va, vb]).ok()?;
    let at_vertex = on.at(t_near);
    let at_far = on.at(t_far);
    Some(Leg {
        dir,
        length,
        at_vertex,
        slope: (at_far - at_vertex) / length,
        law: true,
        smooth: false,
    })
}

/// The end ball of three linear rolling-ball law rounds at the convex corner `corner`
/// between planes (module docs): `None` unless every round is such a law or a constant
/// radius (at least one a law), the supports'
/// inward normals give one centre line, and every round's law at the station of one ball
/// tangent to the three supports is that ball's radius within the body's approximation
/// tolerance, the station inside the edge.
pub(crate) fn corner_ball(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<EndBall> {
    if corner.kind()
        != (CornerKind::Meet {
            bend: Some(Bend::Convex),
        })
        || !corner.others().is_empty()
    {
        return None;
    }
    let v = corner.vertex();
    let [a, b, c] = corner.blended() else {
        return None;
    };
    let legs = [*a, *b, *c].map(|e| leg(body, plan, asks, e, v));
    let [Some(la), Some(lb), Some(lc)] = legs else {
        return None;
    };
    let legs = [la, lb, lc];
    // three radii are the constant-radius corner's (the setback route); a Gⁿ section has
    // no ball to end on
    if !legs.iter().any(|l| l.law) || legs.iter().any(|l| l.smooth) {
        return None;
    }
    // the support through legs i and j, its inward normal toward the third leg
    let normal = |i: &Leg, j: &Leg, k: &Leg| -> Option<Vec3> {
        let n = i.dir.cross(j.dir).normalized()?.as_vec();
        let side = n.dot(k.dir);
        (side.abs() > 1e-9).then(|| if side > 0.0 { n } else { -n })
    };
    let [l0, l1, l2] = &legs;
    let n = [
        normal(l0, l1, l2)?,
        normal(l1, l2, l0)?,
        normal(l2, l0, l1)?,
    ];
    // n_j . w = 1: Cramer's rule
    let det = n[0].dot(n[1].cross(n[2]));
    if det.abs() <= 1e-12 {
        return None;
    }
    let w = (n[1].cross(n[2]) + n[2].cross(n[0]) + n[0].cross(n[1])) * (1.0 / det);
    // round i's ball at the station k_i R has radius at_vertex + slope k_i R
    let k: Vec<f64> = legs.iter().map(|l| w.dot(l.dir)).collect();
    let first = legs.first()?;
    let k0 = *k.first()?;
    let lean = 1.0 - first.slope * k0;
    if lean <= 0.0 {
        return None;
    }
    let radius = first.at_vertex / lean;
    let tol = body.resolution().approx().mm();
    let fits = legs.iter().zip(&k).all(|(l, &ki)| {
        let station = ki * radius;
        station > 0.0
            && station < l.length
            && (l.at_vertex + l.slope * station - radius).abs() <= tol
    });
    let vertex = body.vertex(v)?.point();
    (radius > tol && fits).then(|| EndBall {
        centre: vertex + w * radius,
        radius,
    })
}

/// Whether `corner` is three law rounds ending on one ball ([`corner_ball`]).
pub(crate) fn takes(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    corner_ball(body, plan, asks, corner).is_some()
}

/// The cone's axis direction (either way); a cylinder's, a constant radius's round.
fn cone_axis(f: &BlendFace) -> Option<Vec3> {
    match &f.surface {
        Surface::Cone(cone) => Some(cone.frame().z().as_vec()),
        Surface::Cylinder(c) => Some(c.frame().z().as_vec()),
        _ => None,
    }
}

/// The foot of `p` on the plane of support face `face`.
fn foot(body: &Brep, face: scx_brep::FaceId, p: Point3) -> Option<Point3> {
    let Surface::Plane(plane) = body.face(face)?.surface() else {
        return None;
    };
    let frame = plane.frame();
    let n = frame.z().as_vec();
    Some(p - n * (p - frame.origin()).dot(n))
}

/// Solves the corner at `v` of three law rounds ending on one ball ([`corner_ball`]): each
/// cone trimmed at its parallel through the ball's feet on its supports, ended on that
/// parallel's arc, and the ball's sphere between the three arcs. `None` where the corner is
/// not such a one.
///
/// # Errors
///
/// [`CornerError::Faces`] for a face end that is not a cone's or a support that is not a
/// plane; [`CornerError::Apart`] where a trimmed rail end or a foot stands off the ball's by
/// more than `reach`; [`CornerError::Trim`], [`CornerError::Shape`], [`CornerError::Wide`]
/// and [`CornerError::Pcurve`] as the ball corner's.
pub(crate) fn solve(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<Option<CornerFace>, CornerError> {
    let Some(corner) = plan.corners().iter().find(|c| c.vertex() == v) else {
        return Ok(None);
    };
    let Some(ball) = corner_ball(body, plan, asks, corner) else {
        return Ok(None);
    };
    let at: Vec<At> = ends_at(all, v);
    if at.len() != 3 {
        return Err(CornerError::Faces);
    }
    let (c, r) = (ball.centre, ball.radius);
    let mut arcs = Vec::with_capacity(3);
    let mut feet: Vec<(scx_brep::FaceId, Point3)> = Vec::with_capacity(3);
    for &x in &at {
        let f = face_at(all, x)?;
        let axis = cone_axis(f).ok_or(CornerError::Faces)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let supports = [f.rails[0].face, f.rails[1].face];
        let [f0, f1] = supports.map(|s| foot(body, s, c));
        let (Some(f0), Some(f1)) = (f0, f1) else {
            return Err(CornerError::Faces);
        };
        // the parallel through the feet: about the axis, in the plane square to it
        let (h0, h1) = ((f0 - c).dot(axis), (f1 - c).dot(axis));
        let gap = (h0 - h1).abs();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
        let centre = c + axis * (0.5 * (h0 + h1));
        let radius = (f0 - centre).length();
        let [r0, r1] = &mut f.rails;
        let p0 = crate::corner::trim_rail(body, &surface, r0, x.2, centre, axis, res, edge)?;
        let p1 = crate::corner::trim_rail(body, &surface, r1, x.2, centre, axis, res, edge)?;
        for (p, q) in [(p0, f0), (p1, f1)] {
            let gap = (p - q).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        arcs.push((x, arc(centre, axis, radius, p0, p1)?));
        for (s, p) in supports.into_iter().zip([p0, p1]) {
            match feet.iter().find(|(g, _)| *g == s) {
                Some((_, q)) => {
                    let gap = (p - *q).length();
                    if !(gap <= reach) {
                        return Err(CornerError::Apart { gap });
                    }
                }
                None => feet.push((s, p)),
            }
        }
    }
    if feet.len() != 3 {
        return Err(CornerError::Faces);
    }
    let dirs: Vec<Vec3> = feet.iter().map(|(_, p)| *p - c).collect();
    let sphere = crate::corner::sphere_on(c, r, &dirs)?;
    let mut ribs = Vec::with_capacity(3);
    for (slot, (x, (curve, over))) in arcs.into_iter().enumerate() {
        end_on(all, x, v, slot, &curve, over, &sphere, res, &mut ribs)?;
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(Some(CornerFace {
        vertex: v,
        surface: sphere,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    }))
}
