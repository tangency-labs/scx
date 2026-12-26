// Written for solidcorex. Apache-2.0.
//! [`join_sampled`]: how the two faces across an edge meet, read at stations along it (the pin's
//! sampled join test), and [`tangent_sampled`], its tangency verdict alone: the Sample arm of
//! [`Owed::TangentSampled`] (row PF5574).
//!
//! **The pin's rule** (SolidCraft's `smooth_edges::join` in its solidcore kernel, the test behind
//! the smooth joins `blend_smlib::resolve` passes over). Each face's normal is taken on its own
//! surface at its use's pcurve point, at the middles of [`STATIONS`] equal spans of the edge's
//! parameter and at its two ends, face b's turned where both uses run the same way along the
//! edge. The edge is **tangent** (G1) when every station's normals are within the angle. It is
//! **smooth** (G2, one smooth surface across the edge) when, besides, every station's normal
//! curvatures across the edge (in the tangent plane, square to the edge's tangent) agree within
//! the angle times the larger of them, or times 1 / the edge's length where both are flatter
//! (the pin's `same_bend`, its `BEND` being its `ANGLE`); a station whose curvature or edge
//! tangent does not evaluate is not smooth. An end where a normal is undefined or does not
//! evaluate says nothing; a middle where a normal is undefined (a pole) says nothing, and one
//! that does not evaluate leaves the edge unknown, as does an edge no station measured.
//!
//! This is sampling, not a proof: a crease or a curvature jump that opens only between stations
//! reads tangent or smooth. Owed: a whole-edge enclosure of the two faces' normals and normal
//! curvatures along the edge.
//!
//! [`Owed::TangentSampled`]: scx_num::cert::Owed::TangentSampled

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Fin, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::along::Field;
use crate::error::{BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::form::Form;

/// Stations along an edge: the middles of this many equal parameter spans, then its two ends
/// (the pin's `smooth_edges::STATIONS`).
pub const STATIONS: usize = 8;

/// Whether [`tangent_all_along`](crate::tangent_all_along) can read both faces of `edge`: each
/// has a closed-form normal field, or is read through its use's pcurve (a NURBS net, or a
/// drafted wall by its definition). `true` for an
/// edge the body does not have or one without exactly two faces: the proof refuses those
/// itself, so the route is the proof's.
#[must_use]
pub fn proof_reads(body: &Brep, edge: EdgeId) -> bool {
    let Some(e) = body.edge(edge) else {
        return true;
    };
    if e.fins().len() != 2 {
        return true;
    }
    e.fins().all(|fin| {
        body.face(fin.face).is_none_or(|f| {
            let s = f.surface();
            Field::of(s).is_some() || Form::reads(s)
        })
    })
}

/// What the stations along an edge say (the module docs; the pin's `smooth_edges::Join` less
/// its crease verdict, which no caller reads).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SampledJoin {
    /// Every station's normals within the angle (G1).
    pub tangent: bool,
    /// Tangent, and every station's normal curvatures across the edge within the bend
    /// allowance (G2).
    pub smooth: bool,
}

/// Whether the oriented normals of the two faces across `edge` make an angle of at most
/// `max_angle` (radians) at every station (the module docs): `Some(true)` tangent,
/// `Some(false)` not, `None` unknown. A sample, owed
/// [`Owed::TangentSampled`](scx_num::cert::Owed::TangentSampled). [`join_sampled`]'s
/// [`SampledJoin::tangent`] without reading curvatures.
///
/// # Errors
///
/// Those of [`join_sampled`].
pub fn tangent_sampled(
    body: &Brep,
    edge: EdgeId,
    max_angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BodyqError> {
    Ok(stations(body, edge, max_angle, false, budget, stop)?.map(|j| j.tangent))
}

/// How the two faces across `edge` meet at the stations (the module docs): tangent within
/// `max_angle` (radians), and smooth with the curvatures across within `max_angle` of the
/// larger (the pin's `BEND` is its `ANGLE`); `None` unknown. A sample, owed
/// [`Owed::TangentSampled`](scx_num::cert::Owed::TangentSampled).
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed edge, an edge with fewer than two
/// faces ([`OneSided`](BodyqRefusal::OneSided)), or an angle not finite, negative or not below
/// pi ([`Tolerance`](BodyqRefusal::Tolerance)); Unsupported for more than two faces
/// ([`NonManifold`](BodyqUnsupported::NonManifold)). Two units of `budget` for each station;
/// exhausted or cancelled by `budget` and `stop`.
pub fn join_sampled(
    body: &Brep,
    edge: EdgeId,
    max_angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SampledJoin>, BodyqError> {
    stations(body, edge, max_angle, true, budget, stop)
}

/// One face across the edge: its surface, its use's pcurve, the sign of its use along the
/// edge, and the sign its natural normal is turned by.
#[derive(Clone, Copy)]
struct Side<'a> {
    surface: &'a Surface,
    pcurve: &'a Curve2,
    sense: f64,
    turn: f64,
}

/// The stations' verdicts (the module docs); curvatures read only with `bend`.
fn stations(
    body: &Brep,
    edge: EdgeId,
    max_angle: f64,
    bend: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SampledJoin>, BodyqError> {
    if !(0.0..core::f64::consts::PI).contains(&max_angle) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(BodyqError::Refused(BodyqRefusal::Collapsed { edge }));
    };
    let fins: Vec<Fin> = e.fins().collect();
    let [fa, fb] = match fins.as_slice() {
        [a, b] => [*a, *b],
        [] | [_] => return Err(BodyqError::Refused(BodyqRefusal::OneSided { edge })),
        _ => {
            return Err(BodyqError::Unsupported(BodyqUnsupported::NonManifold {
                at: Entity::Edge(edge),
            }));
        }
    };
    // face b's normal is turned where both uses run the same way
    let turn = if fa.sense == fb.sense { -1.0 } else { 1.0 };
    let side = |fin: Fin, turn: f64| {
        let surface = body.face(fin.face)?.surface();
        let pcurve = e
            .uses()
            .find(|u| u.fin() == fin)
            .and_then(|u| match u.geom() {
                UseGeom::Pcurve { curve, .. } => Some(curve),
                UseGeom::Point(_) => None,
            })?;
        Some(Side {
            surface,
            pcurve,
            sense: fin.sense.sign(),
            turn,
        })
    };
    let (Some(a), Some(b)) = (side(fa, 1.0), side(fb, turn)) else {
        return Ok(None);
    };
    let (t0, t1) = (interval.min(), interval.max());
    if !(t0.is_finite() && t1.is_finite() && t0 < t1) {
        return Ok(None);
    }
    let middle = |k: usize| t0 + (t1 - t0) * (k as f64 + 0.5) / STATIONS as f64;
    // the edge's length for the bend allowance's flat floor: the polyline through its
    // stations in order (the pin's: its mesh polyline)
    let length = bend.then(|| polyline_length(curve, t0, t1, middle));
    let middles = (0..STATIONS).map(|k| (middle(k), false));
    let (mut measured, mut tangent, mut smooth) = (false, true, true);
    for (t, end) in middles.chain([(t0, true), (t1, true)]) {
        stop.check()?;
        budget.charge(2)?;
        let (sa, sb) = match (a.at(t), b.at(t)) {
            (Some(sa), Some(sb)) => (sa, sb),
            _ if end => continue,
            _ => return Ok(None),
        };
        let (Some(na), Some(nb)) = (sa.normal, sb.normal) else {
            // a pole or an apex says nothing
            continue;
        };
        let angle = scx_num::fmath::atan2(na.cross(nb).length(), na.dot(nb));
        if !angle.is_finite() {
            return Ok(None);
        }
        measured = true;
        tangent &= angle <= max_angle;
        // once a station is not smooth, the rest need not read curvatures
        if smooth {
            smooth = angle <= max_angle
                && length.is_some_and(|length| {
                    same_bend(curve, t, na, (a, sa), (b, sb), max_angle, length)
                });
        }
    }
    Ok(measured.then_some(SampledJoin { tangent, smooth }))
}

/// A side read at a station: its pcurve point, the side of any knot line to read on, and its
/// oriented unit normal (`None` where the surface has none there: a pole, an apex).
#[derive(Clone, Copy)]
struct Read {
    uv: Point2,
    side: [Approach; 2],
    normal: Option<Vec3>,
}

impl Side<'_> {
    /// This side at the edge's parameter `t`; `None` where its pcurve point does not evaluate.
    /// The surface is read on the side of any knot line its use runs along that lies left of
    /// the use's direction, the face's side (as [`NetUse`](crate::net_use::NetUse) reads it).
    fn at(self, t: f64) -> Option<Read> {
        let j = self.pcurve.jet_over::<f64, 1>(t, Approach::Above);
        let uv: Point2 = j.point;
        let [d] = j.d;
        if !(uv.x.is_finite() && uv.y.is_finite() && d.x.is_finite() && d.y.is_finite()) {
            return None;
        }
        let pick = |x: f64| {
            if x < 0.0 {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let side = [pick(-self.sense * d.y), pick(self.sense * d.x)];
        let normal = self
            .surface
            .normal(uv, side)
            .map(|n| n.as_vec() * self.turn);
        Some(Read { uv, side, normal })
    }

    /// This side's normal curvature at `read` in the direction `w`, signed by its oriented
    /// normal (1/mm); `None` where it does not evaluate.
    fn across(self, read: Read, w: Vec3) -> Option<f64> {
        let k = self.surface.normal_curvature(read.uv, read.side, w)?.along * self.turn;
        k.is_finite().then_some(k)
    }
}

/// Do the two sides bend alike across the edge at its parameter `t` (the pin's `same_bend`):
/// their normal curvatures in the tangent direction square to the edge's tangent, within
/// `allowance` of the larger, or of 1 / `length` where both are flatter. Unknown (no tangent,
/// no curvature) is no.
fn same_bend(
    curve: &Curve,
    t: f64,
    normal: Vec3,
    (a, ra): (Side<'_>, Read),
    (b, rb): (Side<'_>, Read),
    allowance: f64,
    length: f64,
) -> bool {
    let [along] = curve.jet_over::<f64, 1>(t, Approach::Above).d;
    let Some(w) = normal.cross(along).normalized() else {
        return false;
    };
    let (Some(ka), Some(kb)) = (a.across(ra, w.as_vec()), b.across(rb, w.as_vec())) else {
        return false;
    };
    let scale = ka.abs().max(kb.abs()).max(1.0 / length);
    (ka - kb).abs() <= allowance * scale
}

/// The length of the polyline through the edge's curve at `t0`, the span middles and `t1`.
fn polyline_length(curve: &Curve, t0: f64, t1: f64, middle: impl Fn(usize) -> f64) -> f64 {
    let ts = core::iter::once(t0)
        .chain((0..STATIONS).map(middle))
        .chain(core::iter::once(t1));
    let points: Vec<_> = ts.map(|t| curve.point(t)).collect();
    points
        .windows(2)
        .map(|w| match w {
            [p, q] => p.distance(*q),
            _ => 0.0,
        })
        .sum()
}
