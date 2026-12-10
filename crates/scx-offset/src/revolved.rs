// Written for solidcorex. Apache-2.0.
//! Smooth closed groups of revolutions offset whole (research 74 §104, `CO22`): a body's
//! faces of revolution about one axis that close on themselves (every edge of every face
//! runs between faces of the group) and are asked at one distance are carried: each face on
//! the revolution of its offset meridian ([`scx_surface::offset_revolved`]), on the same uv,
//! so every pcurve, loop and fin stands; each edge on the meridian (a seam) or the parallel
//! (a circle) of the new surfaces; a pole stays a pole.
//!
//! **Why it is the offset.** Where the group's faces meet with one tangent plane (the same
//! offset point from both sides, checked at the edge), the faces' normal offsets join with
//! no gap and no overlap: the offset of the smooth closed surface the group is. With no
//! edge where the offsets part, [`Join::Extend`](crate::Join::Extend) has nothing to extend
//! and [`Join::Round`](crate::Join::Round) nothing to round: both are this offset. The
//! meridian's regularity (no fold, no parallel through the axis) is certified by
//! [`scx_surface::offset_revolved`]; that two far parts of the offset do not meet is the
//! executive's gate.
//!
//! **What is not carried** falls through to the face-by-face join unchanged: an open group,
//! unequal distances, axes that differ, a face that is not a revolution, an edge that is
//! neither a meridian at the seam nor a parallel, an edge whose two offsets part by more than
//! the resolution. A fold or a parallel through the axis is the group's refusal: no join
//! builds it.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Face, FaceId, UseGeom, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::Proofs;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{RevolvedError, RevolvedOffset, Surface, offset_revolved, revolution_axis};

use crate::error::{OffsetError, OffsetFacesError, OffsetSurfaceError, Part};
use crate::faces::offsets_by;

/// Points read along each edge to check it on its faces' new surfaces.
const SAMPLES: usize = 9;

/// How far two axes may turn apart (the sine) and still be one.
const ONE_AXIS: f64 = 1e-12;

/// The faces carried, the body they are on, and the asks left for the join.
pub(crate) struct Carried {
    /// The body with the carried faces offset.
    pub body: Brep,
    /// What the carry changed.
    pub changes: Changes,
    /// The asks not carried, for the face-by-face join on `body` (the face ids stand).
    pub rest: Vec<(FaceId, Length)>,
    /// The work charged.
    pub work: u64,
}

/// The closed groups of revolutions in `asks` offset whole (module docs): `None` where none
/// is carried.
///
/// # Errors
///
/// [`OffsetError::Faces`] with a fold of a group's face ([`Part::Fold`]) or a face that
/// collapses whole ([`Part::Everywhere`]);
/// [`OffsetError::Stopped`].
pub(crate) fn carry(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Carried>, OffsetError> {
    let axes: BTreeMap<FaceId, (Point3, Vec3)> = asks
        .iter()
        .filter_map(|&(id, _)| Some((id, revolution_axis(body.face(id)?.surface())?)))
        .collect();
    if axes.is_empty() {
        return Ok(None);
    }
    let distance: BTreeMap<FaceId, Length> = asks.iter().copied().collect();
    let groups = groups(body, &axes, &distance);
    if groups.is_empty() {
        return Ok(None);
    }
    let aim = body.resolution().approx().mm();
    let tol = body.resolution().zone().mm();
    let mut budget = cx.budget();
    let mut draft = Edits::default();
    let mut carried = BTreeSet::new();
    for group in groups {
        let group_asks: Vec<(FaceId, Length)> = group
            .iter()
            .filter_map(|&f| Some((f, *distance.get(&f)?)))
            .collect();
        if let Some(edits) = offset_group(body, &group_asks, aim, tol, &mut budget, cx)? {
            draft.extend(edits);
            carried.extend(group);
        }
    }
    if carried.is_empty() {
        return Ok(None);
    }
    let mut edit = body.edit();
    for (f, s) in draft.faces {
        let Some(rec) = edit.face_mut(f) else {
            return Ok(None);
        };
        rec.surface = s;
    }
    for (e, shape) in draft.edges {
        let Some(rec) = edit.edge_mut(e) else {
            return Ok(None);
        };
        rec.shape = shape;
    }
    for (v, p) in draft.vertices {
        let Some(rec) = edit.vertex_mut(v) else {
            return Ok(None);
        };
        rec.point = p;
    }
    let Ok((made, changes)) = edit.finish(cx.doc) else {
        return Ok(None);
    };
    Ok(Some(Carried {
        body: made,
        changes,
        rest: asks
            .iter()
            .copied()
            .filter(|(f, _)| !carried.contains(f))
            .collect(),
        work: budget.used(),
    }))
}

/// The records a group's offset writes.
#[derive(Default)]
struct Edits {
    faces: Vec<(FaceId, Surface)>,
    edges: Vec<(EdgeId, EdgeShape)>,
    vertices: Vec<(VertexId, Point3)>,
}

impl Edits {
    fn extend(&mut self, o: Self) {
        self.faces.extend(o.faces);
        self.edges.extend(o.edges);
        self.vertices.extend(o.vertices);
    }
}

/// The asked revolutions grouped across their edges, each group closed, at one distance and
/// about one axis; in face id order.
fn groups(
    body: &Brep,
    axes: &BTreeMap<FaceId, (Point3, Vec3)>,
    distance: &BTreeMap<FaceId, Length>,
) -> Vec<Vec<FaceId>> {
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for &start in axes.keys() {
        if !seen.insert(start) {
            continue;
        }
        let mut group = vec![start];
        let mut closed = true;
        let mut i = 0;
        while let Some(&f) = group.get(i) {
            let Some(face) = body.face(f) else {
                closed = false;
                break;
            };
            for u in face.uses() {
                for fin in u.edge().fins() {
                    if !axes.contains_key(&fin.face) {
                        closed = false;
                    } else if seen.insert(fin.face) {
                        group.push(fin.face);
                    }
                }
            }
            i += 1;
        }
        let (Some(d0), Some(&(o0, e0))) = (distance.get(&start), axes.get(&start)) else {
            continue;
        };
        let one = group.iter().all(|f| {
            let (Some(d), Some(&(o, e))) = (distance.get(f), axes.get(f)) else {
                return false;
            };
            let off = o - o0;
            d == d0
                && e.cross(e0).length() <= ONE_AXIS
                && (off - e0 * off.dot(e0)).length() <= ONE_AXIS * (1.0 + o0.to_vec().length())
        });
        if closed && one {
            group.sort_unstable();
            out.push(group);
        }
    }
    out
}

/// One closed group's records, or `None` where it is not carried (module docs).
fn offset_group(
    body: &Brep,
    asks: &[(FaceId, Length)],
    aim: f64,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Edits>, OffsetError> {
    let stop = cx.stop;
    let made = offsets_by(body, asks, stop, |face, along| {
        Ok(offset_revolved(
            face.surface(),
            along.mm(),
            aim,
            Proofs::Prove,
            budget,
            stop,
        ))
    })
    .map_err(OffsetError::Faces)?;
    let mut new: BTreeMap<FaceId, (RevolvedOffset, f64)> = BTreeMap::new();
    for (face, _, along, made) in made {
        match made {
            Ok(Some(o)) => {
                new.insert(face, (o, along.mm()));
            }
            Err(RevolvedError::Fold { at, radius }) => {
                let d = along.mm();
                return Err(OffsetError::Faces(OffsetFacesError::Face {
                    face,
                    cause: OffsetSurfaceError::Collapses {
                        part: Part::Fold {
                            at: Point2::new(0.0, at),
                        },
                        radius: radius - d.abs(),
                        at: radius.copysign(d),
                    },
                }));
            }
            Err(RevolvedError::Collapses { radius }) => {
                let d = along.mm();
                return Err(OffsetError::Faces(OffsetFacesError::Face {
                    face,
                    cause: OffsetSurfaceError::Collapses {
                        part: Part::Everywhere,
                        radius: radius - d.abs(),
                        at: radius.copysign(d),
                    },
                }));
            }
            Err(RevolvedError::Stopped) => return Err(OffsetError::Stopped),
            Ok(None) | Err(_) => return Ok(None),
        }
    }
    // Each face's offset moves its points along its normal, the way asked.
    for (&f, (o, along)) in &new {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        if !moved_along(face, &o.surface, *along, tol) {
            return Ok(None);
        }
    }
    let mut edits = Edits::default();
    let mut ends: BTreeMap<VertexId, Point3> = BTreeMap::new();
    let mut edges = BTreeSet::new();
    for &f in new.keys() {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        for u in face.uses() {
            edges.insert(u.edge().id());
        }
    }
    for e in edges {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let uses: Vec<_> = edge.uses().collect();
        let surface_of = |f: FaceId| new.get(&f).map(|(o, _)| &o.surface);
        match edge.shape() {
            EdgeShape::Collapsed => {
                let mut at = None;
                for u in &uses {
                    let Some(s) = surface_of(u.face().id()) else {
                        return Ok(None);
                    };
                    // A pole's use is its point, or a line across the turn at the pole.
                    let uvs: Vec<Point2> = match u.geom() {
                        UseGeom::Point(uv) => vec![*uv],
                        UseGeom::Pcurve {
                            curve: pc,
                            interval: i,
                        } => {
                            vec![pc.point(i.min()), pc.point(i.max())]
                        }
                    };
                    for uv in uvs {
                        let p = s.point(uv);
                        if at.is_some_and(|q: Point3| (q - p).length() > tol) {
                            return Ok(None);
                        }
                        at.get_or_insert(p);
                    }
                }
                let Some(p) = at else { return Ok(None) };
                if !put(&mut ends, edge.start().id(), p, tol) {
                    return Ok(None);
                }
            }
            EdgeShape::Curve { curve, interval } => {
                let mut pcurves = Vec::with_capacity(uses.len());
                for u in &uses {
                    let (UseGeom::Pcurve { curve: pc, .. }, Some(s)) =
                        (u.geom(), surface_of(u.face().id()))
                    else {
                        return Ok(None);
                    };
                    pcurves.push((pc, s, u.face().id()));
                }
                let Some(&(pc, _, f)) = pcurves.first() else {
                    return Ok(None);
                };
                let Some(made) = new
                    .get(&f)
                    .and_then(|(o, _)| new_curve(curve, *interval, pc, o))
                else {
                    return Ok(None);
                };
                for k in 0..SAMPLES {
                    #[allow(clippy::cast_precision_loss)]
                    let s = k as f64 / (SAMPLES - 1) as f64;
                    let t = interval.min() + s * (interval.max() - interval.min());
                    let p = made.point(t);
                    if pcurves
                        .iter()
                        .any(|(pc, surface, _)| (surface.point(pc.point(t)) - p).length() > tol)
                    {
                        return Ok(None);
                    }
                }
                if !put(
                    &mut ends,
                    edge.start().id(),
                    made.point(interval.min()),
                    tol,
                ) || !put(&mut ends, edge.end().id(), made.point(interval.max()), tol)
                {
                    return Ok(None);
                }
                edits.edges.push((
                    e,
                    EdgeShape::Curve {
                        curve: made,
                        interval: *interval,
                    },
                ));
            }
        }
    }
    edits.vertices = ends.into_iter().collect();
    edits.faces = new.into_iter().map(|(f, (o, _))| (f, o.surface)).collect();
    Ok(Some(edits))
}

/// Records `p` as vertex `v`'s new point, or checks it against the one recorded.
fn put(ends: &mut BTreeMap<VertexId, Point3>, v: VertexId, p: Point3, tol: f64) -> bool {
    if let Some(q) = ends.get(&v) {
        return (*q - p).length() <= tol;
    }
    ends.insert(v, p);
    true
}

/// Whether the new surface's point in the middle of the face's box is the old one moved by
/// `along` along the old normal.
fn moved_along(face: Face<'_>, new: &Surface, along: f64, tol: f64) -> bool {
    let Some(b) = face.uv_box() else {
        return false;
    };
    let uv = Point2::new(0.5 * (b.x_min() + b.x_max()), 0.5 * (b.y_min() + b.y_max()));
    let old = face.surface();
    let Some(n) = old.normal(uv, [Approach::Above; 2]) else {
        return false;
    };
    (new.point(uv) - (old.point(uv) + n.as_vec() * along)).length() <= tol
}

/// The edge `curve` over `interval` on the new surface, read from its pcurve `pc` on one
/// face: a meridian at the seam (a line of constant `u` at the start or end of the turn) is
/// the offset meridian at the same `v`; a circle about the axis (a parallel) is the offset
/// parallel. `None` for any other.
fn new_curve(curve: &Curve, interval: Extent1d, pc: &Curve2, o: &RevolvedOffset) -> Option<Curve> {
    let z = o.axis.normalized()?.as_vec();
    match (curve, pc) {
        (_, Curve2::Line(l)) if l.direction().x == 0.0 && l.direction().y != 0.0 => {
            let u0 = l.origin().x;
            let turn = o.surface.domain().u;
            let at_seam = match turn {
                scx_num::domain::ParamDomain::Bounded(k) => u0 == k.min() || u0 == k.max(),
                scx_num::domain::ParamDomain::Periodic { period, base, .. } => {
                    u0 == base || u0 == base + period
                }
                _ => false,
            };
            if !at_seam {
                return None;
            }
            remapped(&o.meridian, l.origin().y, l.direction().y, interval).map(Curve::Nurbs)
        }
        (Curve::Circle(c), _) => {
            let f = c.frame();
            let cz = f.z().as_vec();
            if cz.cross(z).length() > ONE_AXIS {
                return None;
            }
            let p = o.surface.point(pc.point(interval.min()));
            let centre = o.origin + z * (p - o.origin).dot(z);
            let radius = (p - centre).length();
            let frame = Frame::from_axes(centre, f.x().as_vec(), cz).ok()?;
            scx_curve::Circle::new(frame, Length::from_mm(radius), c.sense())
                .ok()
                .map(Curve::Circle)
        }
        _ => None,
    }
}

/// The curve `t -> m(o + k t)`, its domain's ends put on `interval`'s where they round
/// apart.
fn remapped(m: &NurbsCurve<3>, o: f64, k: f64, interval: Extent1d) -> Option<Arc<NurbsCurve<3>>> {
    let mut knots: Vec<f64> = m.knots().iter().map(|&x| (x - o) / k).collect();
    let mut pts = m.points().to_vec();
    let mut ws = m.weights().map(<[f64]>::to_vec);
    if k < 0.0 {
        knots.reverse();
        pts.reverse();
        if let Some(w) = ws.as_mut() {
            w.reverse();
        }
    }
    let p = m.degree();
    let snap =
        |a: Option<&f64>, b: f64| a.is_some_and(|&a| (a - b).abs() <= 1e-12 * (1.0 + b.abs()));
    if !snap(knots.first(), interval.min()) || !snap(knots.last(), interval.max()) {
        return None;
    }
    // A clamped vector: its first and last `p + 1` knots are its ends.
    for x in knots.iter_mut().take(p + 1) {
        *x = interval.min();
    }
    for x in knots.iter_mut().rev().take(p + 1) {
        *x = interval.max();
    }
    NurbsCurve::new(KnotVector::new(p, knots).ok()?, pts, ws)
        .ok()
        .map(Arc::new)
}
