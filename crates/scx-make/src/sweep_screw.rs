// Written for solidcorex. Apache-2.0.
//! `CO24` (research 74) and BB2: [`sweep_solid`](crate::sweep_solid) under a screw. A screw
//! whose whole advance is within the resolution is the turn of the same angle; a body bounded
//! by planes with straight edges is swept by the pin's prism route (`solidcore-ops`
//! `swept_volume`, `solidcore::sweep::swept_volume`: `screw_characteristic`, `prism_embeds`);
//! a body with curved faces takes the same route through `sweep_screw_faces`; any other body
//! is refused by name.
//!
//! A screw about the unit axis `a` through `o` with an advance `c = pitch / 2 pi` per radian
//! moves a point `p` with the velocity (per radian) `t(p) = a x (p - o) + c a`. On a plane
//! with outward unit normal `n`, `t . n = (p - o) . m + c (n . a)` with `m = n x a`: affine
//! in `p`, zero on a plane square to `m` (the pin's `screw_characteristic`). Each face is cut
//! there; the piece where `t . n > 0` is a **front** piece, leaving the body. A face whose
//! normal lies along the axis (`m = 0`) has `t . n = c (n . a)` all over: wholly front or not.
//!
//! The last place a helix of the motion leaves the moved body is on a front piece, so the
//! swept solid is the body united with the screw prism of each front piece ([`prism`]: the
//! piece, its moved copy, and its edges' helicoidal walls, procedural sweeps
//! ([`scx_surface::Sweep`]) of the edges by one [`scx_surface::Screw`], joined along the
//! paths of their vertices ([`scx_surface::Screw::path`], the walls' net rows)). As the pin,
//! every front piece is swept alone and the pieces are united (`union_all`).
//!
//! **Decided up front** (the pin's `screw_prism_embeds`, read exactly at a piece's corners,
//! straight edges holding the piece in their hull): a piece's prism is one to one where its
//! normal lies along the axis, or square to it with the turn short of a whole one or the piece
//! shorter along the axis than the pitch, or else where the screw crosses its plane one way
//! everywhere it reaches, `c |n . a| > |n x a| r` (`r` the piece's reach from the axis).
//! Any other piece is refused, [`SweepSolidUnsupported::ScrewCrosses`]. A vertex on the axis
//! (whose path is the axis itself) is refused, [`SweepSolidRefusal::OnAxis`].

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeShape, EdgeUse, Face, FaceRecord, FaceSide, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Curve, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Procedural, Surface, Sweep};

use crate::MakeError;
use crate::face::{Bound, face as face_on};
use crate::sweep_envelope::front_out;
use crate::sweep_solid::{
    PARALLEL, Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept,
};
use crate::sweep_turn::sweep_turn;
use crate::sweep_turn_planes::{face_frame, front_pieces, takes};

/// The pin's `SMALL`: a distance against `max(|o - c|, 1)` this small is none.
const SMALL: f64 = 1e-12;

/// The screw normalized: a positive angle about the unit axis, and the advance per radian.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Helical {
    pub(crate) origin: Point3,
    pub(crate) axis: Vec3,
    pub(crate) angle: f64,
    pub(crate) per_radian: f64,
}

impl Helical {
    /// The velocity per radian at `p`.
    pub(crate) fn velocity(&self, p: Point3) -> Vec3 {
        self.axis.cross(p - self.origin) + self.axis * self.per_radian
    }

    /// The motion's end as a map of space: the turn by the whole angle, then the advance.
    pub(crate) fn end(&self) -> Result<Affine, SweepSolidError> {
        let r = Affine::rotation(self.origin, self.axis, self.angle).map_err(|_| {
            SweepSolidError::Defect {
                why: "a checked screw has no map",
            }
        })?;
        let shift = r.translation_part() + self.axis * (self.per_radian * self.angle);
        Ok(Affine::from_axes(
            r.x_axis(),
            r.y_axis(),
            r.z_axis(),
            Point3::ORIGIN + shift,
        ))
    }
}

/// [`sweep_solid`](crate::sweep_solid) for [`Motion::Screw`](crate::Motion::Screw).
pub(crate) fn sweep_screw(
    body: &Brep,
    origin: Point3,
    axis: Vec3,
    angle: f64,
    pitch: f64,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    let zone = cx.doc.resolution().zone().mm();
    let helical = helical(origin, axis, angle, pitch)?;
    // A screw that advances no more than the resolution over its whole angle sweeps, within the
    // resolution, what the turn does: each of its positions is the turn's moved along the axis
    // by at most that advance.
    if helical.per_radian.abs() * helical.angle <= zone {
        return sweep_turn(body, origin, helical.axis, helical.angle, cx);
    }
    solid(body)?;
    if takes(body) {
        return planes(body, &helical, cx);
    }
    if let Some(face) = body
        .faces()
        .find(|f| !crate::sweep_screw_faces::takes_face(*f))
    {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::ScrewFace { face: face.id() },
        ));
    }
    crate::sweep_screw_faces::screw(body, &helical, cx)
}

/// The screw checked and normalized: a negative angle is the positive one about the reversed
/// axis with the same pitch (both the turn and the advance change sense with the axis).
pub(crate) fn helical(
    origin: Point3,
    axis: Vec3,
    angle: f64,
    pitch: f64,
) -> Result<Helical, SweepSolidError> {
    let refused = || {
        SweepSolidError::Refused(SweepSolidRefusal::Screw {
            origin: [origin.x, origin.y, origin.z],
            axis: [axis.x, axis.y, axis.z],
            angle,
            pitch,
        })
    };
    if !(origin.is_finite() && axis.is_finite() && angle.is_finite() && pitch.is_finite())
        || angle == 0.0
    {
        return Err(refused());
    }
    let (axis, angle) = if angle < 0.0 {
        (-axis, -angle)
    } else {
        (axis, angle)
    };
    let axis = axis.normalized().ok_or_else(refused)?.as_vec();
    Ok(Helical {
        origin,
        axis,
        angle,
        per_radian: pitch / TAU,
    })
}

/// Every face bounds material on exactly one side.
fn solid(body: &Brep) -> Result<(), SweepSolidError> {
    for face in body.faces() {
        let front = face.shell(FaceSide::Front).region().is_solid();
        let back = face.shell(FaceSide::Back).region().is_solid();
        if front == back {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::NotSolid {
                face: face.id(),
            }));
        }
    }
    Ok(())
}

/// The outward unit normal of a planar face of a solid, and whether it is the plane's own.
fn outward(face: Face<'_>) -> Result<(Vec3, bool), SweepSolidError> {
    let Surface::Plane(plane) = face.surface() else {
        return Err(SweepSolidError::Defect {
            why: "a polygon face is not planar",
        });
    };
    let ns = plane.frame().z().as_vec();
    // the plane's normal points to its front; outward is away from the material
    let own = !face.shell(FaceSide::Front).region().is_solid();
    Ok((if own { ns } else { -ns }, own))
}

/// The body (every face a plane with straight edges) united with the screw prism of each
/// front piece of its faces (the module docs).
fn planes(body: &Brep, h: &Helical, cx: &mut Cx<'_>) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let a = h.axis;
    for v in body.vertices() {
        if (v.point() - h.origin).cross(a).length() <= zone {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::OnAxis {
                vertex: v.id(),
            }));
        }
    }
    let screw = screw_of(h, doc)?;
    let end = h.end()?;
    // The front pieces, each a face: a wholly front face itself, a cut face's pieces as sheets.
    let mut sheets: Vec<Brep> = Vec::new();
    let mut whole = Vec::new();
    for face in body.faces() {
        let (n, _) = outward(face)?;
        let m = n.cross(a);
        let lean = h.per_radian * n.dot(a);
        if m.length() <= PARALLEL {
            // along the axis: `t . n` is the same all over
            if lean > zone {
                whole.push(face);
            }
            continue;
        }
        // `t . n` at the corners: exact over straight edges, being affine
        let (lo, hi) = face
            .uses()
            .map(|u| h.velocity(u.start().point()).dot(n))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
                (lo.min(f), hi.max(f))
            });
        let margin = zone * m.length();
        if hi <= margin {
            continue;
        }
        if lo >= -margin {
            whole.push(face);
            continue;
        }
        // cut on the characteristic, `(p - o') . m = 0` with `o' = o - m c (n . a) / |m|^2`
        let o = h.origin - m * (lean / m.length_squared());
        let frame = face_frame(face, n)?;
        for region in front_pieces(face, n, o, m, cx)? {
            let sheet = face_on(
                &Surface::Plane(Plane::new(frame)),
                &Bound::Region(region),
                cx,
            )?;
            sheets.push(sheet.body);
        }
    }
    let mut fronts: Vec<Face<'_>> = whole;
    for sheet in &sheets {
        fronts.extend(sheet.faces());
    }
    let mut pieces = Vec::with_capacity(fronts.len());
    for face in fronts {
        cx.stop.check().map_err(MakeError::from)?;
        embeds(face, h)?;
        pieces.push(prism(face, h, &screw, &end, cx)?);
    }
    let count = pieces.len();
    let refs: Vec<&Brep> = pieces.iter().collect();
    let body = if refs.is_empty() {
        body.clone()
    } else {
        // perf: the whole sweep is about 10x the pin's instructions on the bbench bars
        // (564.8e9 against 56.2e9 partway up the rod, 1001.8e9 against 93.9e9 through it; the
        // screwed box is 0.75x); the split between the prisms and this union over the
        // procedural screw walls is not yet profiled (PF1577, ssi47).
        // The prisms' walls over the edges' own intervals with hull-read checks (shared with
        // curved faces) cost the box 1.05x and the bar 1.01x what the straight-edge prisms did.
        boolean_all(body, &refs, BooleanOp::Union, cx)?.body
    };
    Ok(Swept {
        body,
        route: Route::ScrewFaces,
        pieces: count,
    })
}

/// The screw as a procedural surface's motion: the turn by `h.angle` with its advance.
pub(crate) fn screw_of(
    h: &Helical,
    doc: scx_brep::Document,
) -> Result<scx_surface::Screw, SweepSolidError> {
    let turn = Extent1d::new(0.0, h.angle).ok_or(SweepSolidError::Defect {
        why: "a checked screw has no turn",
    })?;
    scx_surface::Screw::new(
        h.origin,
        h.axis,
        h.per_radian * TAU,
        turn,
        None,
        doc.resolution(),
    )
    .map_err(|e| SweepSolidError::Make(MakeError::from(scx_surface::SurfaceError::Procedural(e))))
}

/// Points whose hull holds `edge`, and how far each may lie from its exact place (the pin's
/// `hull_points`, here [`Curve::hull_points`] over the edge: a conic piece's ends and tangent
/// corners, tighter than the pin's square about the whole circle, any other curve's
/// enclosed control points); a collapsed edge's vertex. `None` where the curve gives none.
fn hull(edge: scx_brep::Edge<'_>, out: &mut Vec<Point3>) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        out.push(edge.start().point());
        return Some(0.0);
    };
    let (points, off) = curve.hull_points(interval.min(), interval.max())?;
    out.extend(points);
    Some(off)
}

/// The pin's `screw_prism_embeds` for a front piece, read at the points whose hull holds its
/// edges ([`hull`]: a plane piece lies in the hull of its boundary; a cylinder about a
/// parallel axis is read only for its height along the axis, which its boundary bounds): a plane
/// along the axis's normal always, one square to the axis where the turn is short of a whole
/// one or the piece shorter along the axis than the pitch, a leaning one where the screw
/// crosses it one way out to its reach; a cylinder about a parallel axis coaxial or short;
/// a cone or torus coaxial; nothing else (a sphere's piece may be met twice).
pub(crate) fn embeds(face: Face<'_>, h: &Helical) -> Result<(), SweepSolidError> {
    let a = h.axis;
    let mut points = Vec::new();
    // `None` where an edge has no hull: refused, as nothing bounds the piece
    let mut off = Some(0.0_f64);
    for u in face.uses() {
        off = off.zip(hull(u.edge(), &mut points)).map(|(x, y)| x.max(y));
    }
    let (mut lo, mut hi, mut reach) = (f64::INFINITY, f64::NEG_INFINITY, 0.0_f64);
    for p in &points {
        let d = *p - h.origin;
        let z = d.dot(a);
        (lo, hi) = (lo.min(z), hi.max(z));
        reach = reach.max(d.cross(a).length());
    }
    // each point may lie `off` from its place per coordinate: widen by its diagonal
    let slack = off.unwrap_or(0.0) * 3f64.sqrt();
    let (lo, hi, reach) = (lo - slack, hi + slack, reach + slack);
    let lead = h.per_radian.abs();
    let short = h.angle < TAU || hi - lo < lead * TAU;
    let plane = |n: Vec3| {
        let (na, np) = (n.dot(a).abs(), n.cross(a).length());
        if np <= PARALLEL {
            true
        } else if na <= PARALLEL {
            short
        } else {
            lead * na > np * reach
        }
    };
    // `Some(coaxial)` for an axis parallel to the screw's
    let about = |f: &scx_num::frame::Frame| {
        let e = f.z().as_vec();
        (a.cross(e).length() <= SMALL).then(|| {
            let oc = f.origin() - h.origin;
            (oc - a * oc.dot(a)).length() <= SMALL * oc.length().max(1.0)
        })
    };
    let one = off.is_some()
        && !points.is_empty()
        && match face.surface() {
            Surface::Plane(p) => plane(p.frame().z().as_vec()),
            Surface::Cylinder(c) => about(c.frame()).is_some_and(|co| co || short),
            Surface::Cone(c) => about(c.frame()) == Some(true),
            Surface::Torus(t) => about(t.frame()) == Some(true),
            _ => false,
        };
    if one {
        Ok(())
    } else {
        Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::ScrewCrosses { face: face.id() },
        ))
    }
}

/// The solid a front piece `face` sweeps under the screw: the face, its moved copy (`end`),
/// and each edge's helicoidal wall, the procedural sweep of the edge's curve over its
/// interval by `screw`, bounded by the edge, its moved copy and the paths of its two
/// vertices (the walls' net rows through them). [`embeds`] has proved it one to one. Each
/// wall's loop is its uv rectangle `[0, angle] x interval`. An edge the face uses twice (a
/// seam) sweeps inside the solid, and a collapsed one (a pole) sweeps nothing: their copies
/// stand in the caps, with no wall.
///
/// Sides, read from the topology: the face lies left of its use seen from its surface's
/// normal `N`, so the solid's outside past the edge is along `t_use x N`; the wall's front
/// is `S_u x S_v = w x t` (`w` the motion, `t` the edge's direction), and `(w x t) . (t x N)
/// = -(w . N) |t|^2`. The piece moves to its outside, along `N` where the face's front is
/// outside, so the wall's front is the solid there where the use runs with the edge.
pub(crate) fn prism(
    face: Face<'_>,
    h: &Helical,
    screw: &scx_surface::Screw,
    end: &Affine,
    cx: &Cx<'_>,
) -> Result<Brep, SweepSolidError> {
    let doc = cx.doc;
    let defect = |why| SweepSolidError::Defect { why };
    let own = front_out(face);
    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(MakeError::from)?;
    let region = draft.add_region(true).map_err(MakeError::from)?;
    let solid = draft
        .add_shell(ShellRecord::new(region))
        .map_err(MakeError::from)?;
    let sides = |front_out: bool| {
        if front_out {
            [outside, solid]
        } else {
            [solid, outside]
        }
    };
    let turn = Extent1d::new(0.0, h.angle).ok_or_else(|| defect("a checked screw has no turn"))?;
    let procedural =
        |e: scx_surface::ProceduralError| MakeError::from(scx_surface::SurfaceError::Procedural(e));
    // each vertex's near and far copies, made once, and its path once a wall needs it
    let mut made: Vec<(VertexId, VertexId, VertexId, Option<scx_brep::EdgeId>)> = Vec::new();
    let mut vertex = |draft: &mut Draft, v: VertexId, p: Point3, walled: bool| {
        let i = if let Some(i) = made.iter().position(|m| m.0 == v) {
            i
        } else {
            let near = draft
                .add_vertex(VertexRecord::new(p))
                .map_err(MakeError::from)?;
            let far = draft
                .add_vertex(VertexRecord::new(end.apply(p)))
                .map_err(MakeError::from)?;
            made.push((v, near, far, None));
            made.len() - 1
        };
        let m = made
            .get_mut(i)
            .ok_or_else(|| defect("a made vertex is missing"))?;
        if walled && m.3.is_none() {
            let curve = screw.path(p).map_err(procedural)?;
            m.3 = Some(
                draft
                    .add_edge(EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: Curve::Nurbs(Arc::new(curve)),
                            interval: turn,
                        },
                        [m.1, m.2],
                    ))
                    .map_err(MakeError::from)?,
            );
        }
        Ok::<_, SweepSolidError>((m.1, m.2, m.3))
    };
    let pcurve = |edge, sense, origin: Point2, dir: Vec2, interval| {
        let line = Line2::new(origin, dir).map_err(MakeError::from)?;
        Ok::<_, SweepSolidError>(EdgeUse::new(
            edge,
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval,
            },
        ))
    };
    // each edge's near and far copies, made at its first use
    let mut copies: Vec<(scx_brep::EdgeId, scx_brep::EdgeId, scx_brep::EdgeId)> = Vec::new();
    let (mut near_loops, mut far_loops) = (Vec::new(), Vec::new());
    for lp in face.loops() {
        let (mut near_loop, mut far_loop) = (Vec::new(), Vec::new());
        for u in lp.uses() {
            let edge = u.edge();
            if let Some(&(_, near, far)) = copies.iter().find(|c| c.0 == edge.id()) {
                near_loop.push((near, u.sense()));
                far_loop.push((far, u.sense()));
                continue;
            }
            let seam = face.uses().filter(|w| w.edge().id() == edge.id()).count() > 1;
            let [a, b] = edge.ends();
            let (p, q) = (edge.start().point(), edge.end().point());
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                // a pole: collapsed at its vertex's copy and at that copy moved
                let (na, fa, _) = vertex(&mut draft, a, p, false)?;
                let near = draft
                    .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [na, na]))
                    .map_err(MakeError::from)?;
                let far = draft
                    .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [fa, fa]))
                    .map_err(MakeError::from)?;
                copies.push((edge.id(), near, far));
                near_loop.push((near, u.sense()));
                far_loop.push((far, u.sense()));
                continue;
            };
            let (na, fa, pa) = vertex(&mut draft, a, p, !seam)?;
            let (nb, fb, pb) = vertex(&mut draft, b, q, !seam)?;
            let near = draft
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: curve.clone(),
                        interval: *interval,
                    },
                    [na, nb],
                ))
                .map_err(MakeError::from)?;
            let (moved, shift) = curve.transformed(end).map_err(MakeError::from)?;
            let far_interval = shift
                .extent(*interval)
                .ok_or_else(|| defect("a moved edge's interval overflows"))?;
            let far = draft
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: moved,
                        interval: far_interval,
                    },
                    [fa, fb],
                ))
                .map_err(MakeError::from)?;
            copies.push((edge.id(), near, far));
            near_loop.push((near, u.sense()));
            far_loop.push((far, u.sense()));
            let (Some(pa), Some(pb)) = (pa, pb) else {
                continue;
            };
            let sweep = Sweep::new(curve, *interval, screw.clone()).map_err(procedural)?;
            // The generator's `v`: a line's or a NURBS curve's own parameter, a conic's the
            // quarter-arc parameter of its angle (`scx_surface::procedural`'s uv), so a conic
            // edge's pcurve is an angle line. The moved curve at `t` is the generator's at
            // `stretch t - by`.
            let conic = matches!(curve, Curve::Circle(_) | Curve::Ellipse(_));
            let (lo, hi) = (sweep.range().min(), sweep.range().max());
            let rim = |edge, sense, at: f64, by: f64, stretch: f64, interval| {
                let curve = if conic {
                    if stretch != 1.0 {
                        return Err(defect("a rigidly moved conic's parameter stretches"));
                    }
                    let arcs = Arcs::turn(1.0);
                    Curve2::AngleLine(
                        AngleLine2::new(arcs, AngleAxis::V, -by, Sense::Forward, at, 0.0)
                            .map_err(MakeError::from)?,
                    )
                } else {
                    Curve2::Line(
                        Line2::new(Point2::new(at, -by), Vec2::new(0.0, stretch))
                            .map_err(MakeError::from)?,
                    )
                };
                Ok(EdgeUse::new(
                    edge,
                    sense,
                    UseGeom::Pcurve { curve, interval },
                ))
            };
            let wall = Procedural::new(sweep).map_err(procedural)?;
            // The paths are the wall's net rows, within its net bound of the wall it is read
            // by (PF2389): their uses record it.
            let row =
                Some(Arc::new(wall.row_record().ok_or_else(|| {
                    procedural(scx_surface::ProceduralError::NotFinite)
                })?));
            let surface = Surface::Procedural(Arc::new(wall));
            // counter-clockwise in uv: a's path, the far edge, b's path back, the edge back
            let mut uses = vec![
                pcurve(
                    pa,
                    Sense::Forward,
                    Point2::new(0.0, lo),
                    Vec2::new(1.0, 0.0),
                    turn,
                )?,
                rim(
                    far,
                    Sense::Forward,
                    h.angle,
                    shift.by(),
                    shift.stretch(),
                    far_interval,
                )?,
                pcurve(
                    pb,
                    Sense::Reversed,
                    Point2::new(0.0, hi),
                    Vec2::new(1.0, 0.0),
                    turn,
                )?,
                rim(near, Sense::Reversed, 0.0, 0.0, 1.0, *interval)?,
            ];
            for k in [0, 2] {
                if let Some(u) = uses.get_mut(k) {
                    u.bound.clone_from(&row);
                }
            }
            let with = u.sense() == Sense::Forward;
            draft
                .add_face(FaceRecord::new(
                    surface,
                    sides(own != with),
                    vec![LoopRecord::new(uses)],
                ))
                .map_err(MakeError::from)?;
        }
        near_loops.push(near_loop);
        far_loops.push(far_loop);
    }
    // The prism lies on the face's outward side at the start, so the face's own copy has its
    // outside behind it, the moved copy ahead.
    let base = face.surface().clone();
    let records = draft
        .exact_loops(&base, &near_loops, doc)
        .map_err(MakeError::from)?;
    draft
        .add_face(FaceRecord::new(base, sides(!own), records))
        .map_err(MakeError::from)?;
    let (moved, _) = face.surface().transformed(end).map_err(MakeError::from)?;
    let records = draft
        .exact_loops(&moved, &far_loops, doc)
        .map_err(MakeError::from)?;
    draft
        .add_face(FaceRecord::new(moved, sides(own), records))
        .map_err(MakeError::from)?;
    let (body, _) = draft
        .finish(doc)
        .map_err(|un| SweepSolidError::Finish(un.cause))?;
    Ok(body)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_negative_angle_is_the_positive_one_about_the_reversed_axis() {
        let h = helical(Point3::ORIGIN, Vec3::Z * 2.0, -1.0, 3.0).unwrap();
        assert_eq!(h.axis, -Vec3::Z);
        assert_eq!(h.angle, 1.0);
        // The same positions: the rotation by -1 about z with an advance of -3/2pi along z.
        let p = Point3::new(1.0, 0.0, 0.0);
        let v = h.velocity(p);
        assert!((v - Vec3::new(0.0, -1.0, -3.0 / TAU)).length() < 1e-15);
    }

    #[test]
    fn the_end_map_turns_then_advances() {
        let h = helical(
            Point3::new(1.0, 0.0, 0.0),
            Vec3::Z,
            core::f64::consts::PI,
            4.0,
        )
        .unwrap();
        let e = h.end().unwrap();
        // (2, 0, 0) turns half about the line x = 1 to (0, 0, 0) and rises 2.
        let q = e.apply(Point3::new(2.0, 0.0, 0.0));
        assert!((q - Point3::new(0.0, 0.0, 2.0)).length() < 1e-14, "{q:?}");
    }
    /// Each wholly front face of a box beside the axis sweeps the prism the flux gives: the
    /// angle times the face's integral of `t . n`, here a linear `t` so its value at the
    /// face's centre times its area. The side face `x = 2` leads by `y`, the top by the
    /// advance alone (its helicoidal walls skew to the axis).
    #[test]
    fn a_front_face_prism_has_the_flux_volume() {
        #![allow(clippy::unwrap_used)]
        use scx_brep::op::PlainCx;
        let doc = scx_brep::Document::default();
        let corners: Vec<Point3> = [
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
            [3.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
            [2.0, 0.0, 1.0],
            [3.0, 0.0, 1.0],
            [3.0, 1.0, 1.0],
            [2.0, 1.0, 1.0],
        ]
        .map(|[x, y, z]| Point3::new(x, y, z))
        .to_vec();
        let rings = vec![
            vec![0, 3, 2, 1],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ];
        let body = crate::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let (angle, pitch) = (1.0, 2.0);
        let h = helical(Point3::ORIGIN, Vec3::Z, angle, pitch).unwrap();
        let turn = Extent1d::new(0.0, angle).unwrap();
        let screw =
            scx_surface::Screw::new(h.origin, h.axis, pitch, turn, None, doc.resolution()).unwrap();
        let end = h.end().unwrap();
        let mut pcx = PlainCx::new();
        let cx = pcx.cx(&doc);
        for (n, want) in [
            (Vec3::new(-1.0, 0.0, 0.0), angle * 0.5),
            (Vec3::Z, angle * pitch / TAU),
        ] {
            let face = body
                .faces()
                .find(|f| outward(*f).unwrap().0.dot(n) > 0.999)
                .unwrap();
            let prism = prism(face, &h, &screw, &end, &cx).unwrap();
            let v = scx_mass::volume(
                &prism,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut scx_brep::op::Scratch::new(),
                &mut scx_num::budget::Budget::unlimited(),
                &scx_num::budget::Stop::new(),
            )
            .unwrap()
            .value;
            assert!((v - want).abs() <= 1e-8 * want, "{n:?}: {v} against {want}");
        }
    }
}
