// Written for solidcorex. Apache-2.0.
//! Where the rim of a set of faces cuts an outline drawn in a plane: the pin's ops
//! `measure::Body::outline_cuts`, with its `across`.
//!
//! | pin | scx |
//! |---|---|
//! | `rim_edges` | [`crate::rim_edges`] |
//! | `edge_plane_crossings`: the kernel's curve/plane solve in the edge's tube; an end within the edge's tolerance of a vertex takes the vertex | [`intersect_curve`] of the edge's curve with the plane; an end within the edge's coincidence of a vertex takes the vertex, the nearer end of the interval first |
//! | `curve_closest_point` of the outline | the outline's foot inside its interval, or the nearer end |
//! | `edge_crossing_on_face`: Newton from the foot on the face across, accepted inside the edge's tube | [`intersect_curve`] of the outline with the surface of the face across, the meeting inside the edge's coincidence nearest the foot; none is [`BodyqRefusal::NoCut`] |
//! | `across`: the one face of the edge's uses not in the set, else `Unsupported` | [`BodyqRefusal::OneSided`] with no face across, [`BodyqUnsupported::NonManifold`] with more |
//! | `record_parameter`, `on_interval` | none: the outline is a [`Curve`] whose parameter is the answer, inside its interval |

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{CurveSurfaceHit, Plane, Surface, SurfaceError, intersect_curve};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::geom::{coincidence, edge_foot, recorded};
use crate::reach::{finite_point, unit3};
use crate::reads::rim_edges;

/// One end of where a rim edge meets the plane.
struct End {
    /// The edge curve's point.
    point: Point3,
    /// The edge's vertex, when the end is at one.
    vertex: Option<VertexId>,
}

/// Where the rim of faces `faces` cuts `outline`, a curve over `interval` that lies in the plane
/// through `on` with normal `normal`: the outline's parameters, in order.
///
/// The rim is [`rim_edges`]: the edges with a face of the set on one side only. Each rim edge is
/// met with the plane ([`intersect_curve`]; a stretch in the plane gives its two ends), and a
/// meeting is a cut where the outline's nearest point inside `interval` is within the edge's
/// coincidence of it; a meeting at a vertex already cut is not cut again. So an outline that
/// is one line of the plane keeps only the meetings on that line, and two edges meeting at a
/// vertex on it cut it once.
///
/// A meeting inside an edge is cut where the outline meets the surface of the face across the
/// edge: the edge's curve holds the rim only to its accuracy, the face's surface exactly, so
/// the cut is exact where the outline lies on the set's own surface (a contour on a sphere, a
/// silhouette on a cone). A meeting at a vertex, or the end of a stretch, is cut at the
/// outline's nearest point.
///
/// # Errors
///
/// Refused for a face the body does not have, an `on` or `normal` that is not finite, a normal
/// of no length, a rim edge with no face across it ([`BodyqRefusal::OneSided`]: a sheet's free
/// edge), and a meeting inside an edge where
/// the outline meets the face across nowhere within the edge's coincidence
/// ([`BodyqRefusal::NoCut`]); Unsupported for a rim edge with more than one face across it
/// ([`BodyqUnsupported::NonManifold`]) and where a NURBS meeting is not decided; Exhausted or
/// Cancelled.
pub fn outline_cuts(
    body: &Brep,
    faces: &[FaceId],
    outline: &Curve,
    interval: &Extent1d,
    on: Point3,
    normal: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, BodyqError> {
    cuts_in_plane(
        body,
        faces,
        outline,
        interval,
        on,
        normal,
        FreeRims::Refused,
        budget,
        stop,
    )
}

/// What [`cuts_in_plane`] does at a rim edge with no face across it (a sheet's free edge).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FreeRims {
    /// Refused ([`BodyqRefusal::OneSided`]): which way the faces go on past it is not known
    /// ([`outline_cuts`], the pin's `allow_free_edges` false).
    Refused,
    /// Cut at the outline's nearest point: the edge's curve itself bounds the sheet (the
    /// pin's `allow_free_edges` true, for `cylinder_generator_meets_faces`, #33269).
    Bound,
}

/// [`outline_cuts`] with free rims as `free` says (the pin's
/// `outline_cuts_in_plane`, #33269).
pub(crate) fn cuts_in_plane(
    body: &Brep,
    faces: &[FaceId],
    outline: &Curve,
    interval: &Extent1d,
    on: Point3,
    normal: Vec3,
    free: FreeRims,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, BodyqError> {
    finite_point(on)?;
    let n = unit3(normal)?;
    if !(interval.min().is_finite() && interval.max().is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    let rims = rim_edges(body, faces)?;
    let Some(bx) = body.bounding_box() else {
        return Ok(Vec::new());
    };
    let [_, hint, _] = n
        .make_unit_ortho_vectors(None)
        .map_err(|_| BodyqError::Refused(BodyqRefusal::NoDirection))?;
    let frame =
        Frame::new(on, n, hint.as_vec()).ok_or(BodyqError::Refused(BodyqRefusal::NoDirection))?;
    let plane = Surface::Plane(Plane::new(frame));
    // Every point of the body lies within this distance of `on`, so its plane parameters lie
    // in this square.
    let reach = bx.max_distance_to_point(on) + body.resolution().zone().mm();
    let se = Extent2d::from_corners(Point2::new(-reach, -reach), Point2::new(reach, reach))
        .ok_or(BodyqError::Refused(BodyqRefusal::NotFinite))?;
    let (mut cuts, mut cut_vertices) = (Vec::new(), Vec::new());
    for e in rims {
        let Some(edge) = body.edge(e) else { continue };
        // An edge collapsed to a point crosses nothing its neighbours do not.
        let EdgeShape::Curve {
            curve,
            interval: ie,
        } = edge.shape()
        else {
            continue;
        };
        let tol = coincidence(body, recorded(edge.accuracy()));
        let ends = [
            (ie.min(), edge.start().id(), edge.start().point()),
            (ie.max(), edge.end().id(), edge.end().point()),
        ];
        // The end nearest along the edge whose vertex holds the point.
        let end = |t: f64| -> End {
            let at = curve.point(t);
            let mut snapped: Option<(f64, VertexId, Point3)> = None;
            for (te, v, p) in ends {
                let nearer = snapped.is_none_or(|(s, _, _)| (te - t).abs() < (s - t).abs());
                if nearer && p.distance(at) <= tol {
                    snapped = Some((te, v, curve.point(te)));
                }
            }
            match snapped {
                Some((_, v, p)) => End {
                    point: p,
                    vertex: Some(v),
                },
                None => End {
                    point: at,
                    vertex: None,
                },
            }
        };
        let hits = intersect_curve(curve, ie, &plane, &se, body.resolution(), budget, stop)
            .map_err(|err| of_edge(err, e))?;
        for hit in hits {
            let (meets, stretch) = match hit {
                CurveSurfaceHit::Point { t, .. } => (vec![end(t)], false),
                CurveSurfaceHit::Overlap { t } => (vec![end(t.min()), end(t.max())], true),
            };
            for meet in meets {
                if meet.vertex.is_some_and(|v| cut_vertices.contains(&v)) {
                    continue;
                }
                let (near, distance) = foot(outline, interval, meet.point, e, budget, stop)?;
                // Written to accept: a distance that is not a number is no cut.
                let within = distance <= tol;
                if !within {
                    continue;
                }
                let at = if stretch || meet.vertex.is_some() {
                    near
                } else {
                    match across(body, e, faces, free)? {
                        Some(face) => {
                            on_face(body, e, face, outline, interval, near, tol, budget, stop)?
                        }
                        // On a free rim the edge's curve itself bounds the sheet.
                        None => near,
                    }
                };
                cuts.push(interval.clamp_value(at));
                cut_vertices.extend(meet.vertex);
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    Ok(cuts)
}

/// The face across rim edge `e` from the faces `set`: the one face of its fins not in the set;
/// `None` for a free rim where `free` is [`FreeRims::Bound`].
fn across(
    body: &Brep,
    e: EdgeId,
    set: &[FaceId],
    free: FreeRims,
) -> Result<Option<FaceId>, BodyqError> {
    let mut found: Vec<FaceId> = Vec::new();
    if let Some(edge) = body.edge(e) {
        for fin in edge.fins() {
            if !set.contains(&fin.face) && !found.contains(&fin.face) {
                found.push(fin.face);
            }
        }
    }
    match found.as_slice() {
        [f] => Ok(Some(*f)),
        [] if free == FreeRims::Bound => Ok(None),
        [] => Err(BodyqError::Refused(BodyqRefusal::OneSided { edge: e })),
        _ => Err(BodyqError::Unsupported(BodyqUnsupported::NonManifold {
            at: Entity::Edge(e),
        })),
    }
}

/// Where `outline` meets the surface of `face` within `tol` of edge `e`: the meeting nearest
/// the outline's parameter `near`. Where the outline lies on the surface over a stretch that
/// holds `near`, `near` itself.
fn on_face(
    body: &Brep,
    e: EdgeId,
    face: FaceId,
    outline: &Curve,
    interval: &Extent1d,
    near: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BodyqError> {
    let no_cut = BodyqError::Refused(BodyqRefusal::NoCut { edge: e, face });
    let (Some(f), Some(edge)) = (body.face(face), body.edge(e)) else {
        return Err(no_cut);
    };
    let se = f
        .uv_box()
        .ok_or(BodyqError::Defect(BodyqDefect::NoUvBox { face }))?;
    let hits = intersect_curve(
        outline,
        interval,
        f.surface(),
        &se,
        body.resolution(),
        budget,
        stop,
    )
    .map_err(|err| BodyqError::of_surface(err, face))?;
    let ends = [edge.start().point(), edge.end().point()];
    let mut best: Option<f64> = None;
    for hit in hits {
        let t = match hit {
            CurveSurfaceHit::Point { t, point, .. } => {
                let off = match edge_foot(edge, point, budget, stop)? {
                    Some((_, _, d)) => d,
                    None => ends
                        .iter()
                        .map(|p| p.distance(point))
                        .fold(f64::INFINITY, f64::min),
                };
                let within = off <= tol;
                if !within {
                    continue;
                }
                t
            }
            CurveSurfaceHit::Overlap { t } if t.contains_value(near, 0.0) => near,
            CurveSurfaceHit::Overlap { .. } => continue,
        };
        if best.is_none_or(|b| (t - near).abs() < (b - near).abs()) {
            best = Some(t);
        }
    }
    best.ok_or(no_cut)
}

/// The outline's parameter nearest `p` inside `interval`, and its distance; `p` is on rim
/// edge `e`.
fn foot(
    outline: &Curve,
    interval: &Extent1d,
    p: Point3,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), BodyqError> {
    let found = outline
        .invert_within(p, Some(interval), budget, stop)
        .and_then(|inv| outline.foot_within_metered(interval, p, inv, budget, stop))
        .map_err(|err| match err {
            CurveError::Exhausted(x) => BodyqError::of_budget(x),
            CurveError::Stopped => BodyqError::Cancelled,
            _ => BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                at: Entity::Edge(e),
            }),
        })?;
    Ok((found.at, found.distance))
}

/// An edge's meeting with the plane that did not answer.
fn of_edge(err: SurfaceError, e: EdgeId) -> BodyqError {
    match err {
        SurfaceError::Exhausted(x) => BodyqError::of_budget(x),
        SurfaceError::Stopped => BodyqError::Cancelled,
        _ => BodyqError::Unsupported(BodyqUnsupported::Nurbs {
            at: Entity::Edge(e),
        }),
    }
}
