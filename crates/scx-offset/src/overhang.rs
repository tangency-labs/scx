// Written for solidcorex. Apache-2.0.
//! An inset shell refused by name where a feature standing on a face it opens overhangs a face
//! tangent to that open face (the pin's `offset_executive/overhang.rs`, #25732).
//!
//! **The shape.** An open face O on a plane, a face N tangent to it along their edge (a round
//! on a top's edge), and a feature standing on O that crosses that edge onto N: a boss or pad
//! based on O's plane. Past the edge N falls away from O's plane, so the feature's underside
//! there is a face P on O's plane, facing away from O, which meets N at a cusp (their normals
//! opposite along their edge). P, O and N meet where the feature's foot crosses the tangent
//! edge.
//!
//! **An overhang within the resolution.** Where the feature crosses the tangent edge by so
//! little that N stays on O's plane within the resolution beneath it (a crossing of 0.01 on a
//! round of radius 4 falls away by 0.01^2 / 8), P has no width: the feature's side S, standing
//! on O, shares an edge with N that lies on O's plane. The feature then rests on N along that
//! edge, a curve, as it would along P's edge with N, so it is refused the same way. A feature
//! touching the tangent edge at a point has no such edge and is built, and so is a face beside
//! O on its plane (O's face split in two), which leaves O's plane nowhere.
//!
//! **Why it is refused.** The inset shell takes the cavity up to O's plane wherever the walls
//! leave room, under a feature standing on O as well: a feature wholly on O is left a lump of
//! its own above the opening. One that crosses onto N then touches the walls only along the
//! curve where P meets N: not a manifold solid, so this construction does not build it
//! ([`ShellWhy::OverhangsRound`](crate::ShellWhy::OverhangsRound)).
//!
//! **How it is decided.** From the input's topology and its faces' normals at the vertices
//! where P, O and N (or S, O and N) meet, N's vertices off O's plane, and the hull points of
//! the edge S shares with N (or its enclosure's corners), which bound its distance from O's
//! plane, before anything is offset. The search is bounded by the open faces' vertices and the
//! faces at each.

use core::cmp::Ordering;

use scx_bodyq::{BodyqError, face_normal_at, outward_plane};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::fmath::cos;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};

use crate::error::OffsetError;

/// The first vertex of `body` where a feature standing on one of the `open` faces overhangs a
/// face tangent to it (module docs): a vertex of an open face O on a plane where a face P on
/// O's plane facing away from it meets a face N, beside P, whose normal there is O's; or,
/// overhanging within the resolution, where a face S beside O, not tangent to it there, meets
/// such a face N, one that leaves O's plane, along an edge on O's plane. `None` where there is
/// none (the pin's `overhang_on_opening`).
///
/// A normal that cannot be read at the vertex (a pole, or a face whose foot is refused) is not
/// taken as this shape: the shell goes on as without this check, as the pin's.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] from the normals' feet.
pub(crate) fn overhang_on_opening(
    body: &Brep,
    open: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<VertexId>, OffsetError> {
    let parallel = cos(PARALLEL_ANGLE_RAD);
    let tol = Accuracy::of_zone(body.resolution().zone());
    let mut budget = cx.budget();
    let stop = cx.stop;
    let mut normal = |f: FaceId, v: VertexId| outward_at(body, f, v, &mut budget, stop);
    for &o in open {
        let Ok(plane) = outward_plane(body, o) else {
            continue;
        };
        let (on_o, out_o) = (plane.point, plane.outward);
        for v in vertices_of(body, o) {
            let at = faces_at(body, v);
            for &p in &at {
                if p == o || open.contains(&p) {
                    continue;
                }
                let Ok(pp) = outward_plane(body, p) else {
                    continue;
                };
                // P on O's plane, facing away from it
                if pp.outward.dot(out_o) > -1.0 + EFF_ZERO_SQRT
                    || tol.short_of(Length::from_mm((pp.point - on_o).dot(out_o).abs()))
                {
                    continue;
                }
                for &n in &at {
                    if n == o || n == p || open.contains(&n) || !share_an_edge(body, p, n) {
                        continue;
                    }
                    let Some(out_n) = normal(n, v)? else {
                        continue;
                    };
                    if out_n.dot(out_o) >= parallel {
                        return Ok(Some(v));
                    }
                }
            }
            // overhanging within the resolution: S standing on O, its foot on N along an edge
            // on O's plane
            for &s in &at {
                if s == o || open.contains(&s) || !share_an_edge(body, s, o) {
                    continue;
                }
                for &n in &at {
                    // N leaves O's plane: a face split from O on its plane is no round
                    if n == o
                        || n == s
                        || open.contains(&n)
                        || !leaves_plane(body, n, on_o, out_o, tol)
                    {
                        continue;
                    }
                    let foot_on_plane = shared_edges(body, s, n)
                        .into_iter()
                        .any(|e| edge_on_plane(body, e, on_o, out_o, tol));
                    if !foot_on_plane {
                        continue;
                    }
                    // N tangent to O there, and S standing on O at an angle: a face tangent to
                    // O there (a round of O's own edge, a blended corner's patch) is no feature
                    // standing on it
                    let (Some(out_s), Some(out_n)) = (normal(s, v)?, normal(n, v)?) else {
                        continue;
                    };
                    if out_n.dot(out_o) >= parallel && out_s.dot(out_o).abs() < parallel {
                        return Ok(Some(v));
                    }
                }
            }
        }
    }
    Ok(None)
}

/// The unit normal of face `f` out of the body at vertex `v` (the pin's
/// `face_normal_at_vertex`); `None` where it is not read (no normal there, or the foot is
/// refused), which the caller takes as not this shape.
fn outward_at(
    body: &Brep,
    f: FaceId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, OffsetError> {
    let Some(at) = body.vertex(v) else {
        return Ok(None);
    };
    match face_normal_at(body, f, at.point(), budget, stop) {
        Ok(n) => Ok(n),
        Err(BodyqError::Cancelled) => Err(OffsetError::Stopped),
        Err(BodyqError::Exhausted { .. }) => Err(OffsetError::Exhausted),
        Err(_) => Ok(None),
    }
}

/// The vertices of face `f`, each once.
fn vertices_of(body: &Brep, f: FaceId) -> Vec<VertexId> {
    let mut out: Vec<VertexId> = body
        .face(f)
        .into_iter()
        .flat_map(|face| face.uses().map(|u| u.start().id()))
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// The faces at vertex `v`, each once, in id order.
fn faces_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = body
        .vertex(v)
        .into_iter()
        .flat_map(|at| at.edges().flat_map(|e| e.fins().map(|fin| fin.face)))
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// The edges faces `a` and `b` share.
fn shared_edges(body: &Brep, a: FaceId, b: FaceId) -> Vec<EdgeId> {
    let mut out: Vec<EdgeId> = body
        .face(a)
        .into_iter()
        .flat_map(|face| face.uses().map(scx_brep::Use::edge))
        .filter(|e| e.fins().any(|fin| fin.face == b))
        .map(scx_brep::Edge::id)
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// Whether faces `a` and `b` share an edge.
fn share_an_edge(body: &Brep, a: FaceId, b: FaceId) -> bool {
    body.face(a).is_some_and(|face| {
        face.uses()
            .any(|u| u.edge().fins().any(|fin| fin.face == b))
    })
}

/// Whether edge `e` lies on the plane through `on` of unit normal `n`, within `tol` or the
/// edge's recorded accuracy, the larger. A point's distance from the plane is linear in the
/// point, so the points whose convex hull holds the edge bound it: the curve's hull points over
/// the edge's interval ([`scx_curve::Curve::hull_points`]: a NURBS curve's control points, a
/// conic piece's ends and tangent corner), which follow the plane at any angle; else the
/// corners of its enclosure ([`scx_curve::Curve::enclose_over`]). `false` for a collapsed edge.
fn edge_on_plane(body: &Brep, e: EdgeId, on: Point3, n: Vec3, tol: Accuracy) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    let tol = tol.max(edge.accuracy().map_or(Accuracy::ZERO, |r| r.acc));
    let (a, b) = (interval.min(), interval.max());
    if let Some((points, err)) = curve.hull_points(a, b) {
        return !points.is_empty() && points_on_plane(points.iter().map(|&p| (p, err)), on, n, tol);
    }
    if a.partial_cmp(&b) != Some(Ordering::Less) {
        return false;
    }
    let bx = curve.enclose_over(a, b);
    let corners = (0..8_u8).map(|c| {
        let pick = |bit: u8, lo: f64, hi: f64| if c & bit == 0 { lo } else { hi };
        let p = Point3::new(
            pick(1, bx.x.lo, bx.x.hi),
            pick(2, bx.y.lo, bx.y.hi),
            pick(4, bx.z.lo, bx.z.hi),
        );
        (p, 0.0)
    });
    points_on_plane(corners, on, n, tol)
}

/// Whether every point of `points`, each with the error bound of its coordinates, is within
/// `tol` of the plane through `on` of unit normal `n`: its distance, plus the point's error
/// along `n`, plus the rounding of the distance (a difference and a three-term dot product,
/// `gamma(4)` of the terms' magnitudes). A NaN is off the plane.
fn points_on_plane(
    mut points: impl Iterator<Item = (Point3, f64)>,
    on: Point3,
    n: Vec3,
    tol: Accuracy,
) -> bool {
    let reach = n.x.abs() + n.y.abs() + n.z.abs();
    points.all(|(p, err)| {
        let d = p - on;
        let rounding =
            gamma(4) * (d.x.abs() * n.x.abs() + d.y.abs() * n.y.abs() + d.z.abs() * n.z.abs());
        tol.covers(Length::from_mm(d.dot(n).abs() + err * reach + rounding))
    })
}

/// Whether face `f` has a vertex off the plane through `on` of unit normal `n` by more than
/// `tol`: a face that leaves the plane, not a piece of it.
fn leaves_plane(body: &Brep, f: FaceId, on: Point3, n: Vec3, tol: Accuracy) -> bool {
    vertices_of(body, f).into_iter().any(|v| {
        body.vertex(v)
            .is_some_and(|at| tol.short_of(Length::from_mm((at.point() - on).dot(n).abs())))
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    fn tol(mm: f64) -> Accuracy {
        Accuracy::of_zone(Length::from_mm(mm))
    }

    /// The pin's `a_line_on_an_oblique_plane_is_on_it_by_its_ends`: the segment from (0, 0, 0)
    /// to (1, 1, 0), by its two ends, lies on the plane x = y, square to the XY plane at 45
    /// degrees (its axis box would reach (1, 0, 0), 1/sqrt(2) off that plane). Moved 0.001 off
    /// the plane it is off by 0.001, outside a tolerance of 1e-6 and inside one of 0.01.
    #[test]
    fn a_line_on_an_oblique_plane_is_on_it_by_its_ends() {
        let n = Vec3::new(1.0, -1.0, 0.0) * core::f64::consts::FRAC_1_SQRT_2;
        let on = Point3::new(0.0, 0.0, 0.0);
        let ends = [
            (Point3::new(0.0, 0.0, 0.0), 0.0),
            (Point3::new(1.0, 1.0, 0.0), 0.0),
        ];
        assert!(points_on_plane(ends.into_iter(), on, n, tol(1e-6)));
        let off = n * 0.001;
        let moved = ends.map(|(p, e)| (p + off, e));
        assert!(!points_on_plane(moved.into_iter(), on, n, tol(1e-6)));
        assert!(points_on_plane(moved.into_iter(), on, n, tol(0.01)));
        // a point's own error counts along the normal
        assert!(!points_on_plane(
            [(Point3::new(0.5, 0.5, 0.0), 1e-6)].into_iter(),
            on,
            n,
            tol(1e-6)
        ));
        // a NaN is off the plane
        assert!(!points_on_plane(
            [(Point3::new(f64::NAN, 0.0, 0.0), 0.0)].into_iter(),
            on,
            n,
            tol(1.0)
        ));
    }

    /// The pin's `a_pyramids_slant_edge_is_on_its_side_faces_plane`, on a block turned 45
    /// degrees about Z: its edge from the origin along (1, 1, 0) lies on the plane x = y, of
    /// normal (1, -1, 0)/sqrt(2), by its line's ends; the edge's axis box reaches (2, 0, 0),
    /// off that plane by sqrt(2). The plane moved 0.001 along its normal misses it.
    #[test]
    fn a_turned_blocks_edge_is_on_an_oblique_plane_by_its_ends() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let d = core::f64::consts::FRAC_1_SQRT_2;
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::new(d, d, 0.0)).unwrap();
        let size = [2.0_f64.sqrt() * 2.0, 1.0, 1.0].map(Length::from_mm);
        let b = scx_make::block(&frame, size, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let tip = Point3::new(2.0, 2.0, 0.0);
        let near = |p: Point3, q: Point3| (p - q).length() < 1e-9;
        let edge = b
            .edges()
            .find(|e| {
                let (s, t) = (e.start().point(), e.end().point());
                let o = Point3::new(0.0, 0.0, 0.0);
                (near(s, o) && near(t, tip)) || (near(s, tip) && near(t, o))
            })
            .unwrap()
            .id();
        let n = Vec3::new(d, -d, 0.0);
        assert!(edge_on_plane(&b, edge, tip, n, tol(1e-6)));
        assert!(!edge_on_plane(&b, edge, tip + n * 0.001, n, tol(1e-6)));
    }
}
