// Written for solidcorex. Apache-2.0.
//! Each face's mesh triangles for a recognised body (research 78 ME6): the triangles a
//! face stands for, when the body was fitted rather than built from the triangles.
//!
//! Each triangle goes to one face, the best by a total order over the faces whose box,
//! widened by the fit's deviation, meets the triangle's:
//! 1. the line of the face's normal at the triangle's centroid is within sixty degrees of
//!    the triangle's (a cap and a wall at a rim are both within the deviation of
//!    the rim's triangles, but only one faces the triangle's way);
//! 2. the centroid's foot on the face's surface is not outside the face;
//! 3. the centroid's distance from the face's surface, smaller first;
//! 4. the face id, smaller first.
//!
//! When no face's widened box meets the triangle, the box is widened four times more,
//! then every face is taken. Each triangle is charged once and each face scored once.

use scx_brep::{Brep, Face, FaceId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::closed::{to_cylinder, to_plane};
use crate::error::MeshError;
use crate::faceted::FaceSource;
use crate::mesh::{TriMesh, TriangleId};
use crate::revolved::Rev;

/// Each face of `body` in face id order with the triangles of `mesh` it stands for,
/// ascending; every triangle is in exactly one face's list.
pub(crate) fn sources(
    mesh: &TriMesh,
    body: &Brep,
    deviation: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceSource>, MeshError> {
    let mut ids: Vec<FaceId> = body.faces().map(Face::id).collect();
    ids.sort_unstable();
    let mut lists: Vec<Vec<TriangleId>> = vec![Vec::new(); ids.len()];
    let positions = mesh.positions();
    for (t, corners) in mesh.triangles().iter().enumerate() {
        stop.check().map_err(|_| MeshError::Stopped)?;
        budget.charge(1).map_err(MeshError::Exhausted)?;
        let [a, b, c] = corners.map(|v| positions.get(v.index()).copied());
        let (Some(a), Some(b), Some(c)) = (a, b, c) else {
            continue;
        };
        let g = Point3::new(
            (a.x + b.x + c.x) / 3.0,
            (a.y + b.y + c.y) / 3.0,
            (a.z + b.z + c.z) / 3.0,
        );
        let n = (b - a).cross(c - a);
        let mut best: Option<(Score, FaceId)> = None;
        for widen in [1.0, 4.0] {
            let Some(e) = Extent3d::hull([a, b, c]) else {
                break;
            };
            let Some(q) = e.expanded(deviation * widen) else {
                break;
            };
            for f in body.faces_meeting(q) {
                budget.charge(1).map_err(MeshError::Exhausted)?;
                best = better(best, score(f, g, n), f.id());
            }
            if best.is_some() {
                break;
            }
        }
        if best.is_none() {
            for f in body.faces() {
                budget.charge(1).map_err(MeshError::Exhausted)?;
                best = better(best, score(f, g, n), f.id());
            }
        }
        let Some((_, id)) = best else {
            continue;
        };
        if let Ok(i) = ids.binary_search(&id)
            && let Some(list) = lists.get_mut(i)
        {
            #[allow(clippy::cast_possible_truncation)]
            list.push(TriangleId(t as u32));
        }
    }
    Ok(ids
        .into_iter()
        .zip(lists)
        .map(|(face, triangles)| FaceSource { face, triangles })
        .collect())
}

/// A face's standing for a triangle, smaller better: the normal disagrees, the foot is
/// outside, the distance from the surface.
#[derive(Clone, Copy, PartialEq, PartialOrd)]
struct Score {
    turned: bool,
    outside: bool,
    distance: f64,
}

fn better(best: Option<(Score, FaceId)>, s: Option<Score>, id: FaceId) -> Option<(Score, FaceId)> {
    let Some(s) = s else {
        return best;
    };
    match best {
        Some((b, bid)) => {
            let order = s
                .turned
                .cmp(&b.turned)
                .then(s.outside.cmp(&b.outside))
                .then(s.distance.total_cmp(&b.distance))
                .then(id.cmp(&bid));
            if order.is_lt() { Some((s, id)) } else { best }
        }
        None => Some((s, id)),
    }
}

/// `f`'s score for the triangle of centroid `g` and (unnormalised) normal `n`; none for a
/// surface the recognised forms do not make.
fn score(f: Face<'_>, g: Point3, n: Vec3) -> Option<Score> {
    let (distance, m, foot) = match f.surface() {
        Surface::Plane(s) => {
            let fr = s.frame();
            let (r, uv) = to_plane(g, fr.origin(), *fr.x(), *fr.y());
            (r.hi, *fr.z(), Point2::new(uv[0], uv[1]))
        }
        Surface::Cylinder(c) => {
            let fr = c.frame();
            let z = *fr.z();
            let (r, _) = to_cylinder(g, fr.origin(), z, c.radius().mm());
            let w = g - fr.origin();
            let radial = w - z * w.dot(z);
            let uv = f.uv_box();
            (r.hi, radial, c.invert(g, uv.as_ref()).foot().at)
        }
        Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {
            let rev = Rev::of(f.surface())?;
            let uv = f.uv_box()?;
            let (distance, _, foot) = rev.nearest(g, 0.0, &uv);
            (distance, rev.normal_line(g), foot)
        }
        _ => return None,
    };
    // Either way: a face's sense is not looked at, only the line of its normal.
    let lengths = n.length() * m.length();
    let turned = !(lengths > 0.0 && n.dot(m).abs() >= 0.5 * lengths);
    let outside = f.contains_uv(foot) == Some(UvSide::Outside);
    Some(Score {
        turned,
        outside,
        distance,
    })
}
