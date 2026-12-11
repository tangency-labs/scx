// Written for solidcorex. Apache-2.0.
//! [`fillet_crossing`]: the round between two sheets that cross, on the sides chosen.

use scx_boolean::{Cut, imprint_curves};
use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::planar_chart::PlanarTensor;
use scx_surface::blend::{Section, Size};
use scx_surface::{Plane, Surface};

use super::error::{
    SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, refused, unsupported,
};
use super::fillet::{FilletSheets, fillet_sheets};
use super::trim::keep_faces;

/// Which side of the other sheet's plane a sheet's kept part lies on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SheetSide {
    /// The side the other plane's normal points to.
    Front,
    /// The other side.
    Back,
}

/// Two crossing sheets cut on their crossing, the parts kept, and the round between those.
#[derive(Debug, Clone)]
pub struct FilletCrossing {
    /// The part of each sheet kept, cut on the crossing line, before the round.
    pub parts: [Brep; 2],
    /// The round between the parts and the parts cut back to it.
    pub fillet: FilletSheets,
}

/// The round of `size` and `section` between one-face plane sheets `a` and `b` that cross (a
/// NURBS sheet whose net is proved planar is its plane, [`planar`]): each is cut
/// on the line of the two planes, the part of `a` on `sides[0]` of `b`'s plane and the part
/// of `b` on `sides[1]` of `a`'s plane kept, and the two parts rounded along the edge the cut
/// gave both ([`fillet_sheets`]).
///
/// # Errors
///
/// - [`SheetBlendRefusal::NotOneFace`], [`SheetBlendRefusal::NotSheet`];
/// - [`SheetBlendUnsupported::NurbsSheet`] for a NURBS sheet that is not proved planar (its
///   crossing is the NURBS surface-surface intersection's, SM9),
///   [`SheetBlendUnsupported::CurvedImprint`] for another curved one;
/// - [`SheetBlendRefusal::NoCrossing`] for parallel planes or a line that misses a sheet;
/// - [`SheetBlendRefusal::NoSharedEdge`] when the parts' cut edges are not the same stretch
///   of the line (the sheets cross over different spans);
/// - as [`fillet_sheets`].
pub fn fillet_crossing(
    a: &Brep,
    b: &Brep,
    sides: [SheetSide; 2],
    size: Size,
    section: Section,
    cx: &mut Cx<'_>,
) -> Result<FilletCrossing, SheetBlendError> {
    let mut planes = Vec::with_capacity(2);
    for (operand, s) in [a, b].into_iter().enumerate() {
        if s.regions().any(scx_brep::Region::is_solid) {
            return Err(refused(SheetBlendRefusal::NotSheet { operand }));
        }
        let mut faces = s.faces();
        let (Some(f), None) = (faces.next(), faces.next()) else {
            return Err(refused(SheetBlendRefusal::NotOneFace { operand }));
        };
        match f.surface() {
            Surface::Plane(p) => planes.push((f.id(), *p, None)),
            Surface::Nurbs(n) => {
                let plane = f
                    .uv_box()
                    .and_then(|b| planar(n, b))
                    .ok_or(unsupported(SheetBlendUnsupported::NurbsSheet))?;
                planes.push((
                    f.id(),
                    plane,
                    Some(corners(Some((f.surface(), f.uv_box())))),
                ));
            }
            _ => return Err(unsupported(SheetBlendUnsupported::CurvedImprint)),
        }
    }
    let [(fa, pa, ref ra), (fb, pb, ref rb)] = planes[..] else {
        return Err(SheetBlendError::Defect { why: "two planes" });
    };
    let line = crossing(&pa, &pb).ok_or(refused(SheetBlendRefusal::NoCrossing))?;
    let part = |body: &Brep,
                f: FaceId,
                corners: Option<&Vec<Point3>>,
                other: &Plane,
                side: SheetSide,
                cx: &mut Cx<'_>| {
        // On a plane the line is cut where the face ends; on a NURBS face over its stretch
        // between the face's corners (a curved surface reads no whole line).
        let cut = match corners {
            None => Cut::whole(Curve::Line(line)),
            Some(c) => Cut::over(
                Curve::Line(line),
                span(&line, c).ok_or(refused(SheetBlendRefusal::NoCrossing))?,
            ),
        };
        let done = imprint_curves(body, f, &[cut], cx)?;
        if done.regions.len() < 2 {
            return Err(refused(SheetBlendRefusal::NoCrossing));
        }
        let o = other.frame().origin();
        let n = Vec3::from(other.frame().z());
        let front = |q: Point3| (q - o).dot(n) > 0.0;
        let gone: Vec<FaceId> = done
            .regions
            .iter()
            .filter(|r| front(r.inside) != (side == SheetSide::Front))
            .map(|r| r.face)
            .collect();
        keep_faces(&done.done.body, &gone, *cx.doc)
    };
    let parts = [
        part(a, fa, ra.as_ref(), &pb, sides[0], cx)?,
        part(b, fb, rb.as_ref(), &pa, sides[1], cx)?,
    ];
    let fillet = fillet_sheets(&parts[0], &parts[1], size, section, cx)?;
    Ok(FilletCrossing { parts, fillet })
}

/// The line the planes `a` and `b` share, through the point nearest `a`'s origin; `None`
/// when they are parallel.
fn crossing(a: &Plane, b: &Plane) -> Option<Line> {
    let (na, nb) = (Vec3::from(a.frame().z()), Vec3::from(b.frame().z()));
    let d = na.cross(nb);
    let dd = d.length_squared();
    if dd.is_nan() || dd <= f64::EPSILON * f64::EPSILON {
        return None;
    }
    // The point on both planes nearest the origin of `a`: `x = p_a + s na + t nb` solved for
    // the two plane equations (unit normals, so `na . na = nb . nb = 1`).
    let pa = a.frame().origin();
    let hb = (b.frame().origin() - pa).dot(nb);
    let c = na.dot(nb);
    // s + c t = 0, c s + t = hb
    let det = 1.0 - c * c;
    let (s, t) = (-c * hb / det, hb / det);
    Line::new(pa + na * s + nb * t, d).ok()
}

/// The plane a NURBS sheet's face lies in, where its net over the face's uv box is proved
/// to lie in one ([`PlanarTensor::of`]): its frame at the box's middle, the normal the
/// surface's own (`S_u x S_v`).
pub(super) fn planar(n: &NurbsSurface<3>, uv: Extent2d) -> Option<Plane> {
    let (u, v) = (uv.x_interval(), uv.y_interval());
    let chart = PlanarTensor::of(n, [[u.min(), u.max()], [v.min(), v.max()]])?;
    let normal = Vec3::from(chart.u).cross(Vec3::from(chart.v));
    Frame::new(chart.origin, normal, Vec3::from(chart.u)).map(Plane::new)
}

/// The corners of a face's uv box on its surface.
pub(super) fn corners(face: Option<(&Surface, Option<Extent2d>)>) -> Vec<Point3> {
    let Some((s, Some(b))) = face else {
        return Vec::new();
    };
    let (u, v) = (b.x_interval(), b.y_interval());
    [
        (u.min(), v.min()),
        (u.max(), v.min()),
        (u.min(), v.max()),
        (u.max(), v.max()),
    ]
    .into_iter()
    .map(|(x, y)| s.point(Point2::new(x, y)))
    .collect()
}

/// The stretch of `line` between the feet of `corners` on it.
pub(super) fn span(line: &Line, corners: &[Point3]) -> Option<Extent1d> {
    let d = line.direction();
    let at = |p: Point3| (p - line.origin()).dot(d) / d.dot(d);
    let (lo, hi) = corners
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &p| {
            (lo.min(at(p)), hi.max(at(p)))
        });
    Extent1d::new(lo, hi)
}
