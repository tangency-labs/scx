// Written for solidcorex. Apache-2.0. Ported from solidcore's ops `bead::is_tee` and the kernel's
// `blend/foot_blend/foot_end.rs` (#27600).
//! Whether two faces meet as a T joint or a corner joint ([`is_tee`]): at a T one part's foot
//! ends inside the other part's face, so just past the foot's far side, under that face, lies
//! the other part's material; at a corner the other part ends there too. Read on the parts'
//! exact faces and material: each face's point at the joint and its outward normal there, a
//! probe point in the foot, the ray from it across the foot to the far face, and the point just
//! past that face's foot. Closed form placement ([`foot_probe`], [`past_far_side`]); the reads
//! are scx-bodyq's.

use scx_bodyq::{
    BodyqError, PointClass, classify_point_under, face_contains, face_normal_at, face_uv, pick,
};
use scx_brep::op::Cx;
use scx_brep::{Brep, Entity, EntityKind, FaceId, Region};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::joints::{JointError, check_parts, from_read};
use crate::onward::of_bodyq;

/// How far the T check's probe points stand off the joint's faces at least (mm): well inside
/// any plate a joint joins, and ten times the parts' coincidence where that is more.
pub const TEE_PROBE: f64 = 0.01;

/// How far the probe points stand off the joint's faces: `least` (mm), or ten times the larger
/// of the two parts' `tolerances` where that is more (the pin's `probe_distance`).
fn probe_distance(tolerances: [f64; 2], least: f64) -> f64 {
    let [a, b] = tolerances;
    (10.0 * a.max(b)).max(least)
}

/// A probe into a foot at a joint ([`foot_probe`]).
#[derive(Clone, Copy, Debug, PartialEq)]
struct FootProbe {
    /// A point in the foot, the probe distance off both faces.
    inside: Point3,
    /// The unit direction along the other face across the foot, away from the joint's inside
    /// corner.
    away: Vec3,
}

/// The probe into the foot whose face has the outward normal `nf` at `p`, a point of the
/// joint, against the other face of outward normal `no` there: a point `probe` off both faces,
/// between them, and the way across the foot. `None` where the faces meet flat (no joint to
/// probe).
fn foot_probe(nf: Vec3, no: Vec3, p: Point3, probe: f64) -> Option<FootProbe> {
    let along = nf.cross(no);
    let length = along.length();
    // into the foot: between the other face's outward normal and the foot face's inward one;
    // its length 2 cos(θ / 2) for the angle θ between the faces
    let into = no - nf;
    let spread = into.dot(into);
    if !(length.is_finite() && spread.is_finite()) || length < 1e-9 || spread < 1e-12 {
        return None;
    }
    // along the other face across the joint, away from the inside corner (where `nf` points)
    let away = along.cross(no);
    let sense = if away.dot(nf) > 0.0 { -1.0 } else { 1.0 };
    Some(FootProbe {
        inside: p + into * (2.0 * probe / spread),
        away: away * (sense / length),
    })
}

/// The point just past the far side of the foot `foot` probes, `probe` under the other face
/// (of outward normal `no`): `exit` is where the probe's ray leaves the foot, on its far face
/// of outward normal `n` there. A far face that leans over the other face meets it further on
/// than where the ray left the foot. `None` where the far face runs along the ray.
fn past_far_side(foot: FootProbe, exit: Point3, n: Vec3, no: Vec3, probe: f64) -> Option<Point3> {
    let run = n.dot(foot.away);
    if !run.is_finite() || run.abs() < 1e-9 {
        return None;
    }
    // down the far face to the other face, then `probe` past it and under the other face
    let far_foot = exit - no * probe + foot.away * (probe * n.dot(no) / run);
    Some(far_foot + foot.away * probe - no * probe)
}

/// Whether face `faces[0]` of `parts[0]` and face `faces[1]` of `parts[1]` (one part twice for
/// a joint of one body) meet at `at`, a point of both, as a T joint: one part's foot ends
/// inside the other part's face, either way round (the pin's ops `is_tee`). A point on neither
/// face within `reach`, faces that meet flat, or a read with no answer (no material at the
/// probe, no far face) is no T.
///
/// # Errors
///
/// [`JointError::BadReach`] for a reach that is not finite and above 0; those of
/// [`check_parts`]'s checks (another document, a face a part does not have, one face twice);
/// [`JointError::Unread`] where a face read fails, and the budget's and the stop's.
pub fn is_tee(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    at: Point3,
    reach: Length,
    cx: &mut Cx<'_>,
) -> Result<bool, JointError> {
    let reach = reach.mm();
    if !(reach.is_finite() && reach > 0.0) {
        return Err(JointError::BadReach);
    }
    check_parts(parts, faces, cx)?;
    let [a, b] = parts;
    let [f, g] = faces;
    let (Some(on_f), Some(on_g)) = (
        point_on_face(a, f, at, reach, cx)?,
        point_on_face(b, g, at, reach, cx)?,
    ) else {
        return Ok(false);
    };
    let (Some(nf), Some(ng)) = (normal(a, f, on_f, cx)?, normal(b, g, on_g, cx)?) else {
        return Ok(false);
    };
    let zone = |p: &Brep| p.resolution().zone().mm();
    let probe = probe_distance([zone(a), zone(b)], TEE_PROBE);
    Ok(other_past_foot((a, f), nf, b, ng, on_g, probe, cx)?
        || other_past_foot((b, g), ng, a, nf, on_g, probe, cx)?)
}

fn read(face: FaceId) -> impl Fn(BodyqError) -> JointError {
    move |e| from_read(&of_bodyq(e), face)
}

/// The point of `face` nearest `p` where it lies on the face within `reach`.
fn point_on_face(
    body: &Brep,
    face: FaceId,
    p: Point3,
    reach: f64,
    cx: &Cx<'_>,
) -> Result<Option<Point3>, JointError> {
    let mut budget = cx.budget();
    let foot = face_uv(body, face, p, &mut budget, cx.stop).map_err(read(face))?;
    if foot.gap.mm() > reach {
        return Ok(None);
    }
    let on = face_contains(body, face, foot.point, &mut budget, cx.stop).map_err(read(face))?;
    Ok(on.then_some(foot.point))
}

fn normal(body: &Brep, face: FaceId, p: Point3, cx: &Cx<'_>) -> Result<Option<Vec3>, JointError> {
    let mut budget = cx.budget();
    face_normal_at(body, face, p, &mut budget, cx.stop).map_err(read(face))
}

/// Whether `p` lies in `body`'s material, off its boundary.
fn material_at(body: &Brep, p: Point3, face: FaceId, cx: &mut Cx<'_>) -> Result<bool, JointError> {
    let mut budget = cx.budget();
    cx.rest_on_nets(body);
    let class = classify_point_under(body, p, cx.settings.proofs, &mut budget, cx.stop)
        .map_err(read(face))?;
    Ok(matches!(class, PointClass::In(r) if body.region(r).is_some_and(Region::is_solid)))
}

/// Whether `other`'s material lies past the far side of `foot`'s part, `probe` under `other`'s
/// face, `nf` and `no` the faces' outward normals at `p`: a point in the foot `probe` off both
/// faces and the way across it ([`foot_probe`]); the ray from it finds the foot's far face, and
/// the point `probe` past that face's foot ([`past_far_side`]), under `other`'s face.
fn other_past_foot(
    foot: (&Brep, FaceId),
    nf: Vec3,
    other: &Brep,
    no: Vec3,
    p: Point3,
    probe: f64,
    cx: &mut Cx<'_>,
) -> Result<bool, JointError> {
    let (body, face) = foot;
    let Some(across) = foot_probe(nf, no, p, probe) else {
        return Ok(false);
    };
    if !material_at(body, across.inside, face, cx)? {
        return Ok(false);
    }
    let mut budget = cx.budget();
    let hits = pick(
        body,
        across.inside,
        across.away,
        EntityKind::Face,
        Length::from_mm(0.0),
        &mut budget,
        cx.stop,
    )
    .map_err(read(face))?;
    // the far face: the nearest face the ray crosses ahead of the probe
    let Some((far, exit)) = hits
        .iter()
        .filter(|h| h.depth > 0.0)
        .filter_map(|h| match h.entity {
            Entity::Face(id) => Some((h.depth, id, h.at)),
            _ => None,
        })
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .map(|(_, id, at)| (id, at))
    else {
        return Ok(false);
    };
    let Some(n) = normal(body, far, exit, cx)? else {
        return Ok(false);
    };
    let Some(past) = past_far_side(across, exit, n, no, probe) else {
        return Ok(false);
    };
    material_at(other, past, face, cx)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn near(a: Vec3, b: Vec3) -> bool {
        (a - b).length() < 1e-12
    }

    fn at(a: Point3, b: Point3) -> bool {
        (a - b).length() < 1e-12
    }

    /// A web on a base plate (a T): the probe stands in the web's foot and crosses it; past
    /// its far side, under the plate's top, is the plate (the pin's test).
    #[test]
    fn a_web_on_a_plate_is_probed_across_its_foot() {
        let (nf, no) = (Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let foot = foot_probe(nf, no, Point3::new(45.0, 50.0, 10.0), 0.01).unwrap();
        assert!(at(foot.inside, Point3::new(45.01, 50.0, 10.01)), "{foot:?}");
        assert!(near(foot.away, Vec3::new(1.0, 0.0, 0.0)), "{foot:?}");
        let past = past_far_side(
            foot,
            Point3::new(55.0, 50.0, 10.01),
            Vec3::new(1.0, 0.0, 0.0),
            no,
            0.01,
        );
        assert!(
            at(past.unwrap(), Point3::new(55.01, 50.0, 9.99)),
            "{past:?}"
        );
    }

    #[test]
    fn flat_faces_and_a_far_face_along_the_ray_are_not_probed() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        assert_eq!(foot_probe(up, up, Point3::new(0.0, 0.0, 0.0), 0.01), None);
        let foot = FootProbe {
            inside: Point3::new(0.0, 0.0, 0.0),
            away: Vec3::new(1.0, 0.0, 0.0),
        };
        assert_eq!(
            past_far_side(
                foot,
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                up,
                0.01
            ),
            None
        );
    }

    #[test]
    fn the_probe_distance_is_ten_tolerances_at_least() {
        assert_eq!(probe_distance([1e-6, 1e-5], 0.01), 0.01);
        assert!((probe_distance([0.01, 0.002], 0.01) - 0.1).abs() < 1e-15);
    }
}
