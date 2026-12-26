// Written for solidcorex. Apache-2.0.
//! The support change (row `PF2`, #19092; the pin's `blend_corner/support_ball.rs`,
//! `classify_support_ball`, `place_support_ball_vertices`, `support_ball_edge_geom` and
//! `create_support_ball_patches`): three equal convex rounds at a vertex of four faces, the
//! fourth edge there not blended, a straight tangent seam between a plane W and a cylinder Y.
//! Round `B_W` rolls on the floor G (a plane square to Y's axis) and W, round `B_G` on G and
//! the face H, round `B_Y` on H and Y. `B_W`'s rails on G and on `B_G`'s run apart, so the
//! rounds' rails on G never cross: the ball rolling on G and W rolls on across the seam onto
//! Y, on G and Y, until it touches H too. There one ball touches G, H and Y.
//!
//! **The faces.** `B_W` ends square at the seam, on its section through the seam's line (the
//! ball `C0`); from there the ball, touching G and Y, sweeps a torus about Y's axis (major
//! radius the centre's distance from the axis, minor radius the rounds'), up to the ball `C`
//! that touches G, H and Y. `B_G` and `B_Y` end on their sections through `C`, and the
//! sphere about `C` closes the triangle between its contacts with G, H and Y. Two faces, both
//! exact: the torus meets G and Y on circles about the axis (new edges on them), and the
//! sphere on the tube's circle through `C`.
//!
//! **Where** ([`takes`], the pin's conditions): the three rounds equal convex ball rounds; W
//! and Y the faces of the one other edge, a plane and a cylinder wider than the ball; G (the
//! face of `B_W` besides W) a plane square to Y's axis and H (the face of `B_Y` besides Y) a
//! plane; the seam along the axis, W tangent to Y there; `C` behind the seam from `B_W`'s
//! edge, on the same section of the axis as `C0`; and each of the five contacts inside its
//! face's trim or on its edges (the pin's `contact_in_face`), not past them.

use scx_brep::{Brep, EdgeId, FaceId, FaceSide, UvSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, pcurve_of};

use super::{
    At, Contact, CornerError, CornerFace, FaceEnd, Seam, SidesFrom, arc, ball_round, bend_of,
    ends_at, equal_sizes, face_at, rib_on, size_of, sphere_on,
};
use crate::{Bend, BlendAsk, Corner, CornerKind, Plan};

/// The largest sine between directions the classification holds parallel (the floor's
/// normal and the axis, the seam and the axis, the wall's normal and the cylinder's): the
/// pin's `min(max(tangency, 1e-9), 1e-3)`, its cap at the corner's tangency of 10 degrees.
const ALIGNED: f64 = 1e-3;

/// The ring at the vertex: its four faces and three rounds.
#[derive(Debug, Clone, Copy)]
struct Ring {
    /// G, the plane square to the axis the torus rolls on.
    floor: FaceId,
    /// H, the face between `B_G` and `B_Y`.
    between: FaceId,
    /// W, the plane running tangent into the cylinder along the seam.
    wall: FaceId,
    /// Y, the cylinder.
    cylinder: FaceId,
    /// `B_W`, `B_G` and `B_Y`'s edges.
    rounds: [EdgeId; 3],
}

/// The balls in closed form.
#[derive(Debug, Clone, Copy)]
struct Balls {
    r: f64,
    /// The torus's centre: where the balls' centres' plane meets the axis.
    origin: Point3,
    /// The cylinder's unit axis.
    axis: Vec3,
    /// The centres' distance from the axis.
    major: f64,
    /// `C0`, `B_W`'s ball on its section through the seam's line.
    seam_centre: Point3,
    seam_on_floor: Point3,
    seam_on_wall: Point3,
    /// `C`, the ball touching G, H and Y.
    centre: Point3,
    on_floor: Point3,
    on_between: Point3,
    on_cylinder: Point3,
}

/// Whether the corner is the support change (module docs).
pub(super) fn takes(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    classify(body, plan, asks, corner).is_some()
}

/// The unit normal of a face's plane, out of its material; `None` for another surface or a
/// face with material on both sides or neither.
fn plane_out(body: &Brep, face: FaceId) -> Option<(Point3, Vec3)> {
    let f = body.face(face)?;
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    let n = Vec3::from(p.frame().z());
    Some((p.frame().origin(), n * out_sign(body, face)?))
}

/// `1` where the face's front is out of its material, `-1` where its back is.
fn out_sign(body: &Brep, face: FaceId) -> Option<f64> {
    let f = body.face(face)?;
    let solid = |side: FaceSide| f.shell(side).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => Some(1.0),
        (true, false) => Some(-1.0),
        _ => None,
    }
}

/// The two faces of `e`, sorted; `None` where it has not two.
fn faces_of(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let mut f: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    f.sort_unstable();
    f.dedup();
    f.try_into().ok()
}

/// Whether `p`, on `face`'s surface (a plane or a cylinder here), lies in the face's
/// region or on its edges, not past them (the pin's `contact_in_face`); `false` where the
/// region's side of it does not show.
fn contact_in_face(body: &Brep, face: FaceId, p: Point3) -> bool {
    let Some(f) = body.face(face) else {
        return false;
    };
    // an analytic surface's foot is its closed form: no budget is charged, no stop polled
    let foot = f.surface().invert(
        p,
        None,
        f.uv_box().as_ref(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    foot.is_ok_and(|x| {
        matches!(
            f.contains_uv(x.foot().at),
            Some(UvSide::Inside | UvSide::Near)
        )
    })
}

/// The part of `v` square to the unit `axis`.
fn across(v: Vec3, axis: Vec3) -> Vec3 {
    v - axis * v.dot(axis)
}

/// The ring and its balls where the corner is the support change (module docs).
#[allow(clippy::too_many_lines)] // one classification, its steps in turn, as the pin's
fn classify(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<(Ring, Balls)> {
    let CornerKind::Meet {
        bend: Some(Bend::Convex),
    } = corner.kind()
    else {
        return None;
    };
    let (blended, [seam]) = (corner.blended(), corner.others()) else {
        return None;
    };
    let blended: &[EdgeId; 3] = blended.try_into().ok()?;
    if !blended
        .iter()
        .all(|&e| ball_round(plan, asks, e) && bend_of(plan, e) == Some(Bend::Convex))
        || !equal_sizes(plan, asks, blended)
    {
        return None;
    }
    let r = size_of(plan, asks, blended[0])?.mm();
    let tol = body.resolution().approx().mm();
    if !(r > tol) {
        return None;
    }
    // W and Y, the seam's faces: a plane and a cylinder
    let [a, b] = faces_of(body, *seam)?;
    let is_cylinder = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Cylinder(_)))
    };
    let (wall, cylinder) = match (is_cylinder(a), is_cylinder(b)) {
        (false, true) => (a, b),
        (true, false) => (b, a),
        _ => return None,
    };
    // B_W on W, its other face G; B_Y on Y, its other face H; B_G on G and H
    let on = |f: FaceId| -> Option<(EdgeId, FaceId)> {
        let mut found = blended.iter().filter_map(|&e| {
            let pair = faces_of(body, e)?;
            pair.contains(&f)
                .then(|| (e, if pair[0] == f { pair[1] } else { pair[0] }))
        });
        let one = found.next()?;
        found.next().is_none().then_some(one)
    };
    let (b_w, floor) = on(wall)?;
    let (b_y, between) = on(cylinder)?;
    let b_g = *blended.iter().find(|&&e| e != b_w && e != b_y)?;
    let pair = faces_of(body, b_g)?;
    if !(pair.contains(&floor) && pair.contains(&between)) || floor == between {
        return None;
    }
    // G, H and W planes, Y a cylinder wider than the ball
    let (_, n_floor) = plane_out(body, floor)?;
    let (_, n_between) = plane_out(body, between)?;
    let (_, n_wall) = plane_out(body, wall)?;
    let Surface::Cylinder(cyl) = body.face(cylinder)?.surface() else {
        return None;
    };
    let big_r = cyl.radius().mm();
    if !(big_r > r + tol) {
        return None;
    }
    let axis = Vec3::from(cyl.frame().z());
    let axis_point = cyl.frame().origin();
    // the cylinder's normal out of the material away from its axis (+1) or toward it (-1)
    let cylinder_out = cyl.sense().sign() * out_sign(body, cylinder)?;
    // G square to the axis
    if n_floor.cross(axis).length() > ALIGNED {
        return None;
    }
    // the seam: along the axis, on the cylinder, W tangent to Y there
    let v = corner.vertex();
    let at = body.vertex(v)?.point();
    let along_seam = crate::runout::leaving(body, *seam, v)?;
    if along_seam.cross(axis).length() > ALIGNED {
        return None;
    }
    let radial = across(at - axis_point, axis);
    if (radial.length() - big_r).abs() > tol {
        return None;
    }
    let radial = radial.normalized()?.as_vec();
    if (n_wall - radial * cylinder_out).length() > ALIGNED {
        return None;
    }
    let major = big_r - cylinder_out * r;
    if !(major > tol) {
        return None;
    }
    // C0: B_W's ball on its section through the seam's line
    let seam_centre = at - n_floor * r - n_wall * r;
    let seam_foot = axis_point + axis * (seam_centre - axis_point).dot(axis);
    if (seam_centre.distance(seam_foot) - major).abs() > tol {
        return None;
    }
    // C: on G's and H's offsets (their line) at the major radius from the axis, behind the
    // seam from B_W's edge
    let g = n_floor.dot(n_between);
    if !(1.0 + g > f64::EPSILON) {
        return None;
    }
    let dir = n_floor.cross(n_between).normalized()?.as_vec();
    let on_line = at - (n_floor + n_between) * (r / (1.0 + g));
    let w = across(on_line - axis_point, axis);
    let d = across(dir, axis);
    let (qa, qb, qc) = (d.dot(d), 2.0 * w.dot(d), w.dot(w) - major * major);
    if !(qa > f64::EPSILON) {
        return None;
    }
    let disc = qb * qb - 4.0 * qa * qc;
    if !(disc >= 0.0) {
        return None;
    }
    let root = disc.sqrt();
    let along_wall = crate::runout::leaving(body, b_w, v)?;
    let mut best: Option<Point3> = None;
    for t in [(-qb - root) / (2.0 * qa), (-qb + root) / (2.0 * qa)] {
        let c = on_line + dir * t;
        if (c - at).dot(along_wall) >= -tol {
            continue;
        }
        if best.is_none_or(|p| c.distance(at) < p.distance(at)) {
            best = Some(c);
        }
    }
    let centre = best?;
    let foot = axis_point + axis * (centre - axis_point).dot(axis);
    if foot.distance(seam_foot) > tol {
        return None;
    }
    let out = across(centre - foot, axis).normalized()?.as_vec();
    let on_cylinder = foot + out * big_r;
    let (on_floor, on_between) = (centre + n_floor * r, centre + n_between * r);
    let (seam_on_floor, seam_on_wall) = (seam_centre + n_floor * r, seam_centre + n_wall * r);
    let inside = [
        (floor, on_floor),
        (floor, seam_on_floor),
        (between, on_between),
        (wall, seam_on_wall),
        (cylinder, on_cylinder),
    ];
    if !inside.iter().all(|&(f, p)| contact_in_face(body, f, p)) {
        return None;
    }
    let balls = Balls {
        r,
        origin: seam_foot,
        axis,
        major,
        seam_centre,
        seam_on_floor,
        seam_on_wall,
        centre,
        on_floor,
        on_between,
        on_cylinder,
    };
    let ring = Ring {
        floor,
        between,
        wall,
        cylinder,
        rounds: [b_w, b_g, b_y],
    };
    Some((ring, balls))
}

/// Solves the corner at `v` where it is the support change: trims each round's rails at its
/// ball's contacts, ends `B_W` on its arc of `C0`'s ball and `B_G`, `B_Y` on theirs of `C`'s,
/// and gives the torus between `C0` and `C` and the sphere about `C` (module docs). `None`
/// where the corner is not the support change.
///
/// # Errors
///
/// [`CornerError::Apart`] where a rail's run passes its contact by more than `reach`;
/// [`CornerError::Shape`] where the torus is not a ring torus (its major radius at most the
/// ball's) or turns a half turn or more; those of the trims and of the ribs.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(super) fn solve(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<crate::BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<CornerFace>>, CornerError> {
    let corner = plan.corners().iter().find(|c| c.vertex() == v);
    let Some((ring, balls)) = corner.and_then(|c| classify(body, plan, asks, c)) else {
        return Ok(None);
    };
    let at: Vec<At> = ends_at(all, v);
    if at.len() != 3 {
        return Err(CornerError::Faces);
    }
    // each round's face end, by its edge, and the contact each of its rails is trimmed to
    let contact = |f: FaceId, round: usize| -> Result<Point3, CornerError> {
        Ok(match (round, f) {
            (0, f) if f == ring.floor => balls.seam_on_floor,
            (0, f) if f == ring.wall => balls.seam_on_wall,
            (_, f) if f == ring.floor => balls.on_floor,
            (_, f) if f == ring.between => balls.on_between,
            (_, f) if f == ring.cylinder => balls.on_cylinder,
            _ => return Err(CornerError::Faces),
        })
    };
    let mut of = [None; 3];
    for &x in &at {
        let e = face_at(all, x)?.at_vertex(body, v);
        let k = ring
            .rounds
            .iter()
            .position(|&g| g == e)
            .ok_or(CornerError::Faces)?;
        *of.get_mut(k).ok_or(CornerError::Faces)? = Some(x);
    }
    let [Some(x_w), Some(x_g), Some(x_y)] = of else {
        return Err(CornerError::Faces);
    };
    let slot_of = |x: At| at.iter().position(|&y| y == x).ok_or(CornerError::Faces);
    let (r, c0, c) = (balls.r, balls.seam_centre, balls.centre);
    // the torus about the axis, its seam opposite the swept patch
    let (w0, w1) = (
        across(c0 - balls.origin, balls.axis),
        across(c - balls.origin, balls.axis),
    );
    let mid = w0.normalized().ok_or(CornerError::Shape)?.as_vec()
        + w1.normalized().ok_or(CornerError::Shape)?.as_vec();
    let frame = Frame::new(balls.origin, balls.axis, -mid).ok_or(CornerError::Shape)?;
    let torus = Surface::Torus(
        scx_surface::Torus::new(
            frame,
            Length::from_mm(balls.major),
            Length::from_mm(r),
            Sense::Forward,
        )
        .map_err(|_| CornerError::Shape)?,
    );
    let sphere = sphere_on(
        c,
        r,
        &[
            balls.on_between - c,
            balls.on_floor - c,
            balls.on_cylinder - c,
        ],
    )?;
    let mut torus_ribs = Vec::with_capacity(2);
    let mut sphere_ribs = Vec::with_capacity(3);
    // trim each round's rails at its contacts, and end it on its arc of its ball
    for (k, x) in [(0, x_w), (1, x_g), (2, x_y)] {
        let slot = slot_of(x)?;
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let net = f.exact.is_none();
        let ends = [contact(f.rails[0].face, k)?, contact(f.rails[1].face, k)?];
        for (rail, want) in f.rails.iter_mut().zip(ends) {
            if net {
                crate::turn::trim_net_to(body, rail, x.2, want, reach, res, edge, budget, stop)?;
            } else {
                crate::turn::trim_exact_to(
                    body, &surface, rail, x.2, want, reach, res, edge, budget, stop,
                )?;
            }
        }
        let (centre, on) = if k == 0 { (c0, &torus) } else { (c, &sphere) };
        let normal = (ends[0] - centre)
            .cross(ends[1] - centre)
            .normalized()
            .ok_or(CornerError::Shape)?
            .as_vec();
        let (curve, over) = arc(centre, normal, r, ends[0], ends[1])?;
        let on_corner = pcurve_of(&curve, on, over, res).map_err(CornerError::Pcurve)?;
        if k == 0 {
            torus_ribs.push((slot, on_corner));
        } else {
            sphere_ribs.push((slot, on_corner));
        }
        let rib = if net {
            crate::turn::rib_on_net(f, &curve, over, res, budget, stop)?
        } else {
            rib_on(f, &curve, over, res)?
        };
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib,
            };
        }
    }
    // the rib the torus and the sphere share: the tube's circle through C, between its
    // contacts with G and Y
    let n = at.len();
    let tube = balls
        .axis
        .cross(c - balls.origin)
        .normalized()
        .ok_or(CornerError::Shape)?
        .as_vec();
    let (curve, over) = arc(c, tube, r, balls.on_floor, balls.on_cylinder)?;
    torus_ribs.push((
        n,
        pcurve_of(&curve, &torus, over, res).map_err(CornerError::Pcurve)?,
    ));
    sphere_ribs.push((
        n,
        pcurve_of(&curve, &sphere, over, res).map_err(CornerError::Pcurve)?,
    ));
    let seams = vec![Seam {
        slot: n,
        curve,
        over,
    }];
    // the torus's contacts: with G from C0's foot to C's, with Y from C's to the seam's
    let mut contacts = Vec::with_capacity(2);
    for (g, a, b) in [
        (ring.floor, balls.seam_on_floor, balls.on_floor),
        (ring.cylinder, balls.on_cylinder, balls.seam_on_wall),
    ] {
        let (curve, over) = about_axis(&balls, a, b)?;
        let support = body.face(g).ok_or(CornerError::Faces)?.surface();
        contacts.push(Contact {
            on_face_stands: None,
            face: g,
            on_corner: pcurve_of(&curve, &torus, over, res).map_err(CornerError::Pcurve)?,
            on_face: pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?,
            curve,
            over,
        });
    }
    Ok(Some(vec![
        CornerFace {
            vertex: v,
            surface: sphere,
            ribs: sphere_ribs,
            like: x_g,
            sides: SidesFrom::Rib,
            contacts: Vec::new(),
            seams,
            pole: false,
        },
        CornerFace {
            vertex: v,
            surface: torus,
            ribs: torus_ribs,
            like: x_w,
            sides: SidesFrom::Rib,
            contacts,
            seams: Vec::new(),
            pole: false,
        },
    ]))
}

/// The circle about the axis from `a` to `b` (both on one section of it, at one distance),
/// the short way round.
fn about_axis(balls: &Balls, a: Point3, b: Point3) -> Result<(Curve, Extent1d), CornerError> {
    let centre = balls.origin + balls.axis * (a - balls.origin).dot(balls.axis);
    let radius = (a - centre).length();
    arc(centre, balls.axis, radius, a, b)
}
