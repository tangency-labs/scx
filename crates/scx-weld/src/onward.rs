// Written for solidcorex. Apache-2.0.
//! The faces a toe runs on onto past a split of its face (the pin's `bead_end::continuing_faces`,
//! `held_on_any` and `FootBlend::onward`, #27211 and #27303): the other pieces of a face split
//! by an imprint or a seam, or of a plate made of two faces. A toe off its own face but on one
//! of them holds, as on a plate in one face; a toe past every piece does not.
//!
//! The pieces are the faces [`scx_bodyq::faces_on_one_surface`] grows from the face across
//! its edges (one surface, the outward side continuing), less those it reaches only by its
//! sampled drop grid: the pin takes a face on only for one definition, or for two planes one
//! within the resolution, and both are certified there. The pin's `RUN_FACES` cap (64 faces)
//! is the caller's budget here, and its `reaching_support` (a split plane's domain grown over
//! the pieces) is not needed: a plane's domain is unbounded in scx.
//!
//! A toe over a hole of its face, or of a face it runs on onto, is on that face (the pin's
//! `hole_loops`, `face_holds_except` and `with_holes`, #29090): a weld is laid over a hole
//! under its toe. [`hole_loops`] says which loops of a face are holes: inner loops, clockwise
//! on the face, every rim edge proved convex all along (the material falling away from the
//! face: a hole through the part, a blind hole, a pocket). A boss standing on the face (a
//! concave rim), a loop round a surface's period (its sense not shown), or a rim not proved
//! either way is no hole and stays in the face's normal check.

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::vector3d::Point3;

use crate::error::{BeadDefect, BeadError};

/// A body query's error on a face the weld already holds: its budget and stop as the weld's,
/// anything else a defect (the face and the point are the weld's own).
pub(crate) fn of_bodyq(e: BodyqError) -> BeadError {
    match e {
        BodyqError::Exhausted { limit } => BeadError::Exhausted(Exhausted { limit }),
        BodyqError::Cancelled => BeadError::Stopped,
        _ => BeadError::Defect(BeadDefect::Station),
    }
}

/// The faces of `body` a toe on `face` may run on onto (the module docs), `face` not among
/// them, in the order they are reached. `body` is only read.
///
/// # Errors
///
/// Budget and stop; a defect where the growth refuses a face of the body.
pub(crate) fn onward(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, BeadError> {
    let grown =
        scx_bodyq::faces_on_one_surface(body, &[face], &[], budget, stop).map_err(of_bodyq)?;
    Ok(grown
        .faces
        .into_iter()
        .filter(|&f| f != face && !grown.sampled.contains(&f))
        .collect())
}

/// Faces, each with its holes ([`hole_loops`], positions in its loops), as [`held_on_any`]
/// reads them (the pin's `FacesWithHoles`).
pub(crate) type FacesWithHoles = Vec<(FaceId, Vec<usize>)>;

/// How far past flat a hole's rim edge must be proved to turn (radians) for its loop to be
/// a hole: the pin's `RIM_FALLS` (`-2e-5`, the part along the face's normal that the wall's
/// binormal stays under, "a thousandth of a degree past flat"), the bound's margin, not a
/// tolerance on the geometry. Here the smooth angle [`convex_along`] proves the rim convex
/// past.
const RIM_FALLS: f64 = 2e-5;

/// The loops of `face` of `body` that are holes (the module docs; the pin's `hole_loops`),
/// by their position in the face's loops. A face of one loop has none (its outline: the
/// pin's `holes_under` reads only faces of more than one loop). A loop is a hole where it
/// runs clockwise on the face ([`scx_brep::LoopRecord::is_outer`] proves `Some(false)`) and
/// [`convex_along`] proves each of its edges convex. The pin proves the rim only where one of
/// its two faces is planar (`rim_falls_away` by `side_along`); [`convex_along`] proves any
/// pair, so a pocket in a curved face whose walls are curved too is a hole here (the pin
/// leaves such a rim not proved, no hole). `body` is only read.
///
/// # Errors
///
/// Budget and stop; a defect for a face the body does not have. A rim edge the proof refuses
/// (more than two faces, no material side, a face it cannot read) is not proved: the loop is
/// no hole, as the pin's "a reading refused or not ported" (no other method is tried).
pub(crate) fn hole_loops(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<usize>, BeadError> {
    let f = body
        .face(face)
        .ok_or(BeadError::Defect(BeadDefect::Station))?;
    if f.loops().len() < 2 {
        return Ok(Vec::new());
    }
    let mut holes = Vec::new();
    'loops: for lp in f.loops() {
        if lp.is_empty() || lp.record().is_outer(f.surface()) != Some(false) {
            continue;
        }
        for u in lp.uses() {
            match convex_along(body, u.edge().id(), RIM_FALLS, budget, stop) {
                Ok(ConvexAlong::Convex) => {}
                Err(e @ (BodyqError::Exhausted { .. } | BodyqError::Cancelled)) => {
                    return Err(of_bodyq(e));
                }
                // a rim edge rising somewhere (a boss), tangent, undecided, or not read: the
                // loop is not proved a hole
                Ok(_) | Err(_) => continue 'loops,
            }
        }
        holes.push(lp.index());
    }
    Ok(holes)
}

/// `faces` of `body`, each with its holes ([`hole_loops`]): read once, for [`held_on_any`] to
/// ask at every point (the pin's `with_holes`).
///
/// # Errors
///
/// Those of [`hole_loops`].
pub(crate) fn with_holes(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FacesWithHoles, BeadError> {
    faces
        .iter()
        .map(|&f| Ok((f, hole_loops(body, f, budget, stop)?)))
        .collect()
}

/// Whether `p` lies on `face` of `body` with its holes `holes` ([`hole_loops`]) left out
/// ([`scx_bodyq::face_contains_except`], the pin's `face_holds_except`): over a hole is on
/// the face. Read first against all the face's loops, then (only for a point off them, where
/// the face has holes) with the holes left out: a hole is inside the face's outline, so
/// leaving it out only adds points, and the answer is the same.
///
/// # Errors
///
/// Budget and stop; a defect where the query refuses the face or the point.
pub(crate) fn on_face_over_holes(
    body: &Brep,
    face: FaceId,
    holes: &[usize],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BeadError> {
    if scx_bodyq::face_contains(body, face, p, budget, stop).map_err(of_bodyq)? {
        return Ok(true);
    }
    if holes.is_empty() {
        return Ok(false);
    }
    scx_bodyq::face_contains_except(body, face, p, holes, budget, stop).map_err(of_bodyq)
}

/// Whether `p` lies on one of `faces` of `body`, its boundary included, each face's holes left
/// out ([`on_face_over_holes`]: a toe over a hole of a face it runs on onto past a split is on
/// that face, #29090), the pin's `held_on_any`.
///
/// # Errors
///
/// Budget and stop; a defect where the query refuses the face or the point.
pub(crate) fn held_on_any(
    body: &Brep,
    faces: &[(FaceId, Vec<usize>)],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BeadError> {
    for (g, holes) in faces {
        if on_face_over_holes(body, *g, holes, p, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{Span, extrude};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_planar::{Region, Segment};
    use scx_surface::Surface;

    fn slab(o: [f64; 3], s: [f64; 3]) -> Brep {
        let d = Document::default();
        let seg = |a: [f64; 2], b: [f64; 2]| Segment::Line {
            start: Point2::new(a[0], a[1]),
            end: Point2::new(b[0], b[1]),
        };
        let r = [[0.0, 0.0], [s[0], 0.0], [s[0], s[1]], [0.0, s[1]]];
        let outer = (0..4).map(|i| seg(r[i], r[(i + 1) % 4])).collect();
        let region = Region::new(outer, Vec::new(), d.resolution()).unwrap();
        let frame = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(s[2]));
        extrude(&region, &frame, span, &mut PlainCx::new().cx(&d))
            .unwrap()
            .body
    }

    fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
        let d = Document::default();
        boolean(a, b, how, &mut PlainCx::new().cx(&d)).unwrap().body
    }

    /// The first face of `body` on a surface `pick` takes.
    fn face(body: &Brep, pick: impl Fn(&Surface) -> bool) -> FaceId {
        body.faces()
            .find(|f| pick(f.surface()))
            .map(scx_brep::Face::id)
            .unwrap()
    }

    fn top(body: &Brep) -> FaceId {
        face(body, |s| match s {
            Surface::Plane(p) => {
                let f = p.frame();
                (f.origin().z - 10.0).abs() < 1e-9 && f.z().as_vec().z.abs() > 0.5
            }
            _ => false,
        })
    }

    fn holes(body: &Brep, f: FaceId) -> Vec<usize> {
        hole_loops(body, f, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// Which loops of a face are holes (#29090): a hole through the base and a pocket in it
    /// are (inner loops, clockwise, every rim edge proved convex all along); a boss standing
    /// on the base is not (its rim is concave), nor is the end circle of a rod's side, which
    /// runs round the cylinder. A toe over the hole is on the face once its holes are left
    /// out, and not before; away from the hole the answer is the same. A dimple in the rod's
    /// side (a ball cut into it), whose rim's convexity the pin cannot prove (neither face
    /// planar), is proved convex here and is a hole: beyond the pin's
    /// `faces_tell_their_holes_from_bosses_and_ends`, which keeps it in the face. A round hole
    /// (a bolt's bore) is one and a stud is none (#35311's lines; the pin reads a rim on a
    /// cylinder from its axis, `cylinder_rim_falls`, scx's edge convexity proves it as any).
    #[test]
    fn faces_tell_their_holes_from_bosses_and_ends() {
        let base = || slab([0.0; 3], [100.0, 100.0, 10.0]);
        let holed = op(
            &base(),
            &slab([40.0, 41.0, -1.0], [4.0, 8.0, 12.0]),
            BooleanOp::Subtract,
        );
        let t = top(&holed);
        let found = holes(&holed, t);
        assert_eq!(found.len(), 1, "a hole");
        let held = |p: [f64; 3], left_out: &[usize]| {
            on_face_over_holes(
                &holed,
                t,
                left_out,
                Point3::new(p[0], p[1], p[2]),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        assert!(!held([42.0, 45.0, 10.0], &[]), "in the hole");
        assert!(held([42.0, 45.0, 10.0], &found), "holes left out");
        for p in [[20.0, 20.0, 10.0], [150.0, 50.0, 10.0]] {
            assert_eq!(held(p, &found), held(p, &[]), "{p:?}");
        }

        let pocketed = op(
            &base(),
            &slab([40.0, 41.0, 5.0], [4.0, 8.0, 6.0]),
            BooleanOp::Subtract,
        );
        assert_eq!(holes(&pocketed, top(&pocketed)).len(), 1, "a pocket");

        let bossed = op(
            &base(),
            &slab([40.0, 41.0, 10.0], [4.0, 8.0, 5.0]),
            BooleanOp::Union,
        );
        assert!(holes(&bossed, top(&bossed)).is_empty(), "a boss is no hole");

        let d = Document::default();
        // round ones (a bolt hole, a stud; the pin's #35311 lines): a rim on a cylinder
        let peg = |z: f64, height: f64| {
            let at = Frame::new(Point3::new(50.0, 50.0, z), Vec3::Z, Vec3::X).unwrap();
            scx_make::cylinder(
                &at,
                Length::from_mm(3.0),
                Length::from_mm(height),
                &mut PlainCx::new().cx(&d),
            )
            .unwrap()
            .body
        };
        let bored = op(&base(), &peg(-1.0, 12.0), BooleanOp::Subtract);
        assert_eq!(holes(&bored, top(&bored)).len(), 1, "a round hole");
        let studded = op(&base(), &peg(10.0, 5.0), BooleanOp::Union);
        assert!(
            holes(&studded, top(&studded)).is_empty(),
            "a stud is no hole"
        );

        let axis = Frame::new(Point3::new(50.0, 50.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let rod = || {
            scx_make::cylinder(
                &axis,
                Length::from_mm(15.0),
                Length::from_mm(50.0),
                &mut PlainCx::new().cx(&d),
            )
            .unwrap()
            .body
        };
        let side = |b: &Brep| face(b, |s| matches!(s, Surface::Cylinder(_)));
        let plain = rod();
        assert!(
            holes(&plain, side(&plain)).is_empty(),
            "a rod's side has none"
        );

        let centre = Frame::new(Point3::new(50.0, 66.0, 30.0), Vec3::Z, Vec3::X).unwrap();
        let ball = scx_make::sphere(&centre, Length::from_mm(4.0), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body;
        let dimpled = op(&rod(), &ball, BooleanOp::Subtract);
        assert_eq!(
            holes(&dimpled, side(&dimpled)).len(),
            1,
            "a dimple in a curved face, proved convex"
        );
    }
}
