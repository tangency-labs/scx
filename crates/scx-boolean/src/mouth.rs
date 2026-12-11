// Written for solidcorex. Apache-2.0.
//! A wall pinched at a tangent section, opened (PF2786, PF2787; Brett's sub-resolution ruling
//! 12-10, clauses (a) and (b)).
//!
//! Where a plane and a cylinder along it, or a plane and a sphere, part by no more than the
//! coincidence at their nearest, stage 4's closed form answers one tangent line or a touch
//! point (the depth rule). Where the selection makes the cell between them a wall of one
//! operand's material between two voids (a hole whose rim comes within the zone of a wall's
//! end, a ball within the zone of a box's face, in a subtraction), that answer closes the
//! wall into an edge of four fins (`BO31b`) or a cavity touching the outside at a point, or
//! refuses it (`PF506`). The exact wall is thinner than the resolution along the line, so it
//! is absent there (clause (a)) and the result is a manifold solid with a mouth (clause (b)):
//! the pair is answered by [`scx_ssi::analytic::opened`] instead, the section where the
//! surfaces part by the zone, whose edges stand the zone off the plane (Measured, as a
//! coincident pair's). The rest of the Boolean reads those curves as it reads any crossing:
//! the pieces between them lie within the zone of each other and are read as one place there
//! ([`crate::classify`]); the plane's pieces the selection leaves out are named and their
//! area recorded as PF2783's films are (`build`).
//!
//! The wall is read for both ways the surfaces could lie (the quadric short of the plane or
//! past it), as the cells either side of the contact ([`crate::guard::slab`]): a wall in one
//! of them is what the depth rule's one answer stands for. A cell of both operands' material
//! (an intersection's lens) is a lump of its own, not a wall, and is left to the guard.

use scx_brep::{EdgeShape, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::Accuracy;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Contact, Intersection};
use scx_surface::{Closed, Surface};

use crate::cells::{Faces, Labels, Membership, Rule};
use crate::classify::material_back;
use crate::error::{BooleanDefect, BooleanError};
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side, surface_foot};
use crate::guard::slab;

/// Which cells a selection makes solid, for the plain operands' four memberships: the part of
/// a [`Rule`] stage 4 reads to open a pinched wall. Only a rule that keeps the boundary alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Pinch {
    solid: [bool; 4],
}

impl Pinch {
    /// The cells `rule` makes solid; `None` for a rule that keeps faces past the boundary
    /// (walls, closures), whose films are faces of their own.
    pub(crate) fn of(rule: &Rule<'_>) -> Option<Self> {
        matches!(rule.faces, Faces::Boundary).then(|| Self {
            solid: [0, 1, 2, 3].map(|b| (rule.solid)(Membership::from_bits(b))),
        })
    }

    fn solid(self, m: Membership) -> bool {
        usize::try_from(m.bits())
            .ok()
            .and_then(|i| self.solid.get(i))
            .copied()
            .unwrap_or(false)
    }
}

/// The tangent contact of a closed-form answer: the middle of its first tangent curve, or its
/// first touch point.
fn tangent_at(answer: &Closed<Intersection>) -> Option<Point3> {
    let Closed::Solved(x) = answer else {
        return None;
    };
    let (Intersection::Pieces { curves, points } | Intersection::Mixed { curves, points, .. }) = x
    else {
        return None;
    };
    curves
        .iter()
        .find(|c| c.contact == Contact::Tangent)
        .map(|c| c.curve.point(c.span.mid()))
        .or_else(|| {
            points
                .iter()
                .find(|p| p.contact == Contact::Tangent)
                .map(|p| p.point)
        })
}

/// Whether the two surfaces are a plane and a cylinder or sphere.
fn plane_and_quadric(a: &Surface, b: &Surface) -> bool {
    let quadric = |s: &Surface| matches!(s, Surface::Cylinder(_) | Surface::Sphere(_));
    matches!((a, b), (Surface::Plane(_), q) | (q, Surface::Plane(_)) if quadric(q))
}

/// Whether the contact of `faces` (`a`'s, then `b`'s) at `at`, a plane and a cylinder or
/// sphere tangent there, pinches a wall between two voids under `pinch` (module docs).
///
/// Its work is nothing for a pair of other kinds, and only the cell labels where no way the
/// surfaces could lie makes a wall (a union, an intersection, a ball on a box's outside);
/// else a foot on each surface, and one edge foot per edge of the two faces.
///
/// # Errors
///
/// The feet's errors; [`BooleanError::Defect`] for a face missing from its operand.
fn pinched_at(
    ops: Operands<'_>,
    pinch: Pinch,
    [fa, fb]: [Face<'_>; 2],
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if !plane_and_quadric(fa.surface(), fb.surface()) {
        return Ok(false);
    }
    let cells = Labels::PLAIN.face_cells(ops.a, fa.id())?;
    let b_back = material_back(ops.b, fb.id())?;
    let walled = |s: f64, toward: bool| {
        let [below, between, above] = slab(Labels::PLAIN, cells, b_back, s, toward);
        pinch.solid(between)
            && between.bits().is_power_of_two()
            && !pinch.solid(below)
            && !pinch.solid(above)
    };
    // The cells first, for each way the surfaces could lie: where none is a wall (a union,
    // an intersection, most subtractions) no foot is taken, as the guard's `lost_sliver`.
    if ![(1.0, true), (1.0, false), (-1.0, true), (-1.0, false)]
        .into_iter()
        .any(|(s, t)| walled(s, t))
    {
        return Ok(false);
    }
    let normal = |face: Face<'_>, side: Side, budget: &mut Budget| {
        let (uv, _, _) = surface_foot(face, side, at, budget, stop)?;
        Ok::<_, BooleanError>(
            face.surface()
                .normal(uv, [Approach::Above; 2])
                .map(scx_num::math::UnitVec3::as_vec),
        )
    };
    let (Some(na), Some(nb)) = (normal(fa, Side::A, budget)?, normal(fb, Side::B, budget)?) else {
        return Ok(false);
    };
    let toward = na.dot(nb) > 0.0;
    // The cell between lies outside the quadric, where the surfaces part both ways from the
    // contact (a wall); inside it, it is the quadric's cap past the plane, a lump of its own.
    // `a`'s surface stands at 0 along `na`, `b`'s at `s`.
    let outside = |s: f64| match (outward(fa.surface(), at), outward(fb.surface(), at)) {
        (Some(out), _) => s * na.dot(out) > 0.0,
        (_, Some(out)) => s * na.dot(out) < 0.0,
        _ => false,
    };
    if !((outside(1.0) && walled(1.0, toward)) || (outside(-1.0) && walled(-1.0, toward))) {
        return Ok(false);
    }
    // At a face's edge the cells there are other faces' too: a round's tangent line on the
    // edge to the flat it rounds into is no wall (a seam, one face either side, is no edge).
    let zone = ops.a.resolution().zone().mm();
    for (face, side) in [(fa, Side::A), (fb, Side::B)] {
        if at_edge(ops, face, side, at, zone, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The direction away from a cylinder's axis or a sphere's centre at `at`; `None` for any
/// other surface (or at the axis or centre).
fn outward(s: &Surface, at: Point3) -> Option<scx_num::vector3d::Vec3> {
    let v = match s {
        Surface::Sphere(k) => at - k.frame().origin(),
        Surface::Cylinder(k) => {
            let z = k.frame().z().as_vec();
            let d = at - k.frame().origin();
            d - z * d.dot(z)
        }
        _ => return None,
    };
    let l = v.length();
    (l > 0.0).then(|| v * (1.0 / l))
}

/// Whether `at` lies within `zone` of an edge of `face` (of `side`) that is no seam.
///
/// Its work is one foot per edge of the face.
fn at_edge(
    ops: Operands<'_>,
    face: Face<'_>,
    side: Side,
    at: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let body = ops.of(side);
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        let Some(edge) = body.edge(u.record().edge) else {
            continue;
        };
        if edge.fins().all(|f| f.face == face.id()) {
            continue;
        }
        if crate::geom::edge_foot(edge, side, at, zone, budget, stop)?
            .is_some_and(|f| f.distance <= zone)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether each line of the mouth `mouth` ends where it leaves the plane's face of `faces`:
/// on a face beside the plane's face across one of its edges, within `reach` of it and inside
/// it, not only on its surface (a trench's floor beside its wall across a concave corner
/// stands on the void's side of the wall's plane, so a line ending there lies the zone past
/// the floor's edge, where the quadric only touches it and nothing would cut its piece).
/// The wall the mouth opens then runs across the plane's face, and its two lines alone bound
/// it (a hole through a wall's end: the lines end on the wall's top and bottom). A line that
/// ends elsewhere leaves the wall's end against a face the mouth does not open: a rod lying in
/// a block, its line ending inside the block's face at the rod's end cap, or a hole whose flat
/// end touches a bore, the lines running past the end's rim where the hole's wall stands. Not
/// opened (the face there would have to stand off by the zone too).
///
/// Its work is one foot per face beside the plane's face per line end.
fn mouth_ends_on_rim(
    ops: Operands<'_>,
    [fa, fb]: [Face<'_>; 2],
    mouth: &Closed<Intersection>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (plane, side) = if matches!(fa.surface(), Surface::Plane(_)) {
        (fa, Side::A)
    } else {
        (fb, Side::B)
    };
    let Closed::Solved(Intersection::Pieces { curves, .. }) = mouth else {
        return Ok(true);
    };
    let body = ops.of(side);
    let mut beside: Vec<FaceId> = plane
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter_map(|u| body.edge(u.record().edge))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|&f| f != plane.id())
        .collect();
    beside.sort_unstable();
    beside.dedup();
    for c in curves
        .iter()
        .filter(|c| matches!(c.curve, scx_curve::Curve::Line(_)))
    {
        for t in [c.span.min(), c.span.max()] {
            let p = c.curve.point(t);
            let mut on = false;
            for &f in &beside {
                let Some(face) = body.face(f) else {
                    continue;
                };
                // On the face, not only its surface: a face beside the plane's across a
                // concave corner (a trench's floor at its wall) stands on the void's side of
                // the plane, so the line's end lies the zone past its edge, where the
                // quadric only touches it and nothing cuts the quadric's piece there.
                let foot = crate::geom::face_foot(face, side, p, budget, stop)?;
                if foot.distance <= reach && foot.side == Some(scx_brep::UvSide::Inside) {
                    on = true;
                    break;
                }
            }
            if !on {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether any tangent contact stage 4 found with no selection in view (`ff`: a tangent
/// section, a touch point, or an edge lying on a face of the other side) pinches a wall
/// between two voids under `pinch`: the stages are then asked again with it, so that pair is
/// answered by its mouth ([`open`]).
///
/// Its work is two feet per tangent contact of a plane and a cylinder or sphere.
///
/// # Errors
///
/// As [`pinched_at`].
pub(crate) fn pinches(
    ops: Operands<'_>,
    ff: &FaceFace,
    pinch: Pinch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let faces = |[a, b]: [FaceId; 2]| -> Result<[Face<'_>; 2], BooleanError> {
        Ok([
            ops.a.face(a).ok_or_else(defect)?,
            ops.b.face(b).ok_or_else(defect)?,
        ])
    };
    let sections = ff
        .sections
        .iter()
        .filter(|s| s.contact == Contact::Tangent)
        .map(|s| (s.faces, s.curve.point(s.t.mid())));
    let touches = ff.touches.iter().map(|t| (t.faces, t.at));
    let mut asked: Vec<([FaceId; 2], Point3)> = sections.chain(touches).collect();
    for l in &ff.lying {
        let Some(edge) = ops.of(l.side).edge(l.edge) else {
            return Err(defect());
        };
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            continue;
        };
        let at = curve.point(l.t.mid());
        for f in edge.fins() {
            let pair = match l.side {
                Side::A => [f.face, l.face],
                Side::B => [l.face, f.face],
            };
            asked.push((pair, at));
        }
    }
    for (pair, at) in asked {
        stop.check()?;
        if pinched_at(ops, pinch, faces(pair)?, at, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `answer`, the closed form for `faces` (`a`'s, then `b`'s) over the windows `uv`, or the
/// pair's opened mouth where its tangent contact pinches a wall between two voids under
/// `pinch` (module docs), with whether it was opened.
///
/// Its work is nothing for an answer with no tangent contact or a pair of other kinds; else a
/// foot on each surface, and the mouth's closed form where the wall is pinched.
///
/// # Errors
///
/// As [`pinched_at`].
pub(crate) fn open(
    ops: Operands<'_>,
    pinch: Pinch,
    faces: [Face<'_>; 2],
    uv: [&Extent2d; 2],
    reach: Accuracy,
    answer: Closed<Intersection>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Closed<Intersection>, bool), BooleanError> {
    let [fa, fb] = faces;
    if !plane_and_quadric(fa.surface(), fb.surface()) {
        return Ok((answer, false));
    }
    let Some(at) = tangent_at(&answer) else {
        return Ok((answer, false));
    };
    if !pinched_at(ops, pinch, faces, at, budget, stop)? {
        return Ok((answer, false));
    }
    // perf: only a pinched pair pays: the mouth's curves are cut, imprinted and proved as
    // any crossing's (a ball in a box less a hair, 7.0M to 14.5M instructions; the box less
    // its inscribed ball, six mouths, 11.8M to 42.3M; the pin 70.8M and 118.9M).
    match analytic::opened(
        fa.surface(),
        uv[0],
        fb.surface(),
        uv[1],
        [reach, reach],
        ops.a.resolution(),
    ) {
        Some(mouth)
            if mouth_ends_on_rim(ops, faces, &mouth, reach.length().mm(), budget, stop)? =>
        {
            Ok((mouth, true))
        }
        _ => Ok((answer, false)),
    }
}

/// Drops from `ff` each edge stage 4 read as lying on a face of the other side where that
/// face and a face beside the edge are a pair it opened: the edge lies inside the mouth (a
/// cylinder's seam on the tangent ruling), no contact of the result.
pub(crate) fn drop_lying(ops: Operands<'_>, ff: &mut FaceFace) {
    if ff.opened.is_empty() {
        return;
    }
    let opened = &ff.opened;
    ff.lying.retain(|l| {
        let Some(edge) = ops.of(l.side).edge(l.edge) else {
            return true;
        };
        !edge.fins().any(|f| {
            let pair = match l.side {
                Side::A => [f.face, l.face],
                Side::B => [l.face, f.face],
            };
            opened.contains(&pair)
        })
    });
}

/// The pair `ff` opened ([`FaceFace::opened`]) whose plane `side`'s face `of` is, where its
/// piece `f` (one the selection leaves out) runs along one of that pair's mouth edges, with an
/// upper bound on the piece's area ([`crate::removed::area_over`] its uv box): the plane's
/// side of the wall the mouth opened (PF2786), which the mouth's edges alone cut there (the
/// quadric's piece may run on past the wall). `None` for any other piece.
///
/// Its work is nothing where `ff` opened no pair; else a walk over the piece's boundary uses.
pub(crate) fn opened_piece(
    ff: &FaceFace,
    m: &crate::imprint::Imprint,
    side: Side,
    of: FaceId,
    f: FaceId,
) -> Option<([FaceId; 2], f64)> {
    if ff.opened.is_empty() {
        return None;
    }
    let face = m.draft.face(f)?;
    let pair = *ff.opened.iter().find(|p| match side {
        Side::A => p[0] == of,
        Side::B => p[1] == of,
    })?;
    if !matches!(face.surface(), Surface::Plane(_)) {
        return None;
    }
    let edges: Vec<scx_brep::EdgeId> = ff
        .sections
        .iter()
        .zip(&m.sections)
        .filter(|(s, _)| s.faces == pair)
        .map(|(_, &e)| e)
        .collect();
    let along = face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .any(|u| edges.contains(&u.record().edge));
    let area = face.uv_box().map_or(f64::INFINITY, |b| {
        crate::removed::area_over(face.surface(), b)
    });
    along.then_some((pair, area))
}
