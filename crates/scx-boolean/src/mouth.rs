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
//! The mouth closes wherever its lines cross a boundary edge of either face: a face beside
//! the plane's, the quadric face's end rim (a rod lying in a block), or the plane face's own
//! rim (a hole whose flat end touches a bore). The edge's stretch between the lines lies
//! within the zone of the other face and bounds the opening there (PF2887). An opening that
//! leaves solids sharing nothing splits the body, and is refused by the guard (clause (c),
//! PF2784), but for an exact line touch whose line is the sole link between the material
//! either side (a trough touching a block's bottom along its whole length, a disc tangent to
//! a block's side from inside, cut through it: two posts meeting only along the line). That
//! wall is no wall: the exact result is two solids sharing the line, the edge of four fins
//! (D5, the pin's answer), kept as the tangent answer ([`sole_links`], `PF3057`; ruling B of
//! 12-12). Stage 4 keeps every exact touch it would open at its tangent answer on a first
//! pass; the line is read on that arrangement before any mouth is cut, and only the touches
//! that are no sole link are opened, stages 4 to 6 again.
//!
//! A union's crevice is the wall's twin (PF2957, Brett's Q4-A 12-11): where a cylinder lies
//! along a plane within the zone, each solid on its own side, the cell between them is a void
//! thinner than the resolution between two solids, which clause (a) closes. The same mouth
//! answers the pair: between its lines the two faces lie within the zone of each other, are
//! read as one place facing each other and go, and the solids join along the lines into one
//! (the exact union's lens inside, the crevice about it closed; its area recorded as closed).
//! Gaps strictly under the zone, exact touches and overlaps up to the tolerance alike, as the
//! mouth reads them. A ball's touch is the point weld's ([`crate::weld`]), not this.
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

use std::collections::{BTreeMap, BTreeSet};

use crate::cells::{Faces, Labels, Membership, Rule};
use crate::classify::{Classes, material_back};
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

    /// Whether the selection is a union's: both operands alone and both together solid, so it
    /// welds the touches where the operands overlap under the resolution ([`crate::weld`],
    /// PF2785).
    pub(crate) fn unites(self) -> bool {
        [Membership::A, Membership::B, Membership::BOTH]
            .into_iter()
            .all(|m| self.solid(m))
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

/// What the contact of `faces` (`a`'s, then `b`'s) at `at`, a plane and a cylinder or sphere
/// tangent there, pinches under `pinch` (module docs): a wall between two voids, a union's
/// crevice, or nothing (`None`).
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
) -> Result<Option<Pinched>, BooleanError> {
    if !plane_and_quadric(fa.surface(), fb.surface()) {
        return Ok(None);
    }
    let cells = Labels::PLAIN.face_cells(ops.a, fa.id())?;
    let b_back = material_back(ops.b, fb.id())?;
    // PF2957: a union's crevice along a cylinder's line on a plane (a void between two solids,
    // thinner than the resolution) is the wall's twin: closed along the same mouth.
    // perf: a closed crevice pays the mouth's meet as an opened wall does: the line-join union
    // is 4.4-4.6x main's four-fin answer, 0.5x the pin's (88, PF2957 slice 1).
    let line = matches!(fa.surface(), Surface::Cylinder(_))
        || matches!(fb.surface(), Surface::Cylinder(_));
    let walled = |s: f64, toward: bool| {
        let [below, between, above] = slab(Labels::PLAIN, cells, b_back, s, toward);
        let wall = pinch.solid(between)
            && between.bits().is_power_of_two()
            && !pinch.solid(below)
            && !pinch.solid(above);
        let crevice = line
            && pinch.unites()
            && !pinch.solid(between)
            && pinch.solid(below)
            && pinch.solid(above);
        if wall {
            Some(Pinched::Wall)
        } else {
            crevice.then_some(Pinched::Crevice)
        }
    };
    // The cells first, for each way the surfaces could lie: where none is a wall (a union,
    // an intersection, most subtractions) no foot is taken, as the guard's `lost_sliver`.
    if ![(1.0, true), (1.0, false), (-1.0, true), (-1.0, false)]
        .into_iter()
        .any(|(s, t)| walled(s, t).is_some())
    {
        return Ok(None);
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
        return Ok(None);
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
    let Some(kind) = [1.0, -1.0]
        .into_iter()
        .find_map(|s| outside(s).then(|| walled(s, toward)).flatten())
    else {
        return Ok(None);
    };
    // At a face's edge the cells there are other faces' too: a round's tangent line on the
    // edge to the flat it rounds into is no wall (a seam, one face either side, is no edge).
    let zone = ops.a.resolution().zone().mm();
    for (face, side) in [(fa, Side::A), (fb, Side::B)] {
        if at_edge(ops, face, side, at, zone, budget, stop)? {
            return Ok(None);
        }
    }
    Ok(Some(kind))
}

/// What a tangent contact pinches ([`pinched_at`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Pinched {
    /// A wall of one operand's material between two voids.
    Wall,
    /// A union's void between two solids (PF2957).
    Crevice,
}

/// Whether a crevice's mouth is too narrow to be one: its lines stand no farther from each
/// other than twice the coincidence and the zone, so each lies within the reach and the
/// zone of the contact. There the lines end where the quadric's rim stands the zone off the
/// plane, one place with the rim's tangent point on it, and a line's end cannot be told from
/// that point (linejoin-review-1: a gap a hair under the resolution, half-widths up to
/// 1.5e-5 at every radius, `Defect(LooseSection)`). Such a crevice is left as the depth rule
/// answers it, the four-fin edge of two solids, as before PF2957. A wall's mouth ends on the
/// wall's own edges, away from any rim (a hole tilted through a wall's end), and is not read.
fn too_narrow(mouth: &Closed<Intersection>, reach: f64, zone: f64) -> bool {
    let Closed::Solved(Intersection::Pieces { curves, .. }) = mouth else {
        return false;
    };
    let mut lines = curves.iter().filter_map(|c| match &c.curve {
        scx_curve::Curve::Line(l) => Some(l),
        _ => None,
    });
    let (Some(a), Some(b)) = (lines.next(), lines.next()) else {
        return false;
    };
    let u = a.direction();
    let v = b.origin() - a.origin();
    let across = v - u * (v.dot(u) / u.dot(u));
    across.length() <= 2.0 * (reach + zone)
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

/// Whether each line of the mouth `mouth` runs across both faces of `faces`: its middle lies
/// inside each, within `reach` and the line's stand-off from the plane (its
/// [`near`](scx_ssi::analytic::IntersectionCurve::near)). The wall the mouth opens then lies
/// between the lines, and wherever a line leaves the faces it crosses a boundary edge of one
/// of them, which closes the opening there: a face beside the plane's (a hole through a
/// wall's end: the lines end on the wall's top and bottom), the quadric face's end rim (a
/// rod lying in a block: the rim's arc between the lines lies within the zone of the plane,
/// PF2887), or the plane face's own rim (a hole whose flat end touches a bore: the end's rim
/// arcs lie within the zone of the bore). Each such end is a merged point where the edge
/// runs within the zone of the other face (`faceface::edge_end`), and the edge's stretch
/// between the lines lies on it. A line beside the faces (the plane's face ends between the
/// two lines: PF2716's pin a hair inside the boss's rim, its far line past the rim) is no
/// mouth: the pair keeps its tangent answer.
///
/// Its work is one foot on each face per line.
fn mouth_on_faces(
    [fa, fb]: [Face<'_>; 2],
    mouth: &Closed<Intersection>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Closed::Solved(Intersection::Pieces { curves, .. }) = mouth else {
        return Ok(true);
    };
    for c in curves
        .iter()
        .filter(|c| matches!(c.curve, scx_curve::Curve::Line(_)))
    {
        let mid = c.curve.point(c.span.mid());
        for (face, side) in [(fa, Side::A), (fb, Side::B)] {
            let foot = crate::geom::face_foot(face, side, mid, budget, stop)?;
            if !(foot.distance <= reach + c.near.mm()
                && foot.side == Some(scx_brep::UvSide::Inside))
            {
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
        if pinched_at(ops, pinch, faces(pair)?, at, budget, stop)?.is_some() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A draft piece's operand face, by side.
type Owner = (Side, FaceId);

/// How [`open`] answered a pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Answer {
    /// Its closed form, as given.
    Given,
    /// Its opened mouth.
    Opened,
    /// Its closed form, the tangent line of an exact touch whose wall the mouth would open,
    /// kept for the line to be read ([`sole_links`], `PF3057`).
    Touching,
}

/// `answer`, the closed form for `faces` (`a`'s, then `b`'s) over the windows `uv`, or the
/// pair's opened mouth where its tangent contact pinches a wall between two voids under
/// `pinch` (module docs), with how it was answered.
///
/// A wall at an exact line touch ([`exact_line_touch`]) keeps its tangent answer, as
/// [`Answer::Touching`], where `links` is `None` (stage 4's first ask) or names the pair (its
/// line the sole link between the material either side, [`sole_links`]); it is opened where
/// `links` does not name it.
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
    links: Option<&BTreeSet<[FaceId; 2]>>,
    faces: [Face<'_>; 2],
    uv: [&Extent2d; 2],
    reach: Accuracy,
    answer: Closed<Intersection>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Closed<Intersection>, Answer), BooleanError> {
    let [fa, fb] = faces;
    if !plane_and_quadric(fa.surface(), fb.surface()) {
        return Ok((answer, Answer::Given));
    }
    let Some(at) = tangent_at(&answer) else {
        return Ok((answer, Answer::Given));
    };
    let Some(kind) = pinched_at(ops, pinch, faces, at, budget, stop)? else {
        return Ok((answer, Answer::Given));
    };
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
            if !(kind == Pinched::Crevice
                && too_narrow(&mouth, reach.length().mm(), ops.a.resolution().zone().mm()))
                && mouth_on_faces(faces, &mouth, reach.length().mm(), budget, stop)? =>
        {
            let pair = [fa.id(), fb.id()];
            if kind == Pinched::Wall
                && links.is_none_or(|l| l.contains(&pair))
                && exact_line_touch(faces)
            {
                Ok((answer, Answer::Touching))
            } else {
                Ok((mouth, Answer::Opened))
            }
        }
        _ => Ok((answer, Answer::Given)),
    }
}

/// Whether `faces` (`a`'s, then `b`'s), a plane and a cylinder, touch exactly along a line:
/// the cylinder's axis stands its radius off the plane within rounding at both ends of the
/// cylinder face's extent along it (`PF3057`). The axis's distance from the plane is affine
/// along it, so the two ends hold for every height between. A cylinder that stands off or
/// dips in by more than rounding anywhere (a hole whose rim comes a hair short of a wall's
/// end, a rod tilted a hair) is no exact touch; a sphere touches at a point only.
///
/// Its work is the cylinder face's box and two plane distances.
fn exact_line_touch(faces: [Face<'_>; 2]) -> bool {
    let [a, b] = faces;
    let (plane, (cylinder, face)) = match (a.surface(), b.surface()) {
        (Surface::Plane(p), Surface::Cylinder(c)) => (p, (c, b)),
        (Surface::Cylinder(c), Surface::Plane(p)) => (p, (c, a)),
        _ => return false,
    };
    let Some(bx) = face.bounding_box() else {
        return false;
    };
    let (o, z) = (cylinder.frame().origin(), cylinder.frame().z().as_vec());
    let (lo, hi) = bx
        .corners()
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
            let t = (*p - o).dot(z);
            (lo.min(t), hi.max(t))
        });
    let (p0, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let r = cylinder.radius().mm();
    [lo, hi].into_iter().all(|t| {
        let at = o + z * t;
        ((at - p0).dot(n).abs() - r).abs() <= crate::guard::feet_rounding(faces, at)
    })
}

/// The pairs of `ff.touching` (exact line touches kept at their tangent answer, [`open`])
/// whose line is the sole link between the material either side of it, read on the first
/// pass's arrangement `m`, `cls` (`PF3057`, ruling B of 12-12). The pieces the selection
/// `pinch` keeps (a solid cell on one side, a void on the other, as [`Labels::sides`] reads
/// each) are joined across every edge but the touches' lines, and across each line's
/// material sectors (two fins with material between them bound one piece of material, so
/// two voids inside one solid meeting along the line are one part, F1 of linemeet-review-1);
/// a line whose kept pieces then lie in two or more parts was the only thing joining them (a
/// disc tangent to a block's side from inside, cut through it, leaves two posts meeting only
/// along that line, each material sector between one post's fins). Its wall is
/// no wall of the result: the two solids share the line, the edge of four fins (D5). A line
/// with the material joined round it elsewhere (a hole at a wall's end) is not named, and its
/// wall is opened (PF2786).
///
/// Every touch line is left out at once, so two lines that only together part the material
/// (a ring touched at two places) are each named. A piece a coincident pair's copy stands for
/// is not joined (its copy is), which reads no more joins than the build keeps.
///
/// Its work is one pass over the draft's faces and their uses, and where a line parts the
/// pieces across edges, the radial order of each touch line's fins.
///
/// # Errors
///
/// [`BooleanError::Defect`] for a piece whose operand face is missing;
/// [`crate::pinch::radial_order`]'s errors at a touch line (as the build's own order there).
pub(crate) fn sole_links(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &crate::imprint::Imprint,
    cls: &Classes,
    pinch: Pinch,
) -> Result<BTreeSet<[FaceId; 2]>, BooleanError> {
    // Each draft edge's pieces, with their operand faces; a touch's line is the edges between
    // a piece of its `a` face and one of its `b` face (a section's edge, or the cylinder's
    // seam where it lies on the line).
    let mut fins: BTreeMap<scx_brep::EdgeId, Vec<(FaceId, Owner)>> = BTreeMap::new();
    for (&f, &owner) in &cls.owner {
        for u in m.draft.face(f).into_iter().flat_map(Face::uses) {
            fins.entry(u.record().edge).or_default().push((f, owner));
        }
    }
    let lines: BTreeMap<scx_brep::EdgeId, [FaceId; 2]> = fins
        .iter()
        .filter_map(|(&e, on)| {
            let has = |o: Owner| on.iter().any(|&(_, w)| w == o);
            ff.touching
                .iter()
                .find(|&&[fa, fb]| has((Side::A, fa)) && has((Side::B, fb)))
                .map(|&pair| (e, pair))
        })
        .collect();
    // Each kept piece, with its material side (0 its front, 1 its back).
    let mut kept: BTreeMap<FaceId, usize> = BTreeMap::new();
    for (&f, &(side, of)) in &cls.owner {
        let Some(&c) = cls.class.get(&f) else {
            continue;
        };
        let back = material_back(ops.of(side), of)?;
        if let Some([front, behind]) = Labels::PLAIN.sides(ops, side, of, c, back)?
            && pinch.solid(front) != pinch.solid(behind)
        {
            kept.insert(f, usize::from(pinch.solid(behind)));
        }
    }
    let at: BTreeMap<scx_brep::EdgeId, Vec<FaceId>> = fins
        .into_iter()
        .map(|(e, on)| {
            let mine = on
                .into_iter()
                .map(|(f, _)| f)
                .filter(|f| kept.contains_key(f));
            (e, mine.collect())
        })
        .collect();
    let mut parts = crate::classify::Joins::new(kept.keys().copied());
    for (e, faces) in &at {
        if lines.contains_key(e) {
            continue;
        }
        if let Some((&first, rest)) = faces.split_first() {
            for &g in rest {
                parts.join(first, g);
            }
        }
    }
    let parted = |parts: &mut crate::classify::Joins| -> BTreeSet<[FaceId; 2]> {
        let mut named = BTreeSet::new();
        for (e, &pair) in &lines {
            let roots: BTreeSet<FaceId> = at
                .get(e)
                .into_iter()
                .flatten()
                .map(|&f| parts.root(f))
                .collect();
            if roots.len() > 1 {
                named.insert(pair);
            }
        }
        named
    };
    let named = parted(&mut parts);
    if named.is_empty() {
        return Ok(named);
    }
    // The parts so far are pieces joined across edges: shells, not material. Two closed
    // voids inside one solid that meet along a line (a rod touching a cavity's face along
    // its whole width) are two parts, though the material round them is one. A sector of
    // space between two kept fins at a line that is material on both is one piece of it:
    // the two faces bound one material, so join them (`PF3057` F1, linemeet-review-1).
    // A line between two solids leaves a material sector on each side of it, each between
    // the fins of one solid, and still parts them.
    // perf: the radial order of each touch line's fins, only where a line parts the
    // pieces.
    let zone = ops.a.resolution().zone().mm();
    for &e in lines.keys() {
        let mine: Vec<scx_brep::Fin> = crate::pinch::radial_order(&m.draft, e, zone)?
            .into_iter()
            .filter(|fin| kept.contains_key(&fin.face))
            .collect();
        for (i, fin) in mine.iter().enumerate() {
            let Some(next) = mine.get((i + 1) % mine.len()) else {
                continue;
            };
            let material = |f: FaceId, side: usize| kept.get(&f) == Some(&side);
            if material(fin.face, crate::pinch::after(fin.sense))
                && material(next.face, 1 - crate::pinch::after(next.sense))
            {
                parts.join(fin.face, next.face);
            }
        }
    }
    Ok(parted(&mut parts))
}

/// Drops from `ff` each edge stage 4 read as lying on a face of the other side where that
/// face and every face beside the edge are a pair it opened: the edge lies inside the mouth
/// (a cylinder's seam on the tangent ruling), no contact of the result. An edge with a face
/// beside it that is not opened (a rod's end rim, between its wall and its cap) bounds the
/// mouth where it lies within the zone of the plane, and stays (PF2887).
///
/// perf: a kept stretch is cut and imprinted, and the opened wall's sheet is then held to the
/// result's connectivity, which refuses a split (a trough touching a block's bottom along its
/// length). A hole at a wall's end, whose end face's rims stay, takes 9.66M instructions where
/// dropping every edge beside an opened face took 6.21M (pin 50.9M); that rule built the
/// trough's split with nothing refused.
pub(crate) fn drop_lying(ops: Operands<'_>, ff: &mut FaceFace) {
    if ff.opened.is_empty() {
        return;
    }
    let opened = &ff.opened;
    ff.lying.retain(|l| {
        let Some(edge) = ops.of(l.side).edge(l.edge) else {
            return true;
        };
        !edge.fins().all(|f| {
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
