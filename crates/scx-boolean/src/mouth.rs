// Written for solidcorex. Apache-2.0.
//! A wall pinched at a tangent section, opened (PF2786, PF2787; Brett's sub-resolution ruling
//! 12-10, clauses (a) and (b)).
//!
//! Where a plane and a cylinder along it, or a plane and a sphere, part by no more than the
//! coincidence at their nearest, stage 4's closed form answers one tangent line or a touch
//! point (the depth rule); a plane square to a torus's axis at its tube's top or bottom, the
//! tangent circle there (PF5775, opened by two circles). Where the selection makes the cell between them a wall of one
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
//! within the zone of the other face and bounds the opening there (PF2887). A slot (a hole
//! leaning half the zone along a wall from a pivot at its end, PF3853) closes inside both
//! faces too: at its top, the hole's circle between its lines' ends, the answer's two corners
//! (branch points, merged points of their own). An opening that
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
//! Two cylinders on parallel axes touching along a line within the zone (side by side, or a
//! rod in a bore) leave the same crevice in a union (PF2995): their mouth is two lines on the
//! smaller where the larger stands the zone off ([`scx_ssi::analytic::opened`]), the larger
//! standing for the plane. Only the crevice is read for them: a wall between two parallel
//! bores within the zone of each other is not opened here.
//!
//! The wall is read for both ways the surfaces could lie (the quadric short of the plane or
//! past it), as the cells either side of the contact ([`crate::guard::slab`]): a wall in one
//! of them is what the depth rule's one answer stands for. A cell of both operands' material
//! (an intersection's lens) is a lump of its own, not a wall, and is left to the guard.

use scx_brep::{EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Contact, Intersection};
use scx_surface::{Closed, Surface, same_surface};

use std::collections::{BTreeMap, BTreeSet};

use crate::cells::{Faces, Labels, Membership, Rule};
use crate::classify::{Class, Classes, material_back, step};
use crate::error::{BooleanDefect, BooleanError};
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side, surface_foot};
use crate::guard::slab;
use crate::over_seam::OverSeams;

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

    /// Whether the selection may keep a part of one operand cut off by the other's wall: the
    /// material of one alone solid, and of both together not (a subtract, a symmetric
    /// difference). A union keeps both, and an intersection neither alone.
    pub(crate) fn parts(self) -> bool {
        !self.solid(Membership::BOTH) && (self.solid(Membership::A) || self.solid(Membership::B))
    }

    /// Whether the selection is a cut's: the material of one operand alone solid, and nothing the other holds.
    pub(crate) fn cuts(self) -> bool {
        !self.solid(Membership::BOTH) && self.solid(Membership::A) != self.solid(Membership::B)
    }

    /// Whether the selection is a union's or a common part's: what both operands hold solid, and what
    /// either holds alone alike.
    pub(crate) fn keeps_common(self) -> bool {
        self.solid(Membership::BOTH) && self.solid(Membership::A) == self.solid(Membership::B)
    }

    /// Whether the selection keeps the walls of `side`'s operand where they stand inside
    /// the other operand (`inside`) or outside it: the cells either side of them differ.
    pub(crate) fn keeps_walls(self, side: Side, inside: bool) -> bool {
        let (mine, theirs) = match side {
            Side::A => (Membership::A, Membership::B),
            Side::B => (Membership::B, Membership::A),
        };
        let base = if inside { theirs } else { Membership::NONE };
        self.solid(base) != self.solid(base.union(mine))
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

/// Whether the two surfaces are a plane and a cylinder, cone, sphere or torus (a torus's tube
/// touches a plane square to its axis along a circle, PF5775; a cone, a plane along a
/// generator, PF5797).
fn plane_and_quadric(a: &Surface, b: &Surface) -> bool {
    let quadric = |s: &Surface| {
        matches!(
            s,
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
        )
    };
    matches!((a, b), (Surface::Plane(_), q) | (q, Surface::Plane(_)) if quadric(q))
}

/// Whether the two surfaces are two cylinders (PF2995: their mouth closes a union's crevice).
fn two_cylinders(a: &Surface, b: &Surface) -> bool {
    matches!((a, b), (Surface::Cylinder(_), Surface::Cylinder(_)))
}

/// Whether the two surfaces are a union's crevice pair, along a line: a plane and a cylinder
/// (PF2957), or two cylinders (PF2995).
pub(crate) fn crevice_pair(a: &Surface, b: &Surface) -> bool {
    let plane_cylinder = matches!(
        (a, b),
        (Surface::Plane(_), Surface::Cylinder(_)) | (Surface::Cylinder(_), Surface::Plane(_))
    );
    plane_cylinder || two_cylinders(a, b)
}

/// Whether the two surfaces have a mouth: a plane and a cylinder, cone, sphere or torus, or two
/// cylinders.
fn mouthed(a: &Surface, b: &Surface) -> bool {
    plane_and_quadric(a, b) || two_cylinders(a, b)
}

/// The side whose surface stands for the plane of a mouth's pair, the one its lines stand the
/// zone off: the plane, or of two cylinders the larger (`b`'s for equal radii, the lines lying
/// on `a`'s, as [`scx_ssi::analytic::opened`] places them). `None` for any other pair.
fn flat_side(a: &Surface, b: &Surface) -> Option<Side> {
    match (a, b) {
        (Surface::Plane(_), _) => Some(Side::A),
        (_, Surface::Plane(_)) => Some(Side::B),
        (Surface::Cylinder(ka), Surface::Cylinder(kb)) => Some(if kb.radius() < ka.radius() {
            Side::A
        } else {
            Side::B
        }),
        _ => None,
    }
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
    if !mouthed(fa.surface(), fb.surface()) {
        return Ok(None);
    }
    let cyls = two_cylinders(fa.surface(), fb.surface());
    let cells = Labels::PLAIN.face_cells(ops.a, fa.id())?;
    let b_back = material_back(ops.b, fb.id())?;
    // PF2957: a union's crevice along a cylinder's line on a plane (a void between two solids,
    // thinner than the resolution) is the wall's twin: closed along the same mouth.
    // perf: a closed crevice pays the mouth's meet as an opened wall does: the line-join union
    // is 4.4-4.6x main's four-fin answer, 0.5x the pin's (88, PF2957 slice 1); two r 5
    // cylinders side by side 2.8-5.0x main's, 0.42-0.72x the pin's per union in steady state
    // (88, PF2995, linejoin review 2).
    let line = matches!(fa.surface(), Surface::Cylinder(_))
        || matches!(fb.surface(), Surface::Cylinder(_));
    let walled = |s: f64, toward: bool| {
        let [below, between, above] = slab(Labels::PLAIN, cells, b_back, s, toward);
        let wall = !cyls
            && pinch.solid(between)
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
    // Of two cylinders the smaller is the quadric (the cell is outside both side by side,
    // inside the larger's bore). `a`'s surface stands at 0 along `na`, `b`'s at `s`.
    let quadric_a = flat_side(fa.surface(), fb.surface()) != Some(Side::A);
    let outside = |s: f64| match (outward(fa.surface(), at), outward(fb.surface(), at)) {
        (Some(out), _) if quadric_a => s * na.dot(out) > 0.0,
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
    // edge to the flat it rounds into is no wall (a seam, one face either side, is no edge,
    // nor is a user's split of the surface, PF3561).
    let zone = ops.a.resolution().zone().mm();
    for (face, side) in [(fa, Side::A), (fb, Side::B)] {
        if at_edge(ops, face, side, at, zone, budget, stop)? {
            return Ok(Some(Pinched::AtEdge));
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
    /// Either, but for an edge of one of the faces where it was read ([`at_edge`]).
    AtEdge,
}

/// Whether the contact of `faces` at `at` pinches a union's crevice under `pinch` ([`pinched_at`]).
///
/// # Errors
///
/// As [`pinched_at`].
pub(crate) fn is_crevice(
    ops: Operands<'_>,
    pinch: Pinch,
    faces: [Face<'_>; 2],
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    Ok(pinched_at(ops, pinch, faces, at, budget, stop)? == Some(Pinched::Crevice))
}

/// Whether a crevice's mouth is too narrow to be one: its lines stand no farther from each
/// other than twice the coincidence and the zone, so each lies within the reach and the
/// zone of the contact. There the lines end where the quadric's rim stands the zone off the
/// plane, one place with the rim's tangent point on it, and a line's end cannot be told from
/// that point (linejoin-review-1: a gap a hair under the resolution, half-widths up to
/// 1.5e-5 at every radius, `Defect(LooseSection)`). Such a crevice is left as the depth rule
/// answers it, the four-fin edge of two solids, as before PF2957. A wall's mouth ends on the
/// wall's own edges, away from any rim (a hole tilted through a wall's end), or on a rim where
/// its bore is the waist of a round or chamfer: [`strip_stays`] reads it.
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

/// Whether a wall between a cylinder and a plane is thinner than the resolution only over a strip
/// whose half-width is nowhere more than the coincidence and the zone: the most [`too_narrow`]
/// allows, so the mouth's lines cannot be told from the contact.
///
/// The mouth's lines are placed where the wall is thickest, so a wall that leans by `m` along
/// them has a wider strip at its other end: of half-width `sqrt(h^2 + 2 r m)`, `h` the lines'
/// and `r` the radius. Over a strip this narrow the wall is short of the resolution by no more
/// than the half-width squared over `2 r`, `4e-11` mm on a bore of radius 5. `false` for any
/// other pair ([`pinched_at`] reads no wall between two cylinders) and where the mouth holds a
/// curve that is no line.
///
/// Its work is two products per curve of the mouth.
fn strip_stays(
    surfaces: [&Surface; 2],
    mouth: &Closed<Intersection>,
    reach: f64,
    zone: f64,
) -> bool {
    let Closed::Solved(Intersection::Pieces { curves, .. }) = mouth else {
        return false;
    };
    let ([Surface::Cylinder(k), Surface::Plane(p)] | [Surface::Plane(p), Surface::Cylinder(k)]) =
        surfaces
    else {
        return false;
    };
    let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
    let way = p.frame().z().as_vec();
    let Some(aside) = z.cross(way).normalized() else {
        return false;
    };
    let aside = aside.as_vec();
    let (mut half, mut lo, mut hi) = (0.0_f64, f64::INFINITY, f64::NEG_INFINITY);
    for c in curves {
        if !matches!(c.curve, scx_curve::Curve::Line(_)) {
            return false;
        }
        for t in [c.span.min(), c.span.max()] {
            let v = c.curve.point(t) - o;
            half = half.max(v.dot(aside).abs());
            let h = v.dot(z);
            (lo, hi) = (lo.min(h), hi.max(h));
        }
    }
    if hi <= lo {
        return false;
    }
    // How much thinner the wall is at one end than at the other.
    let lean = z.dot(way).abs() * (hi - lo);
    half * half + 2.0 * k.radius().mm() * lean <= (reach + zone) * (reach + zone)
}

/// The direction away from a cylinder's or cone's axis, a sphere's centre or a torus's core
/// circle at `at`; `None` for any other surface (or at the axis or centre). A cone's wall
/// leans from its axis by its half-angle, under a right angle, so the way out across it is
/// away from the axis as a cylinder's.
fn outward(s: &Surface, at: Point3) -> Option<scx_num::vector3d::Vec3> {
    let v = match s {
        Surface::Sphere(k) => at - k.frame().origin(),
        Surface::Cylinder(k) => {
            let z = k.frame().z().as_vec();
            let d = at - k.frame().origin();
            d - z * d.dot(z)
        }
        Surface::Cone(k) => {
            let z = k.frame().z().as_vec();
            let d = at - k.frame().origin();
            d - z * d.dot(z)
        }
        // Away from the tube's core circle: from its point nearest `at`.
        Surface::Torus(k) => {
            let z = k.frame().z().as_vec();
            let d = at - k.frame().origin();
            let across = d - z * d.dot(z);
            let l = across.length();
            if l <= 0.0 {
                return None;
            }
            d - across * (k.major().mm() / l)
        }
        _ => return None,
    };
    let l = v.length();
    (l > 0.0).then(|| v * (1.0 / l))
}

/// Whether `at` lies within `zone` of an edge of `face` (of `side`) that is no seam and no
/// split of the face's surface ([`split_of`]), its ends included: a touch a hair past a corner of
/// the face has no foot inside either edge there ([`crate::geom::edge_foot`]), and stands at both
/// (PF8386: a ball on a cube's edge, the cube turned 1e-9, touched the bottom's plane 1e-9 outside
/// its corner; the wall was opened there by a circle that cut the ball's seam beside the bottom's
/// edge, and the seam ran along an edge not cut at its end).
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
        if split_of(body, edge, face)? {
            continue;
        }
        if crate::faceface::end_within(edge, at, zone).is_some()
            || crate::geom::edge_foot(edge, side, at, zone, budget, stop)?
                .is_some_and(|f| f.distance <= zone)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `edge`, an edge of `face` in `body`, only splits the face's surface: a seam (the
/// face on both sides), or an edge of two fins whose other face lies on the same surface with
/// the same material either side (a user's split or imprint, PF3561). The surface runs on
/// across it, and so does any contact on it: such an edge bounds no wall or crevice.
///
/// Its work is a look at the edge's two fins.
///
/// # Errors
///
/// [`BooleanError::Defect`] for a fin's face missing from `body`.
pub(crate) fn split_of(
    body: &scx_brep::Brep,
    edge: scx_brep::Edge<'_>,
    face: Face<'_>,
) -> Result<bool, BooleanError> {
    if edge.fins().all(|f| f.face == face.id()) {
        return Ok(true);
    }
    if edge.fins().len() != 2 {
        return Ok(false);
    }
    for f in edge.fins().filter(|f| f.face != face.id()) {
        let other = body
            .face(f.face)
            .ok_or(BooleanError::Defect(BooleanDefect::Build))?;
        // The surface first: an edge between two surfaces (nearly every edge) stops here.
        if other.surface() != face.surface()
            || other.shell(scx_brep::FaceSide::Front).region().is_solid()
                != face.shell(scx_brep::FaceSide::Front).region().is_solid()
            || material_back(body, f.face)? != material_back(body, face.id())?
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The faces of `body` that `face` runs on into across edges that only split its
/// surface ([`split_of`]), `face` first: one stretch of the surface, as an unsplit face would
/// be (PF3561: a plane split by the user along a crevice's line).
///
/// Its work is a walk over the uses of the faces reached.
///
/// # Errors
///
/// As [`split_of`].
pub(crate) fn sheet<'a>(
    body: &'a scx_brep::Brep,
    face: Face<'a>,
) -> Result<Vec<Face<'a>>, BooleanError> {
    let mut out = vec![face];
    let mut seen: BTreeSet<FaceId> = BTreeSet::from([face.id()]);
    let mut i = 0;
    while let Some(&f) = out.get(i) {
        i += 1;
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            if !split_of(body, edge, f)? {
                continue;
            }
            for fin in edge.fins() {
                if seen.insert(fin.face)
                    && let Some(next) = body.face(fin.face)
                {
                    out.push(next);
                }
            }
        }
    }
    Ok(out)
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
    ops: Operands<'_>,
    [fa, fb]: [Face<'_>; 2],
    mouth: &Closed<Intersection>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Closed::Solved(Intersection::Pieces { curves, .. }) = mouth else {
        return Ok(true);
    };
    let mut sheets: [Option<Vec<Face<'_>>>; 2] = [None, None];
    for c in curves.iter().filter(|c| {
        matches!(
            c.curve,
            scx_curve::Curve::Line(_) | scx_curve::Curve::Parabola(_)
        )
    }) {
        let mid = c.curve.point(c.span.mid());
        for (k, (face, side)) in [(fa, Side::A), (fb, Side::B)].into_iter().enumerate() {
            let on = |f: Face<'_>, budget: &mut Budget| {
                let foot = crate::geom::face_foot(f, side, mid, budget, stop)?;
                Ok::<_, BooleanError>(
                    foot.distance <= reach + c.near.mm()
                        && foot.side == Some(scx_brep::UvSide::Inside),
                )
            };
            if on(face, budget)? {
                continue;
            }
            // A line past an edge that only splits the face's surface (a user's split along
            // the crevice's line, PF3561) runs across the face beyond it: the pair beside it
            // holds that line, this one the line on its own side.
            // perf: the walk over the face's split stretch, only where a line leaves the face.
            let sheet = match sheets.get_mut(k) {
                Some(slot) => match slot {
                    Some(s) => s,
                    None => slot.insert(sheet(ops.of(side), face)?),
                },
                None => return Ok(false),
            };
            let mut beyond = false;
            for &f in sheet.iter().skip(1) {
                if on(f, budget)? {
                    beyond = true;
                    break;
                }
            }
            if !beyond {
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
/// Its work is two feet per tangent contact of a plane and a cylinder or sphere, or of two
/// cylinders.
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
    /// Its opened mouth; `crevice` where the cell the contact pinches is a union's void
    /// between two solids, not a wall of one operand's material between two voids.
    Opened { crevice: bool },
    /// Its closed form, the tangent line of an exact touch whose wall the mouth would open
    /// (`PF3057`), or of a crevice it would close (PF3356, PF3404), kept for the
    /// line to be read ([`sole_links`]).
    /// `crevice` for a crevice's line.
    Touching { crevice: bool },
    /// Its closed form, as the middle of its contact lies on an edge of one of the faces
    /// ([`at_edge`]): that says nothing of the rest of the contact, so a touch that runs on from
    /// it is told ([`sole_links`]).
    AtEdge,
}

/// `answer`, the closed form for `faces` (`a`'s, then `b`'s) over the windows `uv`, or the
/// pair's opened mouth where its tangent contact pinches a wall between two voids under
/// `pinch` (module docs), with how it was answered.
///
/// A wall at an exact line touch ([`exact_line_touch`]), or a union's crevice (two cylinders,
/// PF3356, or a cylinder along a plane, PF3404), keeps its tangent answer, as
/// [`Answer::Touching`], where `links` is `None` (stage 4's first ask) or names the pair (its
/// line the sole link between the material either side, [`sole_links`]); it is opened (the
/// crevice closed) where `links` does not name it.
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
    over: &OverSeams<'_>,
    reach: Accuracy,
    answer: Closed<Intersection>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Closed<Intersection>, Answer), BooleanError> {
    let [fa, fb] = faces;
    if !mouthed(fa.surface(), fb.surface()) {
        return Ok((answer, Answer::Given));
    }
    let Some(at) = tangent_at(&answer) else {
        if !matches!(answer, Closed::Solved(Intersection::Empty)) {
            return Ok((answer, Answer::Given));
        }
        // PF8231: the touch may stand past a seam of a face, on a piece beside this one.
        return Ok(
            match open_past_seam(ops, pinch, links, faces, uv, over, reach, budget, stop)? {
                Some((mouth, crevice)) => (mouth, Answer::Opened { crevice }),
                None => (answer, Answer::Given),
            },
        );
    };
    let Some(kind) = pinched_at(ops, pinch, faces, at, budget, stop)? else {
        return Ok((answer, Answer::Given));
    };
    if kind == Pinched::AtEdge {
        return Ok((answer, Answer::AtEdge));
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
        // A wall thinner than the resolution only over a strip this narrow stays (docs/09, D190).
        // Opened, the mouth's two lines end in the one place where the wall's rim touches the
        // plane, and bound no loop (#4374: a flat the resolution past a bore, far from the
        // origin, the gap a rounding short).
        Some(mouth)
            if kind == Pinched::Wall
                && strip_stays(
                    [fa.surface(), fb.surface()],
                    &mouth,
                    reach.length().mm(),
                    ops.a.resolution().zone().mm(),
                ) =>
        {
            Ok((Closed::Solved(Intersection::Empty), Answer::Given))
        }
        Some(mouth)
            if !(kind == Pinched::Crevice
                && too_narrow(&mouth, reach.length().mm(), ops.a.resolution().zone().mm()))
                && mouth_on_faces(ops, faces, &mouth, reach.length().mm(), budget, stop)? =>
        {
            let pair = [fa.id(), fb.id()];
            // A wall at an exact line touch (PF3057), or a crevice of two cylinders (PF3356),
            // keeps its tangent answer until the first pass's arrangement shows whether the
            // line is the sole link between the two sides: two free cylinders touching only
            // along it stay two solids at an edge of four fins (D5, PF3056); a crevice whose
            // sides are joined elsewhere (pins standing on one block) is closed. A cylinder's
            // crevice along a plane is held the same way (PF3404: a free cylinder lying on a
            // block's top, the line its sole link, keeps the four-fin edge).
            let crevice = kind == Pinched::Crevice;
            // perf: a held pair costs stage 4's second ask where its line is no sole link; a
            // free cylinder's D5 is 15.1M to 3.3M instructions (88, PF3404), and with its seam
            // lying beside the line 34.0M to 5.5M (88, PF3445).
            let held = crevice || exact_line_touch(faces, [fa.surface(), fb.surface()]);
            if held && links.is_none_or(|l| l.contains(&pair)) {
                Ok((answer, Answer::Touching { crevice }))
            } else {
                Ok((mouth, Answer::Opened { crevice }))
            }
        }
        _ => Ok((answer, Answer::Given)),
    }
}

/// The mouth of `faces`, a pair that holds no touch of its own, where a touch on the faces beside
/// them over a seam ([`OverSeams`]) is opened and its mouth runs on into this pair (PF8231), and
/// whether it closes a crevice: the mouth is as wide as `sqrt(2 r reach)` either side of the touch,
/// a seam that parts a face inside it leaves one of its lines on the piece past the seam, and
/// opened on the one piece alone it would stop at the seam. The touch is answered as [`open`]
/// answers its own pair: where that is held or kept, `None` here too.
///
/// perf: only for an empty answer of a plane and a cylinder with a face beside either over a seam:
/// the closed form of each such pairing.
fn open_past_seam(
    ops: Operands<'_>,
    pinch: Pinch,
    links: Option<&BTreeSet<[FaceId; 2]>>,
    faces: [Face<'_>; 2],
    uv: [&Extent2d; 2],
    over: &OverSeams<'_>,
    reach: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Closed<Intersection>, bool)>, BooleanError> {
    let [fa, fb] = faces;
    let pieces = |side: Side, own: Face<'_>, uv: &Extent2d| -> Vec<(FaceId, Extent2d)> {
        core::iter::once((own.id(), *uv))
            .chain(over.mates(side))
            .collect()
    };
    let (on_a, on_b) = (pieces(Side::A, fa, uv[0]), pieces(Side::B, fb, uv[1]));
    let res = ops.a.resolution();
    for (i, (a, ua)) in on_a.iter().enumerate() {
        for (j, (b, ub)) in on_b.iter().enumerate() {
            if i == 0 && j == 0 {
                continue;
            }
            let (Some(a), Some(b)) = (ops.a.face(*a), ops.b.face(*b)) else {
                continue;
            };
            let own = analytic::intersect(a.surface(), ua, b.surface(), ub, [reach, reach], res);
            if tangent_at(&own).is_none() {
                continue;
            }
            let touch = [a, b];
            // The touch's own pair, over the seams it has: an answer that is not empty asks for none.
            let (_, how) = open(
                ops,
                pinch,
                links,
                touch,
                [ua, ub],
                over,
                reach,
                own,
                budget,
                stop,
            )?;
            let Answer::Opened { crevice } = how else {
                continue;
            };
            // One stretch of each surface, the material on one side of it.
            let one = |own: Face<'_>, side: Side, to: Face<'_>| -> Result<bool, BooleanError> {
                Ok(own.id() == to.id()
                    || sheet(ops.of(side), own)?.iter().any(|f| f.id() == to.id()))
            };
            if !one(fa, Side::A, a)? || !one(fb, Side::B, b)? {
                continue;
            }
            let mouth = analytic::opened(
                fa.surface(),
                uv[0],
                fb.surface(),
                uv[1],
                [reach, reach],
                res,
            );
            if let Some(mouth) = mouth
                && matches!(&mouth, Closed::Solved(Intersection::Pieces { curves, .. }) if !curves.is_empty())
                && mouth_on_faces(ops, faces, &mouth, reach.length().mm(), budget, stop)?
            {
                return Ok(Some((mouth, crevice)));
            }
        }
    }
    Ok(None)
}

/// Whether `faces` (`a`'s, then `b`'s), on `surfaces`, a plane and a cylinder, touch exactly along a line:
/// the cylinder's axis stands its radius off the plane within rounding at both ends of the
/// cylinder face's extent along it (`PF3057`). The axis's distance from the plane is affine
/// along it, so the two ends hold for every height between. A cylinder that stands off or
/// dips in by more than rounding anywhere (a hole whose rim comes a hair short of a wall's
/// end, a rod tilted a hair) is no exact touch; a sphere touches at a point only. A plane and
/// a torus touch exactly along the tube's top or bottom circle ([`exact_circle_touch`],
/// PF5775).
///
/// Its work is the cylinder face's box and two plane distances, or four for a torus.
pub(crate) fn exact_line_touch(faces: [Face<'_>; 2], surfaces: [&Surface; 2]) -> bool {
    let [a, b] = faces;
    let (plane, (cylinder, face)) = match (surfaces[0], surfaces[1]) {
        (Surface::Plane(p), Surface::Cylinder(c)) => (p, (c, b)),
        (Surface::Cylinder(c), Surface::Plane(p)) => (p, (c, a)),
        (Surface::Plane(p), Surface::Torus(k)) | (Surface::Torus(k), Surface::Plane(p)) => {
            return exact_circle_touch(faces, p, k);
        }
        (Surface::Plane(p), Surface::Cone(k)) => return exact_generator_touch(faces, p, (k, b)),
        (Surface::Cone(k), Surface::Plane(p)) => return exact_generator_touch(faces, p, (k, a)),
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

/// Whether the plane `plane` touches the cone `k` (of `face`) exactly along a generator
/// (PF5797), as [`exact_line_touch`] a cylinder along its line: at both ends of the cone
/// face's extent along the axis, the circle there comes within rounding of the plane, its
/// centre's distance from it its radius times the axis's lean `s` from the plane. Both are
/// affine in the height (on one side of the plane), so the two ends hold for every height
/// between: the generator lies in the plane.
fn exact_generator_touch(
    faces: [Face<'_>; 2],
    plane: &scx_surface::Plane,
    (k, face): (&scx_surface::Cone, Face<'_>),
) -> bool {
    let Some(bx) = face.bounding_box() else {
        return false;
    };
    // The cone's heights run along its frame's axis times its sense (`r + k v` the radius at
    // `v`), so a cone mirrored in a plane through its axis, its frame's axis and its sense both
    // reversed and its half-angle kept (`Cone::transformed`), reads the same.
    let (o, z) = (
        k.frame().origin(),
        k.frame().z().as_vec() * k.sense().sign(),
    );
    let (lo, hi) = bx
        .corners()
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
            let t = (*p - o).dot(z);
            (lo.min(t), hi.max(t))
        });
    let (p0, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let lean = n - z * n.dot(z);
    let s = lean.length();
    let (r, kk) = (k.radius().mm(), k.slope());
    let side = (o + z * (0.5 * (lo + hi)) - p0).dot(n).signum();
    [lo, hi].into_iter().all(|t| {
        let at = o + z * t;
        ((at - p0).dot(n) - side * s * (r + kk * t).abs()).abs()
            <= crate::guard::feet_rounding(faces, at)
    })
}

/// Whether the plane `plane` touches the torus `k` exactly along the circle of the tube's top
/// or bottom (PF5775), as [`exact_line_touch`] a cylinder along its line: the core circle
/// stands the tube's radius off the plane within rounding at its four quarter points, all on
/// the side of the torus's centre. Its signed height over the plane is
/// `a + b cos t + c sin t`, so the four at `s r` (`s` that side) hold `a - s r`, `b` and `c`
/// each within that rounding, and the whole circle within `1 + sqrt 2` times it: the axis
/// square to the plane, the tube touching it along the circle. (Signed heights, so a circle
/// whose quarter points stood on both sides of the plane is never read as one touch.)
fn exact_circle_touch(
    faces: [Face<'_>; 2],
    plane: &scx_surface::Plane,
    k: &scx_surface::Torus,
) -> bool {
    let o = k.frame().origin();
    let (x, y) = (k.frame().x().as_vec(), k.frame().y().as_vec());
    let (p0, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let (big, small) = (k.major().mm(), k.minor().mm());
    let side = (o - p0).dot(n).signum();
    [x, -x, y, -y].into_iter().all(|e| {
        let at = o + e * big;
        ((at - p0).dot(n) - side * small).abs() <= crate::guard::feet_rounding(faces, at)
    })
}

/// Whether this arc of the touch of a plane and a round (a torus, a cylinder or a cone) is the
/// edge where the round runs into its own flat on that plane (#3935, #4718). The middle of the
/// analytic curve can lie elsewhere, so the arc itself is read: of the two fins on the round's
/// side one is the round's, the other its flat's. That flat lies on the other body, and it, or the
/// face it was found on, is the plane ([`same_surface`]): a flat with a record of its own (a
/// spline copy) is told by the face below it.
fn round_edge(
    ops: Operands<'_>,
    cls: &Classes,
    [a, b]: [FaceId; 2],
    on: &[(FaceId, Owner)],
) -> bool {
    let (Some(fa), Some(fb)) = (ops.a.face(a), ops.b.face(b)) else {
        return false;
    };
    let (side, round, plane) = match (fa.surface(), fb.surface()) {
        (_, Surface::Plane(_)) => (Side::A, fa, fb),
        (Surface::Plane(_), _) => (Side::B, fb, fa),
        _ => return false,
    };
    let one = |f: Option<Face<'_>>| {
        f.is_some_and(|f| one_surface(f, plane, round.bounding_box(), ops.a.resolution()))
    };
    let mut own = on.iter().filter(|(_, (s, _))| *s == side);
    own.clone().count() == 2
        && own.any(|&(piece, (_, of))| {
            matches!(cls.class.get(&piece), Some(Class::On { .. }))
                && of != round.id()
                && (one(ops.of(side).face(of))
                    || one(cls
                        .hosts
                        .get(&piece)
                        .and_then(|&h| ops.of(side.other()).face(h))))
        })
}

/// Whether `f` and `g` lie on one surface ([`same_surface`]) over their boxes and `over`.
fn one_surface(f: Face<'_>, g: Face<'_>, over: Option<Extent3d>, res: Resolution) -> bool {
    f.surface() == g.surface()
        || f.bounding_box()
            .zip(g.bounding_box())
            .is_some_and(|(x, y)| {
                let both = x.union(y);
                let over = over.map_or(both, |o| both.union(o));
                same_surface(f.surface(), g.surface(), &over, res)
            })
}

/// One pair of faces on an arc of its touch, and whether the arc is the round's own rim there
/// ([`round_edge`]).
type OnArc = ([FaceId; 2], bool);

/// The held pairs on each arc of a touch: of the pieces at each draft edge (`fins`), the pairs of
/// `ff.touching` and `ff.at_edge` with a piece of both faces there.
///
/// Its work is a look at each pair of pieces of the two operands at one edge, charged.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
fn arcs(
    ops: Operands<'_>,
    ff: &FaceFace,
    cls: &Classes,
    fins: &BTreeMap<EdgeId, Vec<(FaceId, Owner)>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<EdgeId, Vec<OnArc>>, BooleanError> {
    let mut out = BTreeMap::new();
    for (&e, on) in fins {
        let mut pairs: Vec<OnArc> = Vec::new();
        for &(_, (sa, fa)) in on {
            for &(_, (sb, fb)) in on {
                stop.check()?;
                budget.charge(1)?;
                let pair = [fa, fb];
                if (sa, sb) == (Side::A, Side::B)
                    && (ff.touching.contains(&pair) || ff.at_edge.contains(&pair))
                    && !pairs.iter().any(|&(p, _)| p == pair)
                {
                    pairs.push((pair, round_edge(ops, cls, pair, on)));
                }
            }
        }
        if !pairs.is_empty() {
            out.insert(e, pairs);
        }
    }
    Ok(out)
}

/// The pairs of `ff.touching` whose touch is in some stretch the round's own rim, the edge into
/// its flat on the plane ([`round_edge`]): on one of their own arcs, or on one of a pair
/// the same touch runs on into, over an edge that splits either surface. They keep the tangent
/// answer. A mouth's lines run beside the whole touch: along the rim the plane is the round's own
/// flat on one side, and there is no wall there to open (#4718: a tube with a level plate over
/// half of it, a rod with one over part of its length).
///
/// Two pairs hold one touch where arcs of theirs meet in a vertex and their surfaces are the same
/// on both sides ([`same_surface`]).
///
/// Its work is one look at each arc, at each section and lying edge where there is a rim, and at
/// each two pairs with arcs that meet, charged.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
fn rimmed(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &crate::imprint::Imprint,
    arcs: &BTreeMap<EdgeId, Vec<OnArc>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<[FaceId; 2]>, BooleanError> {
    let mut rim: BTreeMap<[FaceId; 2], bool> = BTreeMap::new();
    for &(pair, r) in arcs.values().flatten() {
        stop.check()?;
        budget.charge(1)?;
        *rim.entry(pair).or_default() |= r;
    }
    if !rim.values().any(|&r| r) {
        return Ok(BTreeSet::new());
    }
    // The arcs of each pair: besides those some piece has for its edge, the sections and lying
    // edges that end inside a face, which no piece has yet (the build slits it later, BO31b).
    let mut on: Vec<(EdgeId, [FaceId; 2])> = arcs
        .iter()
        .flat_map(|(&e, on)| on.iter().map(move |&(pair, _)| (e, pair)))
        .collect();
    for (s, &e) in ff.sections.iter().zip(&m.sections) {
        stop.check()?;
        budget.charge(1)?;
        if s.contact == Contact::Tangent {
            on.push((e, s.faces));
        }
    }
    for (l, e) in ff.lying.iter().zip(&m.lying) {
        stop.check()?;
        budget.charge(1)?;
        let (Some(e), Some(own)) = (*e, ops.of(l.side).edge(l.edge)) else {
            continue;
        };
        on.extend(own.fins().map(|f| match l.side {
            Side::A => (e, [f.face, l.face]),
            Side::B => (e, [l.face, f.face]),
        }));
    }
    on.retain(|(_, pair)| ff.touching.contains(pair) || ff.at_edge.contains(pair));
    let pairs: Vec<[FaceId; 2]> = on
        .iter()
        .map(|&(_, pair)| pair)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let mut at: BTreeMap<VertexId, BTreeSet<usize>> = BTreeMap::new();
    for (e, pair) in on {
        stop.check()?;
        budget.charge(1)?;
        // An edge merged into another has the other's ends, which that one brings.
        let Some(edge) = m.draft.edge(e) else {
            continue;
        };
        for v in [edge.start(), edge.end()].into_iter().flatten() {
            if let Ok(i) = pairs.binary_search(&pair) {
                at.entry(v.id()).or_default().insert(i);
            }
        }
    }
    let one = |body: &scx_brep::Brep, f: FaceId, g: FaceId| {
        f == g
            || (body.face(f).zip(body.face(g)))
                .is_some_and(|(f, g)| one_surface(f, g, None, body.resolution()))
    };
    let mut up: Vec<usize> = (0..pairs.len()).collect();
    for here in at.values() {
        for &i in here {
            for &j in here.range(..i) {
                stop.check()?;
                budget.charge(1)?;
                if let (Some(&[a, b]), Some(&[c, d])) = (pairs.get(i), pairs.get(j))
                    && one(ops.a, a, c)
                    && one(ops.b, b, d)
                {
                    scx_base::union_find::join(&mut up, i, j);
                }
            }
        }
    }
    let mut named = BTreeSet::new();
    let items = pairs.iter().copied().enumerate();
    for group in scx_base::union_find::groups(&mut up, items) {
        stop.check()?;
        if group.iter().any(|p| rim.get(p) == Some(&true)) {
            named.extend(group.into_iter().filter(|p| ff.touching.contains(p)));
        }
    }
    Ok(named)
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
/// wall is opened (PF2786). Also kept is a touch that runs in some stretch along the edge of a
/// round and its flat ([`rimmed`]), wherever the middle of its curve lies.
///
/// Every touch line is left out at once, so two lines that only together part the material
/// (a ring touched at two places) are each named. A piece a coincident pair's copy stands for
/// is not joined (its copy is), which reads no more joins than the build keeps.
///
/// With them, the proof they owe where an order they were read by rests on an estimate
/// ([`scx_brep::RadialOrder::owed`]).
///
/// Its work is one pass over the draft's faces and their uses, the looks of [`arcs`] and
/// [`rimmed`], and where a line parts the pieces across edges, the radial order of each touch
/// line's fins.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`];
/// [`BooleanError::Defect`] for a piece whose operand face is missing;
/// [`crate::pinch::radial_order`]'s errors at a touch line (as the build's own order there).
pub(crate) fn sole_links(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &crate::imprint::Imprint,
    cls: &Classes,
    pinch: Pinch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(BTreeSet<[FaceId; 2]>, Option<Owed>), BooleanError> {
    // Each draft edge's pieces, with their operand faces; a touch's line is the edges between
    // a piece of its `a` face and one of its `b` face (a section's edge, or the cylinder's
    // seam where it lies on the line).
    let mut fins: BTreeMap<EdgeId, Vec<(FaceId, Owner)>> = BTreeMap::new();
    for (&f, &owner) in &cls.owner {
        for u in m.draft.face(f).into_iter().flat_map(Face::uses) {
            fins.entry(u.record().edge).or_default().push((f, owner));
        }
    }
    // A crevice's section that ends inside a face is no edge of the piece it lies in yet (the
    // build slits it later, BO31b): that piece stands beside the line too (PF3356: two
    // cylinders offset along their axes, touching inside both walls, PF3056). Only a
    // crevice: a wall's line is read by its material sectors (below).
    // perf: a point inversion per piece of the touch's faces, only for a section of a held
    // crevice that some face does not hold as an edge.
    for (i, s) in ff.sections.iter().enumerate() {
        if s.contact != Contact::Tangent || !ff.held_crevices.contains(&s.faces) {
            continue;
        }
        let Some(&e) = m.sections.get(i) else {
            continue;
        };
        for (side, of) in [(Side::A, s.faces[0]), (Side::B, s.faces[1])] {
            if let Some(p) = crate::build::loses(m, e, side, of, budget, stop)? {
                fins.entry(e).or_default().push((p, (side, of)));
            }
        }
    }
    // The same for a crevice's line that is one cylinder's edge (its seam on the ruling)
    // lying inside the other's wall: the piece it lies in stands beside it.
    for (i, l) in ff.lying.iter().enumerate() {
        let Some(e) = m.lying.get(i).copied().flatten() else {
            continue;
        };
        let Some(own) = ops.of(l.side).edge(l.edge) else {
            continue;
        };
        let held = own.fins().any(|f| {
            let pair = match l.side {
                Side::A => [f.face, l.face],
                Side::B => [l.face, f.face],
            };
            ff.held_crevices.contains(&pair)
        });
        if !held {
            continue;
        }
        let other = l.side.other();
        if let Some(p) = crate::build::loses(m, e, other, l.face, budget, stop)? {
            fins.entry(e).or_default().push((p, (other, l.face)));
        }
    }
    // A line may be held by two pairs: a plane split along it by the user, each piece paired
    // with the cylinder (PF3561); every pair on a line is named with it. An arc that is the
    // round's own rim is an ordinary join, no line.
    let arcs = arcs(ops, ff, cls, &fins, budget, stop)?;
    let mut rims = rimmed(ops, ff, m, &arcs, budget, stop)?;
    let lines: BTreeMap<EdgeId, Vec<[FaceId; 2]>> = arcs
        .into_iter()
        .filter_map(|(e, on)| {
            let held = on
                .into_iter()
                .filter(|(p, rim)| !rim && ff.touching.contains(p));
            let pairs: Vec<_> = held.map(|(p, _)| p).collect();
            (!pairs.is_empty()).then_some((e, pairs))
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
    let at: BTreeMap<EdgeId, Vec<FaceId>> = fins
        .into_iter()
        .map(|(e, on)| {
            let mine = on
                .into_iter()
                .map(|(f, _)| f)
                .filter(|f| kept.contains_key(f));
            (e, mine.collect())
        })
        .collect();
    // An operand's own line between two of its solids (an edge of four fins left by an
    // earlier union, D5) joins no material either: its pieces are joined only by the
    // material sectors about it (below), as a touch's line's are (PF3407, crevice-review-2
    // FIX 1: a pin hanging below a block, touching two pins that stand in it, keeps both
    // lines in every order).
    let own_lines: BTreeSet<EdgeId> = at
        .keys()
        .copied()
        .filter(|e| !lines.contains_key(e) && own_line(ops, &cls.owner, m, *e))
        .collect();
    let mut parts = crate::classify::Joins::new(kept.keys().copied());
    for (e, faces) in &at {
        if lines.contains_key(e) || own_lines.contains(e) {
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
        for (e, pairs) in &lines {
            let roots: BTreeSet<FaceId> = at
                .get(e)
                .into_iter()
                .flatten()
                .map(|&f| parts.root(f))
                .collect();
            if roots.len() > 1 {
                named.extend(pairs.iter().copied());
            }
        }
        named
    };
    let named = parted(&mut parts);
    if named.is_empty() {
        return Ok((rims, None));
    }
    // The parts so far are pieces joined across edges: shells, not material. Two closed
    // voids inside one solid that meet along a line (a rod touching a cavity's face along
    // its whole width) are two parts, though the material round them is one. A sector of
    // space between two kept fins at a line that is material on both is one piece of it:
    // the two faces bound one material, so join them (`PF3057` F1, linemeet-review-1).
    // A line between two solids leaves a material sector on each side of it, each between
    // the fins of one solid, and still parts them.
    // Only the kept fins' order matters: two kept fins bound the same two sectors in either
    // order, so the radial order is read only where three or more are kept. The pieces a
    // strip pair stands for (one place, PF2751) are never kept, and their fins may tie with
    // each other (PF3404): they bound no sector of the result.
    // perf: the radial order of each touch line's fins, only where a line parts the
    // pieces and three or more of its fins are kept.
    let zone = ops.a.resolution().zone().mm();
    let mut owed = None;
    for &e in lines.keys().chain(&own_lines) {
        // A crevice's line inside both walls has no fins yet: no sector to join.
        let Some(edge) = m.draft.edge(e).filter(|x| x.fins().len() > 0) else {
            continue;
        };
        let on: Vec<scx_brep::Fin> = edge
            .fins()
            .filter(|fin| kept.contains_key(&fin.face))
            .collect();
        let mine: Vec<scx_brep::Fin> = if on.len() < 3 {
            on
        } else {
            let order = crate::pinch::radial_order(&m.draft, e, zone)?;
            owed = owed.or(order.owed);
            order
                .fins
                .into_iter()
                .filter(|fin| kept.contains_key(&fin.face))
                .collect()
        };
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
    rims.extend(parted(&mut parts));
    Ok((rims, owed))
}

/// Whether the draft edge `e` is one operand's own line between two of its solid regions:
/// its fins are pieces of faces of one operand that bound two of its solid regions (only
/// lines and points join two solid regions of one body). Its work is one look at the edge's
/// fins.
fn own_line(
    ops: Operands<'_>,
    owner: &BTreeMap<FaceId, Owner>,
    m: &crate::imprint::Imprint,
    e: EdgeId,
) -> bool {
    let Some(edge) = m.draft.edge(e) else {
        return false;
    };
    let mut regions: BTreeSet<(bool, scx_brep::RegionId)> = BTreeSet::new();
    for fin in edge.fins() {
        let Some(&(side, of)) = owner.get(&fin.face) else {
            return false;
        };
        let Some(r) = crate::rejoin::solid_of(ops.of(side), of) else {
            return false;
        };
        regions.insert((side == Side::B, r));
    }
    let one_side = regions
        .iter()
        .all(|&(b, _)| Some(b) == regions.first().map(|x| x.0));
    one_side && regions.len() == 2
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

/// The edges that close the crevices a union closed ([`FaceFace::crevices`]) at their ends: those
/// of a crevice's walls between its lines, the pieces read as lying on the pair's other face, but
/// the lines themselves. Past the resolution the two sides meet nowhere along such an edge: two
/// faces of them in one plane there (the tops of two bosses that touch) are joined by the touch's
/// point alone, and stay two faces (#3608).
///
/// `edges` are the draft's faces' edges before the selection took any out.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`], before a piece's edges are read.
// perf: a look at each piece's class, only in a union that closed a crevice.
pub(crate) fn crevice_ends(
    ff: &FaceFace,
    m: &crate::imprint::Imprint,
    cls: &Classes,
    edges: &BTreeMap<FaceId, Vec<EdgeId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, BooleanError> {
    let mut ends = BTreeSet::new();
    if ff.crevices.is_empty() {
        return Ok(ends);
    }
    // Each wall of a crevice, with those across from it.
    let mut walls: BTreeMap<Owner, Vec<FaceId>> = BTreeMap::new();
    for &[fa, fb] in &ff.crevices {
        step(budget, stop)?;
        walls.entry((Side::A, fa)).or_default().push(fb);
        walls.entry((Side::B, fb)).or_default().push(fa);
    }
    // Its pieces on another face of the other side are none of the crevice's. One with no face named
    // is on the pair's all the same: a point on an edge that splits it placed the piece.
    for (p, class) in &cls.class {
        step(budget, stop)?;
        let across = cls.owner.get(p).and_then(|of| walls.get(of));
        let (Some(across), Class::On { .. }) = (across, class) else {
            continue;
        };
        let mut elsewhere = cls.hosts.contains_key(p);
        for f in across {
            step(budget, stop)?;
            elsewhere &= cls.hosts.get(p) != Some(f);
        }
        if elsewhere {
            continue;
        }
        for &e in edges.get(p).into_iter().flatten() {
            step(budget, stop)?;
            ends.insert(e);
        }
    }
    for (s, e) in ff.sections.iter().zip(&m.sections) {
        step(budget, stop)?;
        if ff.crevices.contains(&s.faces) {
            ends.remove(e);
        }
    }
    Ok(ends)
}

/// The pair `ff` opened ([`FaceFace::opened`]) whose plane (or larger of two cylinders,
/// PF2995) `side`'s face `of` is, where its
/// piece `f` (one the selection leaves out) runs along one of that pair's mouth edges, with an
/// upper bound on the piece's area ([`crate::removed::area_over`] its uv box): the plane's
/// side of the wall the mouth opened (PF2786), which the mouth's edges alone cut there (the
/// quadric's piece may run on past the wall). `None` for any other piece.
///
/// Its work is nothing where `ff` opened no pair; else a walk over the piece's boundary uses.
pub(crate) fn opened_piece(
    ops: Operands<'_>,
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
    // A face may stand in two opened pairs (a middle pin's wall closing the crevices to the
    // pins either side in one step, crevice-review-3 FIX 2): the piece is the pair's whose
    // mouth edges it runs along, so each crevice keeps its own pieces and record.
    let pair = ff
        .opened
        .iter()
        .filter(|p| match side {
            Side::A => p[0] == of,
            Side::B => p[1] == of,
        })
        .copied()
        .find(|&pair| {
            let (Some(pa), Some(pb)) = (ops.a.face(pair[0]), ops.b.face(pair[1])) else {
                return false;
            };
            if flat_side(pa.surface(), pb.surface()) != Some(side) {
                return false;
            }
            let edges: Vec<EdgeId> = ff
                .sections
                .iter()
                .zip(&m.sections)
                .filter(|(s, _)| s.faces == pair)
                .map(|(_, &e)| e)
                .collect();
            face.loops()
                .flat_map(scx_brep::Loop::uses)
                .any(|u| edges.contains(&u.record().edge))
        })?;
    let area = face.uv_cover().map_or(f64::INFINITY, |b| {
        crate::removed::area_over(face.surface(), b)
    });
    Some((pair, area))
}

#[cfg(test)]
mod tests {
    use super::Pinch;
    use crate::geom::Side;

    /// The solid cells, by membership bits (none, `a`, `b`, both).
    const fn pinch(solid: [bool; 4]) -> Pinch {
        Pinch { solid }
    }

    #[test]
    fn a_selection_keeps_an_operands_walls_where_their_two_cells_differ() {
        // PF3976: `a - b` keeps `a`'s walls outside `b` and none inside it, `b`'s walls
        // only inside `a`; the union keeps each operand's walls outside the other, the
        // intersection inside it.
        let cut = pinch([false, true, false, false]);
        assert!(cut.keeps_walls(Side::A, false));
        assert!(!cut.keeps_walls(Side::A, true));
        assert!(!cut.keeps_walls(Side::B, false));
        assert!(cut.keeps_walls(Side::B, true));
        let union = pinch([false, true, true, true]);
        let common = pinch([false, false, false, true]);
        for side in [Side::A, Side::B] {
            assert!(union.keeps_walls(side, false) && !union.keeps_walls(side, true));
            assert!(!common.keeps_walls(side, false) && common.keeps_walls(side, true));
        }
    }
}
