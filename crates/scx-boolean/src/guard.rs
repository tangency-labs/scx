// Written for solidcorex. Apache-2.0.
//! The two guards that keep a Boolean from returning a wrong body as a success (CO8, 74 §77).
//!
//! - **A solid lost below the resolution** ([`thin_at_contacts`]). Where two faces meet
//!   tangentially within coincidence (a touch point, or a tangent section), stage 4 reads them
//!   as touching. Their exact surfaces may still cross there: two balls overlapping by 1e-6
//!   under a 1e-5 resolution have a lens between them that is in both. When the selection
//!   makes that sliver solid and both cells beside it void (an intersection's lens), and no
//!   kept face bounds a solid of its kind, the sliver, where proved thinner than the
//!   resolution, is gone (Brett, 12-12, `PF3173`): the result is built without it and records
//!   it, named by a warning with its area times the zone ([`Thin::lost`]). One not proved
//!   under the resolution stays refused [`BooleanRefusal::ThinnerThanResolution`] (ruling
//!   (e)). A sliver that joins solid on one side (a union's
//!   neck, a subtraction's dimple) is within the resolution of the result and passes; so does
//!   a void sliver (a gap closed within the resolution). At a tangent section the sliver is
//!   refused where its solid is kept elsewhere (ruling (b), Brett 12-12: to be built valid
//!   with a warning, PF3319): a wall between two voids, thinner than the resolution along the line, is closed there into an edge of four fins, a body
//!   touching itself where the exact one is a manifold wall (a tube bored a micron from its
//!   wall, brep-bench `tangent/bore-a-micron-from-the-wall`, research 88 `PF506`). Surfaces
//!   tangent within rounding (a wall of nothing) build the four-fin edge as D5 has it. Faces stage 4 found coincident over a
//!   patch are asked the same at points of the patch (`MR1q`, 74 §106): a cube less a copy of
//!   itself raised by less than the resolution would otherwise lose the slab between them, and
//!   a cube in common with the half-space above a plane a millionth steep through its top's
//!   middle the wedge between them (research 88 `BB1`): gone, as above, where the pair's film
//!   is proved under the resolution. Where one of them is a net read as the
//!   plane or cylinder it is ([`crate::reading`]), a film no thicker than the net is proved
//!   within of that is the net's own error, not a solid, and passes (`PF907b`). A convex
//!   edge stage 4 reads as lying on a face it stands off by less than the resolution, with
//!   such a wall between, is refused the same way (`PF2740`, [`pinched_corner`]).
//!   A wall the build drops between a coincident pair must not split the result, read on the
//!   built body (`PF2784`, [`sheets`], [`sheets_held`]); a lump removed or a void closed is
//!   gone (Brett 12-12, `PF3173`).
//! - **A body enclosing no volume** ([`encloses_volume`]). Every solid region of a built
//!   result must enclose a certified volume above the resolution's cube; a region whose
//!   enclosure cannot leave zero, or stays below it, is
//!   [`BooleanDefect::NoVolume`]. An empty result (no faces) is a correct answer and passes.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::CurveError;
use scx_mass::{MassError, MassUnsupported, Sign};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::{EPS_REL, PARALLEL_ANGLE_RAD};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::SharedRegion;
use scx_surface::Surface;

use crate::cells::{Labels, Membership, Rule};
use crate::classify::material_back;
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, NurbsSite};
use crate::faceface::{FaceFace, Lying};
use crate::geom::{Operands, Side, nurbs_at, surface_foot};
use scx_ssi::analytic::Contact;

/// Units in the last place of a foot's coordinates that the offset between two feet may
/// carry: each foot is a closed form of a few roundings at the coordinates' magnitude, and
/// the offset is their difference read along a normal.
const COORD_ROUNDINGS: f64 = 16.0;

/// The rounding of a unit normal's direction, in radians, generously.
const NORMAL_ROUNDING: f64 = 1e-9;

/// Refuses a selection that would drop a solid sliver thinner than the resolution at a
/// tangent contact of stage 4 (a touch point, or a tangent section's middle), where the exact
/// surfaces cross, or between two faces it found coincident over a patch (at the vertex
/// centroid of the patch's first piece and, unless both faces lie on one surface, halfway from
/// it to each of the piece's corners, on `a`'s surface), where the exact surfaces stand apart.
///
/// Along `a`'s face normal at the contact, `a`'s surface is at 0 and `b`'s at `s` (each
/// surface's foot of the contact point). Where `|s|` is above rounding the cells below, between
/// and above the two surfaces are read off the faces' sides; a solid cell between two void
/// ones, of a kind no kept face bounds (`kept` says whether one does), is a solid the result
/// loses, gone where proved under the resolution ([`Thin::lost`], `PF3173`); at a tangent
/// section or a lying edge, of a kind kept elsewhere, a wall the result pinches to an edge
/// (`PF506`), refused. A component of the same kind kept elsewhere hides a lost one (two separate
/// overlaps, one thin at a touch): not caught.
///
/// Its work is two foot points per tangent contact, and per asked point of a coincident pair
/// (one more than the piece has corners, or the centroid alone on one surface), where the
/// operation could lose a solid there (an intersection's, or a subtraction's across a
/// coincident pair) or, at a tangent section, pinch a wall between two voids (a subtraction
/// whose tangent faces both bound the wall); none elsewhere.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] for a pinched wall, or a lost solid not proved
/// thinner than the resolution; the feet's errors.
pub(crate) fn thin_at_contacts(
    ops: Operands<'_>,
    ff: &FaceFace,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    kept: &dyn Fn(Membership) -> bool,
    strip_edges: &BTreeSet<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Thin, BooleanError> {
    let touches = ff.touches.iter().map(|t| (t.faces, t.at, Asked::Point));
    let tangents = ff
        .sections
        .iter()
        .filter(|s| s.contact == Contact::Tangent)
        .map(|s| (s.faces, s.curve.point(s.t.mid()), Asked::Section));
    // An edge lying on a face of the other side (a cylinder's seam on the ruling where a
    // bore touches the wall) is a tangent line where a face beside it is tangent to that
    // face there, which `lost_sliver` reads off their normals. An edge running along a
    // boundary edge of a face that stage 4 found coincident over a patch with the face beside
    // the edge is that patch's outline, not a tangent line inside it: the pair is asked as a
    // coincident pair below (`PF1647`, one reading of the pair). An edge inside the face (a
    // pin's seam a hair off its hole's) is still asked as a tangent line.
    let paired: BTreeSet<[FaceId; 2]> = ff.coincident.iter().map(|c| c.faces).collect();
    let near = near_faces(ff);
    let lying = ff.lying.iter().flat_map(|l| {
        let edge = ops.of(l.side).edge(l.edge);
        let line = edge.and_then(|e| match e.shape() {
            EdgeShape::Curve { curve, .. } => {
                let t = l.t.mid();
                Some((
                    curve.point(t),
                    curve.tangent_dir(t, Approach::Above)?.as_vec(),
                ))
            }
            EdgeShape::Collapsed => None,
        });
        // Each face beside the edge with its use's sense; a face using it twice (a seam) lies
        // on both sides of it and has none.
        let mut beside: BTreeMap<FaceId, Option<Sense>> = BTreeMap::new();
        for f in edge.iter().flat_map(|e| e.fins()) {
            beside
                .entry(f.face)
                .and_modify(|s| *s = None)
                .or_insert(Some(f.sense));
        }
        // Where the edge runs along a boundary edge of the face, that face's one use of it
        // (none for a seam of the face).
        let along = l.along.and_then(|e| {
            let edge = ops.of(l.side.other()).edge(e)?;
            let mut uses = edge.fins().filter(|f| f.face == l.face);
            match (uses.next(), uses.next()) {
                (Some(f), None) => Some((e, f.sense)),
                _ => None,
            }
        });
        // Where the edge lies inside the face and the face beside it is that face's
        // coincident partner, the cell between the pair ends at the edge and opens, past it,
        // into the cell the edge's other face bounds against the face (no face crosses
        // between them): one cell with it. That cell holds material past the resolution
        // unless the other face lies within coincidence of a face of the other side too
        // (blocks a hair apart, whose cells are all slabs), so then nothing is lost at the
        // edge and the pair is asked as a coincident pair alone (`PF1647`).
        let open = |own: FaceId| {
            let mut others = beside.iter().filter(|(f, _)| **f != own);
            match (others.next(), others.next()) {
                (Some((&h, Some(_))), None) => !near.contains(&(l.side, h)),
                _ => false,
            }
        };
        let opens: BTreeSet<FaceId> = beside
            .keys()
            .copied()
            .filter(|&own| l.along.is_none() && open(own))
            .collect();
        let paired = &paired;
        beside.into_iter().filter_map(move |(own, own_sense)| {
            let (at, tangent) = line?;
            let faces = match l.side {
                Side::A => [own, l.face],
                Side::B => [l.face, own],
            };
            let beside = along.zip(own_sense).map(|((edge, sense), own)| Beside {
                side: l.side,
                own,
                edge,
                other: sense,
            });
            let inside_pair = paired.contains(&faces);
            // A pair opened at a pinch (PF2887): an edge lying within the zone of the
            // plane bounds the mouth, read as one place with it, no contact.
            if ff.opened.contains(&faces) {
                return None;
            }
            let asked = match along {
                None => !(inside_pair && opens.contains(&own)),
                Some(_) => !inside_pair,
            };
            asked.then_some((faces, at, Asked::Lying(tangent, beside)))
        })
    });
    // A coincident pair is asked at its first polygon's centroid and halfway from it to each
    // of the corners: two planes within coincidence that cross under the piece
    // (a wedge a millionth steep, research 88 `BB1`) stand apart nowhere near a centroid on
    // their crossing line, and furthest apart at the piece's corners. Two faces on one
    // surface stand apart nowhere: the centroid alone is asked (a part less itself). A region
    // that has no outline of its own is asked at the points beside it that are known.
    let coincident = ff.coincident.iter().flat_map(|c| {
        let surface = ops.a.face(c.faces[0]).map(scx_brep::Face::surface);
        let same =
            surface.is_some_and(|s| ops.b.face(c.faces[1]).is_some_and(|f| f.surface() == s));
        let at = match c.shared.first() {
            Some(SharedRegion::Polygon(o)) => across(&o.on_a, same),
            Some(SharedRegion::InBothFaces(at)) => at.iter().map(|[a, _]| *a).collect(),
            None => Vec::new(),
        };
        at.into_iter()
            .filter_map(move |uv| Some((c.faces, surface?.point(uv), Asked::Point)))
    });
    let films: BTreeMap<[FaceId; 2], f64> =
        ff.coincident.iter().map(|c| (c.faces, c.film)).collect();
    let mut thin = Thin::default();
    let zone = ops.a.resolution().zone().mm();
    let solid_kept = kept;
    // PF3319: how much a tangent section's wall may thicken along it past its middle, per
    // pair: two cylinders' surfaces along a line section part by at most the line's length
    // times the sine between their axes more than at its middle (none for parallel axes, the
    // parallel holes); unbounded for any other pair or curve, which stays refused.
    let mut spread: BTreeMap<[FaceId; 2], f64> = BTreeMap::new();
    for sec in ff.sections.iter().filter(|s| s.contact == Contact::Tangent) {
        let axes = ops.a.face(sec.faces[0]).zip(ops.b.face(sec.faces[1]));
        let more = match (&sec.curve, axes.map(|(a, b)| (a.surface(), b.surface()))) {
            (scx_curve::Curve::Line(_), Some((Surface::Cylinder(ca), Surface::Cylinder(cb)))) => {
                let sine = ca
                    .frame()
                    .z()
                    .as_vec()
                    .cross(cb.frame().z().as_vec())
                    .length();
                let length = sec
                    .curve
                    .point(sec.t.min())
                    .distance(sec.curve.point(sec.t.max()));
                length * (sine + NORMAL_ROUNDING)
            }
            _ => f64::INFINITY,
        };
        let e = spread.entry(sec.faces).or_insert(0.0);
        *e = e.max(more);
    }
    for (faces, at, asked) in touches.chain(tangents).chain(lying).chain(coincident) {
        stop.check()?;
        let film = films.get(&faces).copied().unwrap_or(0.0);
        let kept = |m| matches!(asked, Asked::Point) && solid_kept(m);
        // An edge lying inside the face of the other side it is a coincident pair with
        // (PF2684): what stands between them is the pair's film.
        let pair = matches!(asked, Asked::Lying(_, None)) && paired.contains(&faces);
        match lost_sliver(
            ops, faces, at, asked, pair, film, rule, labels, &kept, budget, stop,
        )? {
            Reading::Clear => {}
            // PF3173 (Brett 12-12): a solid of a kind no kept face bounds, proved thinner than
            // the resolution, is gone: the result is built without it and records it. At a
            // tangent section or a lying edge whose solid is kept elsewhere it is a wall
            // pinched to an edge of four fins (`PF506`, ruling (b): to be built valid with a
            // warning, PF3319), and one not proved under the resolution may be at or past it
            // (ruling (e)): both stay refused here.
            Reading::Lost { kind, depth } => {
                // A coincident pair's solid lies between the faces wherever they overlap, not
                // only where asked: its depth is the pair's proved film bound (none proved:
                // not shown under the resolution, refused).
                // An edge lying inside its coincident partner (`pair`) reads the same film.
                let depth = if (matches!(asked, Asked::Point) || pair) && paired.contains(&faces) {
                    pair_depth(ops, faces)
                } else {
                    depth
                };
                if depth >= zone {
                    return Err(thinner(faces));
                }
                // PF3319 (Brett 12-12, ruling (b): build valid, warn): a wall kept elsewhere,
                // pinched at a tangent section and proved under the resolution all along it, is
                // built as the four-fin edge D5 builds for surfaces tangent within rounding
                // (the pin's answer to the parallel holes a hair apart), named and recorded.
                // A lying edge's wall, or a section whose wall is not bounded along it, stays
                // refused.
                if !matches!(asked, Asked::Point) && solid_kept(kind) {
                    let along = spread.get(&faces).copied().unwrap_or(f64::INFINITY);
                    if !matches!(asked, Asked::Section) || depth + along >= zone {
                        return Err(thinner(faces));
                    }
                    thin.pinch(faces);
                    continue;
                }
                thin.lose(faces);
            }
            Reading::Pinched => return Err(thinner(faces)),
            Reading::Film { owner, bound } => thin.film(faces, owner, bound),
        }
    }
    // A lying piece that bounds a strip (`classify::strips`) stands off its face by no wall:
    // the strip's two pieces are one place and both go, so nothing is pinched (`PF2751`).
    for (_, l) in ff
        .lying
        .iter()
        .enumerate()
        .filter(|(i, _)| !strip_edges.contains(i))
    {
        stop.check()?;
        match pinched_corner(ops, ff, l, rule, labels, budget, stop)? {
            None => {}
            Some((faces, Reading::Film { owner, bound })) => thin.film(faces, owner, bound),
            Some((faces, _)) => return Err(thinner(faces)),
        }
        // The lump's depth is proved at the edge's ends (a line on a plane): gone only under
        // the resolution, else refused (ruling (e)), as a lost sliver at a contact.
        if let Some((faces, depth)) = dipped_corner(ops, ff, l, rule, labels, budget, stop)? {
            if depth >= zone {
                return Err(thinner(faces));
            }
            thin.lose(faces);
        }
    }
    Ok(thin)
}

/// Whether a convex edge lying inside a face of the other side stands off it by more than
/// rounding with a wall between them that the selection makes solid between two voids
/// (`PF2740`): the edge's operand void past the edge, the face's far side void. Stage 4 reads
/// the edge as lying on the face, so the build closes the wall into an edge of four fins, a
/// body touching itself where the exact one is a manifold wall: refused as a wall thinner
/// than the resolution pinched to an edge (`PF506`), as at a tangent section. A pocket's tool
/// whose top is tilted a hair below the plate's top is one: its top and the plate's are no
/// coincident pair (they part by more than the zone at its far side), and the edge at its
/// near side lies within the zone under the plate's top.
///
/// The edge is the closest approach of its operand to the face there where every face beside
/// it turns its outside toward the face or square to it (`u . out >= 0`, `u` from the edge
/// toward the face) and one does past rounding: the cell between holds none of the edge's
/// operand, the cell past the edge all of it (the edge is convex), the face's far side none.
/// An edge on the face within rounding (a wall of nothing, the four-fin edge `BO31b` builds),
/// running along the face's boundary (`PF1647`), beside a face that is the face's coincident
/// partner (that pair is asked as one above), or not proved convex is not asked here.
///
/// Its work is nothing where the selection loses no wall either way the edge could stand off
/// the face; else a foot on the face and on each face beside the edge, and a convexity
/// reading where the edge stands off past rounding.
///
/// The pair (`a`'s face, then `b`'s) with [`Reading::Pinched`] for a pinched wall, or with
/// [`Reading::Film`] where a face beside the edge lies under the resolution of the face over
/// its whole extent (Brett's sub-resolution ruling (a), (e)): the film between them is
/// dropped as a coincident pair's is, held to the result's connectivity ((c),
/// [`sheets_held`]) and recorded at its thickness ([`Film`]) (`PF2748`).
///
/// # Errors
///
/// The feet's errors.
fn pinched_corner(
    ops: Operands<'_>,
    ff: &FaceFace,
    l: &Lying,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([FaceId; 2], Reading)>, BooleanError> {
    if l.along.is_some() {
        return Ok(None);
    }
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let (own, other) = (ops.of(l.side), ops.of(l.side.other()));
    let edge = own.edge(l.edge).ok_or_else(defect)?;
    let beside: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let [f0, f1] = beside[..] else {
        return Ok(None);
    };
    if f0 == f1 {
        return Ok(None);
    }
    let pair = |f: FaceId| match l.side {
        Side::A => [f, l.face],
        Side::B => [l.face, f],
    };
    if ff
        .coincident
        .iter()
        .any(|c| c.faces == pair(f0) || c.faces == pair(f1))
        // the corner of a mouth (PF2887): its pieces are read as one place, as a coincident
        // pair's
        || ff.opened.contains(&pair(f0))
        || ff.opened.contains(&pair(f1))
    {
        return Ok(None);
    }
    // The cells either side of the face (`edge_side` the one the edge stands in, `far` the
    // other) and either side of the edge's operand near it (`out`, `inn`), each as the
    // membership it adds; then whether the wall between is lost: solid, with both cells
    // beside it void.
    let face_back = material_back(other, l.face)?;
    let own_back = material_back(own, f0)?;
    let lost = |in_front: bool| -> Result<bool, BooleanError> {
        let (edge_side, far, out, inn) = match l.side {
            Side::B => {
                let [front, back] = labels.face_cells(other, l.face)?;
                let (near, far) = if in_front {
                    (front, back)
                } else {
                    (back, front)
                };
                (near, far, Membership::NONE, labels.tool)
            }
            Side::A => {
                let [front, back] = labels.face_cells(own, f0)?;
                let (out, inn) = if own_back {
                    (front, back)
                } else {
                    (back, front)
                };
                let tool = |m: bool| {
                    if m { labels.tool } else { Membership::NONE }
                };
                (
                    tool(in_front != face_back),
                    tool(in_front == face_back),
                    out,
                    inn,
                )
            }
        };
        let solid = |m: Membership| (rule.solid)(m);
        Ok(solid(edge_side.union(out)) && !solid(far.union(out)) && !solid(edge_side.union(inn)))
    };
    if !(lost(true)? || lost(false)?) {
        return Ok(None);
    }
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(None);
    };
    let t = l.t.mid();
    let at = curve.point(t);
    let face = other.face(l.face).ok_or_else(defect)?;
    // perf: one foot on the face per lying piece inside it where the selection could lose the
    // wall (most subtractions with an edge on a face; PF2740).
    let (uv, foot, _) = surface_foot(face, l.side.other(), at, budget, stop)?;
    let Some(n) = face
        .surface()
        .normal(uv, [Approach::Above; 2])
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let s = (at - foot).dot(n);
    if s.abs() <= feet_rounding([face, own.face(f0).ok_or_else(defect)?], at) {
        return Ok(None);
    }
    // From the edge toward the face.
    let u = if s > 0.0 { -n } else { n };
    let mut toward = Vec::with_capacity(2);
    for f in [f0, f1] {
        let beside = own.face(f).ok_or_else(defect)?;
        let (uv, _, _) = surface_foot(beside, l.side, at, budget, stop)?;
        let Some(nf) = beside
            .surface()
            .normal(uv, [Approach::Above; 2])
            .map(scx_num::math::UnitVec3::as_vec)
        else {
            return Ok(None);
        };
        let out = if material_back(own, f)? { nf } else { -nf };
        toward.push((u.dot(out), f));
    }
    if toward.iter().any(|&(d, _)| d < -NORMAL_ROUNDING)
        || !toward.iter().any(|&(d, _)| d > NORMAL_ROUNDING)
    {
        return Ok(None);
    }
    if !lost(s > 0.0)? {
        return Ok(None);
    }
    // A face turned toward the face that lies under the resolution of it over its whole
    // extent is a film between them thinner than the resolution, not a wall pinched at the
    // edge: built as the faces on one another build (as a coincident pair is, `PF2684`), the
    // film of the face's operand, held and recorded as one (`PF2748`).
    let zone = own.resolution().zone().mm();
    for &(d, f) in &toward {
        if d <= NORMAL_ROUNDING {
            continue;
        }
        if let Some(bound) = within_plane(face.surface(), own.face(f).ok_or_else(defect)?, zone) {
            return Ok(Some((
                pair(f),
                Reading::Film {
                    owner: l.side,
                    bound,
                },
            )));
        }
    }
    // perf: one convexity reading per lying edge that stands off its face past rounding with
    // a wall the selection would lose (PF2740).
    let convex = scx_bodyq::convex_at_param(own, l.edge, t, PARALLEL_ANGLE_RAD)
        .is_ok_and(|c| c == scx_bodyq::Convexity::Convex);
    if !convex {
        return Ok(None);
    }
    let nearest = toward
        .iter()
        .max_by(|p, q| p.0.total_cmp(&q.0))
        .map_or(f0, |&(_, f)| f);
    Ok(Some((pair(nearest), Reading::Pinched)))
}

/// The most a solid between the coincident pair `faces` (`a`'s face, then `b`'s) can be
/// thick: their proved film bound ([`film_bound`]), infinite where none is proved. The solid
/// lies where the two faces overlap, so inside each face: the bound of `b`'s face off `a`'s
/// surface and that of `a`'s face off `b`'s both hold, and the smaller is taken (a plane a
/// millionth steep under a small cube's top stands far off it at its own far corners, but
/// not over the top, research 88 `BB1`). A planar face is bounded over the image of its uv
/// box, a parallelogram in its plane holding the face (an affine map); any other over its
/// box, which its records grow (a plane's heights over that would count the growth as film).
fn pair_depth(ops: Operands<'_>, [fa, fb]: [FaceId; 2]) -> f64 {
    let (Some(face_a), Some(face_b)) = (ops.a.face(fa), ops.b.face(fb)) else {
        return f64::INFINITY;
    };
    let within = |face: scx_brep::Face<'_>| match face.surface() {
        Surface::Plane(_) => face.uv_box().and_then(|b| {
            let (lo, hi) = (b.min(), b.max());
            scx_num::extent3d::Extent3d::hull(
                [(lo.x, lo.y), (lo.x, hi.y), (hi.x, lo.y), (hi.x, hi.y)]
                    .map(|(u, v)| face.surface().point(Point2::new(u, v))),
            )
        }),
        _ => face.bounding_box(),
    };
    let off = |on: scx_brep::Face<'_>, of: scx_brep::Face<'_>| {
        within(of)
            .and_then(|x| film_bound(on.surface(), of.surface(), &x))
            .map_or(f64::INFINITY, |f| f.bound)
    };
    off(face_a, face_b).min(off(face_b, face_a))
}

/// The refusal of a wall pinched to an edge of four fins, or of a solid not proved thinner
/// than the resolution, at `faces` (`a`'s face, then `b`'s).
fn thinner(faces: [FaceId; 2]) -> BooleanError {
    BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces })
}

/// Whether a convex edge lying on a planar face of the other side (inside it, or along its
/// boundary edge) dips through it past rounding, its operand's corner standing on the face's
/// material side, both planar faces beside it rising from it toward the face (`PF2867`): the
/// material of both operands between the edge and the face lies in the wedge of the two
/// faces' planes under the face's, a lump no thicker than the edge's depth, which the zone
/// bounds, and where
/// the selection makes it solid with both cells beside it void (the operands' own sides of
/// it, an intersection's) the build answers empty there, a lump removed whole: gone, as
/// the pin answers (Brett 12-12, `PF3173`; the strip cubes below the collapse offsets, the
/// corner of the turned cube 1e-7 to 5e-7 inside the other's face), recorded by the build
/// ([`Thin::lost`]), where the depth is proved under the zone: the pair with the lump's
/// depth, the largest of the lying piece's ends' heights under the face's plane with their
/// rounding (a line's height over a plane is affine along it, so largest at an end); infinite
/// for an edge that is not a line, whose deepest point is not proved (thin-review-2).
///
/// An edge beside a face that is the face's coincident partner, on the face within
/// rounding, not convex, with a face beside it falling away from the face (its material
/// reaching deeper than the edge), or with a face that is not a plane is not asked here.
///
/// Its work is nothing where the selection keeps the lump's cell or one beside it either
/// way the face could stand; else a foot on the face, and where the edge dips past rounding,
/// a foot and a normal on each face beside it and a convexity reading.
///
/// # Errors
///
/// The feet's errors.
fn dipped_corner(
    ops: Operands<'_>,
    ff: &FaceFace,
    l: &Lying,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([FaceId; 2], f64)>, BooleanError> {
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let (own, other) = (ops.of(l.side), ops.of(l.side.other()));
    let edge = own.edge(l.edge).ok_or_else(defect)?;
    let beside: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let [f0, f1] = beside[..] else {
        return Ok(None);
    };
    let plane =
        |f: Option<scx_brep::Face<'_>>| f.is_some_and(|f| matches!(f.surface(), Surface::Plane(_)));
    if f0 == f1 || !plane(other.face(l.face)) || !plane(own.face(f0)) || !plane(own.face(f1)) {
        return Ok(None);
    }
    let pair = |f: FaceId| match l.side {
        Side::A => [f, l.face],
        Side::B => [l.face, f],
    };
    if ff
        .coincident
        .iter()
        .any(|c| c.faces == pair(f0) || c.faces == pair(f1))
    {
        return Ok(None);
    }
    // The cells: inside both operands (between the edge and the face), inside the face's
    // operand alone (past the edge's faces) and inside the edge's alone (past the face).
    let face_back = material_back(other, l.face)?;
    let (both, face_only, edge_only) = match l.side {
        Side::B => {
            let [front, back] = labels.face_cells(other, l.face)?;
            let (inside, outside) = if face_back {
                (back, front)
            } else {
                (front, back)
            };
            (
                inside.union(labels.tool),
                inside,
                outside.union(labels.tool),
            )
        }
        Side::A => {
            let [front, back] = labels.face_cells(own, f0)?;
            let (out, inn) = if material_back(own, f0)? {
                (front, back)
            } else {
                (back, front)
            };
            (inn.union(labels.tool), out.union(labels.tool), inn)
        }
    };
    let solid = |m: Membership| (rule.solid)(m);
    if !(solid(both) && !solid(face_only) && !solid(edge_only)) {
        return Ok(None);
    }
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(None);
    };
    let t = l.t.mid();
    let at = curve.point(t);
    let Some(tangent) = curve.tangent_dir(t, Approach::Above) else {
        return Ok(None);
    };
    let tangent = tangent.as_vec();
    let face = other.face(l.face).ok_or_else(defect)?;
    // perf: one foot on the face per lying piece inside it where the selection would lose
    // the lump (intersections with an edge on a face; PF2867).
    let (uv, foot, _) = surface_foot(face, l.side.other(), at, budget, stop)?;
    let Some(n) = face
        .surface()
        .normal(uv, [Approach::Above; 2])
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    // From the edge toward the face: the face's outside, where the edge stands inside it.
    let up = if face_back { n } else { -n };
    let depth = (foot - at).dot(up);
    if depth <= feet_rounding([face, own.face(f0).ok_or_else(defect)?], at) {
        return Ok(None);
    }
    // Each face beside the edge: its outside normal, and its direction away from the edge
    // square to it (the side of the other face's outside it lies on, the edge convex).
    let mut outs = Vec::with_capacity(2);
    for f in [f0, f1] {
        let beside = own.face(f).ok_or_else(defect)?;
        let (uv, _, _) = surface_foot(beside, l.side, at, budget, stop)?;
        let Some(nf) = beside
            .surface()
            .normal(uv, [Approach::Above; 2])
            .map(scx_num::math::UnitVec3::as_vec)
        else {
            return Ok(None);
        };
        outs.push(if material_back(own, f)? { nf } else { -nf });
    }
    let [o0, o1] = outs[..] else {
        return Ok(None);
    };
    let away = |o: Vec3, other: Vec3| {
        let w = tangent.cross(o);
        if w.dot(other) > 0.0 { -w } else { w }
    };
    if [away(o0, o1), away(o1, o0)]
        .iter()
        .any(|w| w.dot(up) < -NORMAL_ROUNDING)
    {
        return Ok(None);
    }
    // perf: one convexity reading per lying edge that dips through its face past rounding
    // with a lump the selection would lose (PF2867).
    let convex = scx_bodyq::convex_at_param(own, l.edge, t, PARALLEL_ANGLE_RAD)
        .is_ok_and(|c| c == scx_bodyq::Convexity::Convex);
    if !convex {
        return Ok(None);
    }
    // The lump's depth: the lying piece's ends' heights under the face's plane, the most of
    // them with their rounding (thin-review-2: read at the middle alone it missed a tilted
    // edge's deeper end).
    let deepest = match (curve, face.surface()) {
        (scx_curve::Curve::Line(_), Surface::Plane(p)) => {
            let (o, pn) = (p.frame().origin(), p.frame().z().as_vec());
            let side = pn.dot(up);
            let own_face = own.face(f0).ok_or_else(defect)?;
            [l.t.min(), l.t.max()]
                .into_iter()
                .map(|t| {
                    let q = curve.point(t);
                    (o - q).dot(pn) * side + feet_rounding([face, own_face], q)
                })
                .fold(depth, f64::max)
        }
        _ => f64::INFINITY,
    };
    Ok(Some((pair(f0), deepest)))
}

/// How far the planar face `f` stands from the plane `of` at most, with rounding, where that
/// is proved under `zone` (the resolution) everywhere: a planar face's distance from a plane
/// is affine on it, so it is largest at a corner of its boundary; every boundary edge a line
/// (a straight NURBS curve too, [`scx_curve::Curve::as_line`]), each end read. `None` at or
/// past the zone (nothing at or above the resolution is removed, Brett's sub-resolution
/// ruling (e)), and for any other surface or edge.
fn within_plane(of: &Surface, f: scx_brep::Face<'_>, zone: f64) -> Option<f64> {
    let edges = f
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| Some(u.edge().shape()));
    plane_off(of, f.surface(), edges, zone)
}

/// [`within_plane`] for a face of the Boolean's draft (a piece the selection drops,
/// thin-review-2: its offset proved where it lies, not over its operand face's extent); an
/// edge the draft does not hold yet is not proved.
pub(crate) fn piece_within_plane(
    of: &Surface,
    f: scx_brep::Face<'_, scx_brep::Drafting<'_>>,
    zone: f64,
) -> Option<f64> {
    let edges = f
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| u.edge().and_then(scx_brep::Edge::shape));
    plane_off(of, f.surface(), edges, zone)
}

/// The most the planar `surface`, bounded by `edges`, stands off the plane `of`, read at the
/// edges' ends, with rounding, where under `zone` ([`within_plane`]).
fn plane_off<'e>(
    of: &Surface,
    surface: &Surface,
    edges: impl Iterator<Item = Option<&'e EdgeShape>>,
    zone: f64,
) -> Option<f64> {
    let (Surface::Plane(p), Surface::Plane(_)) = (of, surface) else {
        return None;
    };
    let (n, o) = (p.frame().z().as_vec(), p.frame().origin());
    let (mut far, mut reach) = (0.0_f64, 0.0_f64);
    for shape in edges {
        let Some(EdgeShape::Curve { curve, interval }) = shape else {
            return None;
        };
        let line = curve.as_line()?;
        for t in [interval.min(), interval.max()] {
            let q = line.point(t);
            far = far.max((q - o).dot(n).abs());
            reach = reach.max(q.x.abs()).max(q.y.abs()).max(q.z.abs());
        }
    }
    // The corners' heights are each a few roundings at the coordinates' magnitude.
    let bound = far + COORD_ROUNDINGS * f64::EPSILON * reach;
    (bound < zone).then_some(bound)
}

/// Below this offset of two feet along a normal is their rounding: a few units in the last
/// place of the coordinates of `at`, where the feet are taken, and of the analytic surfaces'
/// frame origins; and, where either face is a NURBS or procedural surface, whose foot is an
/// iterative inversion's, `EPS_REL` relative to the faces' own size (the pin's
/// `SM_EFF_ZERO`). Not relative to the distance from the origin, which read a lens 1e-6 thick
/// a million out as rounding and lost it (`MR1q`, 74 §106).
///
/// PF2924: a plane's, cylinder's, cone's, sphere's or torus's foot is a closed form (its
/// `invert`), a few roundings of its operands: the point and the frame's origin, the
/// distance between them standing within the sum of their magnitudes. A lens of two such
/// faces deeper than that is a lens, however much thinner than `EPS_REL` of their size (two
/// r5 balls 1e-11 into one another, PF2915).
pub(crate) fn feet_rounding(faces: [scx_brep::Face<'_>; 2], at: Point3) -> f64 {
    let inf = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    let mut origins = 0.0_f64;
    let mut iterative = false;
    for f in faces {
        match f.surface() {
            Surface::Plane(k) => origins = origins.max(inf(k.frame().origin())),
            Surface::Cylinder(k) => origins = origins.max(inf(k.frame().origin())),
            Surface::Cone(k) => origins = origins.max(inf(k.frame().origin())),
            Surface::Sphere(k) => origins = origins.max(inf(k.frame().origin())),
            Surface::Torus(k) => origins = origins.max(inf(k.frame().origin())),
            // A NURBS or procedural foot (and any kind to come) is an inversion's.
            _ => iterative = true,
        }
    }
    let coords = COORD_ROUNDINGS * f64::EPSILON * (inf(at) + 2.0 * origins);
    if !iterative {
        return coords;
    }
    let size = faces
        .into_iter()
        .filter_map(scx_brep::Face::bounding_box)
        .map(|b| {
            let d = b.size();
            d.x.max(d.y).max(d.z)
        })
        .fold(1.0_f64, f64::max);
    EPS_REL * size + coords
}

/// Where in the convex polygon `poly` a coincident pair is asked: its centroid, and unless the
/// two faces are the `same` surface, halfway from there to each corner.
fn across(poly: &[Point2], same: bool) -> Vec<Point2> {
    let Some(mid) = scx_ssi::analytic::centroid(poly) else {
        return Vec::new();
    };
    let corners = if same { &[][..] } else { poly };
    let toward = corners
        .iter()
        .map(|q| Point2::new(0.5 * (mid.x + q.x), 0.5 * (mid.y + q.y)));
    core::iter::once(mid).chain(toward).collect()
}

/// What a point [`thin_at_contacts`] asks stands for.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Asked {
    /// A touch point, or a point of a coincident pair: a sliver whose solid is kept
    /// elsewhere passes.
    Point,
    /// The middle of a tangent section: a wall between two voids is pinched to an edge.
    Section,
    /// The middle of an edge lying on a face of the other side, the edge's unit tangent
    /// there: as a section where the faces are tangent at the feet. With the edge's use by
    /// the face beside it on its own side, and the other face's boundary edge it runs along
    /// when it does ([`Beside`]).
    Lying(Vec3, Option<Beside>),
}

/// An edge lying along a boundary edge of a face of the other side (`PF1647`): the edge's
/// `side`, the sense of its use by the face beside it on that side (`own`), and the other
/// face's boundary edge it runs along with the sense of that face's use of it (`other`).
/// A use leaves into its face along `sense (N x T)` (`N` the surface's natural normal, `T`
/// the edge curve's tangent, as [`crate::stop::side`] reads it): two faces that leave the
/// line opposite ways abut there, one on each side of it, and no wall lies between them.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Beside {
    side: Side,
    own: Sense,
    edge: EdgeId,
    other: Sense,
}

/// Whether two surfaces an edge lies on could be tangent along it by the test the feet
/// would make, read exactly and before any foot (`PF506b`), so that flush and crossing
/// pairs take none. One surface on both sides stands apart nowhere (a part less itself).
/// A plane's normal is its frame's axis and turns by nothing; a cylinder's is square to its
/// axis everywhere and turns by at most the zone over its radius: two planes whose normals
/// disagree, or a plane whose normal leans off square to a cylinder's axis by more than
/// that, cross at an angle wherever the feet would fall. `true` otherwise, for the feet to
/// settle.
fn may_be_tangent(a: &Surface, b: &Surface, zone: f64) -> bool {
    if a == b {
        return false;
    }
    let plane_cylinder = |p: &scx_surface::Plane, c: &scx_surface::Cylinder| {
        p.frame().z().as_vec().dot(c.frame().z().as_vec()).abs()
            <= zone / c.radius().mm() + NORMAL_ROUNDING
    };
    match (a, b) {
        (Surface::Plane(pa), Surface::Plane(pb)) => {
            pa.frame()
                .z()
                .as_vec()
                .cross(pb.frame().z().as_vec())
                .length()
                <= NORMAL_ROUNDING
        }
        (Surface::Plane(p), Surface::Cylinder(c)) | (Surface::Cylinder(c), Surface::Plane(p)) => {
            plane_cylinder(p, c)
        }
        _ => true,
    }
}

/// The cells below, between and above two surfaces at a contact, each as the membership it
/// adds: `a`'s surface at 0 and `b`'s at `s` along `a`'s normal, `b`'s normal with
/// (`toward`) or against it. `a`'s face has the cells `[front, back]` either side; `b`'s
/// material is behind its face where `b_back`. A cell is `a`'s side of its face, the tool
/// added where it is on `b`'s material side.
pub(crate) fn slab(
    labels: Labels<'_>,
    [front, back]: [Membership; 2],
    b_back: bool,
    s: f64,
    toward: bool,
) -> [Membership; 3] {
    let cell = |h: f64| -> Membership {
        let m = if h > 0.0 { front } else { back };
        let in_front_of_b = ((h - s) > 0.0) == toward;
        if in_front_of_b == b_back {
            m
        } else {
            m.union(labels.tool)
        }
    };
    let (lo, hi) = (s.min(0.0), s.max(0.0));
    let width = hi - lo;
    [cell(lo - width), cell(0.5 * (lo + hi)), cell(hi + width)]
}

/// Whether the selection would lose a solid sliver at `at` between `faces`. The cells
/// are read first for each way the surfaces could lie (which crosses which, normals with or
/// against each other): where none loses a solid (a union, or a subtraction that keeps the
/// rest of the wall, `kept` answering so; at a tangent section it never does) the feet are
/// not taken. Surfaces no farther apart than `film` (beyond rounding) have no sliver between
/// them: the proved distance of the faces from the surfaces they were read as, 0 for faces
/// compared as they are.
#[expect(clippy::too_many_arguments, reason = "the build's read-only context")]
fn lost_sliver(
    ops: Operands<'_>,
    [fa, fb]: [FaceId; 2],
    at: Point3,
    asked: Asked,
    pair: bool,
    film: f64,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    kept: &dyn Fn(Membership) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reading, BooleanError> {
    let [front, back] = labels.face_cells(ops.a, fa)?;
    let b_back = material_back(ops.b, fb)?;
    // With `a`'s surface at 0 and `b`'s at `s` along `a`'s normal, `b`'s normal with
    // (`toward`) or against it: whether the cell between is solid, those either side void,
    // and no kept face bounds a solid cell of the between cell's kind (a wall thinned to the
    // resolution at a contact is one solid with the rest of its cell, and kept).
    let lost_as = |s: f64, toward: bool| {
        let [below, between, above] = slab(labels, [front, back], b_back, s, toward);
        let solid = |m: Membership| (rule.solid)(m);
        (solid(between) && !solid(below) && !solid(above) && !kept(between)).then_some(between)
    };
    let lost = |s: f64, toward: bool| lost_as(s, toward).is_some();
    if ![(1.0, true), (1.0, false), (-1.0, true), (-1.0, false)]
        .into_iter()
        .any(|(s, toward)| lost(s, toward))
    {
        return Ok(Reading::Clear);
    }
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let (Some(face_a), Some(face_b)) = (ops.a.face(fa), ops.b.face(fb)) else {
        return Err(defect());
    };
    let zone = ops.a.resolution().zone().mm();
    if matches!(asked, Asked::Lying(..))
        && !may_be_tangent(face_a.surface(), face_b.surface(), zone)
    {
        return Ok(Reading::Clear);
    }
    // Two planes an edge lies on (parallel, as `may_be_tangent` left them): their feet are
    // the point's projections and their normals their frames' axes, read exactly with no
    // inversion; a plane turns by nothing, so no bend is read.
    let planes = match (asked, face_a.surface(), face_b.surface()) {
        (Asked::Lying(..), Surface::Plane(pa), Surface::Plane(pb)) => Some((pa, pb)),
        _ => None,
    };
    let (na, nb, at_a, at_b) = if let Some((pa, pb)) = planes {
        let foot = |p: &scx_surface::Plane| {
            let n = p.frame().z().as_vec();
            (n, at - n * (at - p.frame().origin()).dot(n))
        };
        let ((na, at_a), (nb, at_b)) = (foot(pa), foot(pb));
        (na, nb, at_a, at_b)
    } else {
        // The surfaces' feet only: where they lie against their faces is not read.
        let (uv_a, at_a, _) = surface_foot(face_a, Side::A, at, budget, stop)?;
        let (uv_b, at_b, _) = surface_foot(face_b, Side::B, at, budget, stop)?;
        let normal = |face: scx_brep::Face<'_>, uv| {
            face.surface()
                .normal(uv, [Approach::Above; 2])
                .map(scx_num::math::UnitVec3::as_vec)
        };
        // No normal (a cone's apex): nothing to read, as stage 4 read nothing.
        let (Some(na), Some(nb)) = (normal(face_a, uv_a), normal(face_b, uv_b)) else {
            return Ok(Reading::Clear);
        };
        if let Asked::Lying(tangent, _) = asked {
            // Tangent where the normals at the feet agree within what the feet's distance
            // along the line, at most the zone, turns them by (each surface's largest
            // curvature times the zone), plus rounding: else the faces cross at an angle there
            // and stand as no sliver.
            let bend = |face: scx_brep::Face<'_>, uv| {
                face.surface()
                    .normal_curvature(uv, [Approach::Above; 2], tangent)
                    .map(|b| b.largest)
            };
            let (Some(ka), Some(kb)) = (bend(face_a, uv_a), bend(face_b, uv_b)) else {
                return Ok(Reading::Clear);
            };
            if na.cross(nb).length() > (ka + kb) * zone + NORMAL_ROUNDING {
                return Ok(Reading::Clear);
            }
        }
        (na, nb, at_a, at_b)
    };
    // perf: one curve inversion per edge lying along the other face's edge that passes the
    // cells test (PF1647).
    if let Asked::Lying(tangent, Some(beside)) = asked
        && abut(ops, beside, tangent, at, [na, nb], budget, stop)?
    {
        return Ok(Reading::Clear);
    }
    let s = (at_b - at_a).dot(na);
    let toward = na.dot(nb) > 0.0;
    // The film between a coincident pair (PF2684: a counterbore's ring over a pilot hole its
    // inner wall is a copy of, 4.6e-10 off axis). Here the edge lies inside its partner face
    // and stands within the zone of it. Where, in either order, the wall between is of one
    // operand's material alone (one bit of the cell: a film of two operands' material is a
    // lens, read on as below) and stands between two voids of the result, and the two
    // surfaces are proved within the zone of each other over the whole of `b`'s face, the
    // copies are one surface to the resolution: the result is the one built for them exactly
    // on one another, the film dropped. The build answers for what that drops ([`Film`]).
    if pair && s.abs() <= zone {
        let h = if s == 0.0 { 1.0 } else { s };
        let walls = [lost_as(h, toward), lost_as(-h, toward)];
        let owner = walls.into_iter().flatten().next();
        let single = owner
            .filter(|m| m.bits().is_power_of_two() && walls.into_iter().flatten().all(|w| w == *m));
        let read = face_b
            .bounding_box()
            .and_then(|x| film_bound(face_a.surface(), face_b.surface(), &x));
        // Two copies within their feet's rounding over the whole pair (the bound less its own
        // rounding, PF2924) stand apart nowhere: no film, nothing dropped (as the rounding
        // below passes one at the point asked).
        if read.is_some_and(|f| f.bound - f.rounding <= film + feet_rounding([face_a, face_b], at))
        {
            return Ok(Reading::Clear);
        }
        let bound = read.map(|f| f.bound);
        if let (Some(m), Some(bound)) = (single, bound)
            && bound <= zone
        {
            let owner = if m == labels.tool { Side::B } else { Side::A };
            return Ok(Reading::Film { owner, bound });
        }
    }
    // Below this `s` is the feet's rounding. What a net was proved within of the surface it
    // was read as says no more than that of a film beside it, so `film` (0 for surfaces
    // compared as they are) passes too.
    if s.abs() <= film + feet_rounding([face_a, face_b], at) {
        return Ok(Reading::Clear);
    }
    Ok(match lost_as(s, toward) {
        Some(kind) => Reading::Lost {
            kind,
            depth: s.abs() + feet_rounding([face_a, face_b], at),
        },
        None => Reading::Clear,
    })
}

/// What [`lost_sliver`] read at a contact.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Reading {
    /// No sliver lost.
    Clear,
    /// A solid sliver of cell `kind` lost, `depth` thick where read (`|s|` and the feet's
    /// rounding): gone where its kind is kept nowhere and it is under the resolution, else a
    /// wall pinched to an edge (PF3173).
    Lost { kind: Membership, depth: f64 },
    /// A wall pinched to an edge of four fins at a convex edge lying on a face
    /// ([`pinched_corner`]).
    Pinched,
    /// The film between a coincident pair, or between a planar face and the plane a convex
    /// edge of its operand lies on ([`pinched_corner`]), of one operand's material alone
    /// (`owner`'s), proved no thicker than `bound` over the whole of the pair: built as the
    /// copies on one another, the film dropped ([`Film`]).
    Film { owner: Side, bound: f64 },
}

/// What the build may drop between coincident pairs (`a`'s face, then `b`'s): the films
/// [`thin_at_contacts`] records ([`Film`]); the pairs with a wall between two voids
/// (`walls`: those films, and the films [`crate::removed::films`] reads as opened) or a gap
/// between two solids (`gaps`: read as closed) somewhere. Their dropped pieces are held to
/// the result's connectivity ([`sheets`], [`sheets_held`], PF2784). Of those, the pairs of
/// lone pieces alone (`lone`: a piece lying on a face of the other side, no coincident pair
/// or strip, PF2783's reading) are held only against a lump or shell removed whole
/// (`PF2867`).
/// `lost` holds each pair (`a`'s face, then `b`'s) at which a solid proved thinner than the
/// resolution, of a kind no kept face bounds, was read lost, in the order read: gone, built
/// without and recorded by the build (Brett 12-12, PF3173).
#[derive(Debug, Default)]
pub(crate) struct Thin {
    pub(crate) films: Vec<Film>,
    pub(crate) walls: BTreeSet<[FaceId; 2]>,
    pub(crate) gaps: BTreeSet<[FaceId; 2]>,
    pub(crate) lone: BTreeSet<[FaceId; 2]>,
    pub(crate) lost: Vec<[FaceId; 2]>,
    /// Each pair (`a`'s face, then `b`'s) at whose tangent section a wall kept elsewhere,
    /// proved thinner than the resolution along it, is pinched to an edge of four fins: built
    /// so (D5), its pieces named and the result recording it (Brett 12-12 ruling (b),
    /// PF3319).
    pub(crate) pinched: Vec<[FaceId; 2]>,
}

impl Thin {
    /// A wall pinched at `faces`, recorded once (PF3319).
    fn pinch(&mut self, faces: [FaceId; 2]) {
        if !self.pinched.contains(&faces) {
            self.pinched.push(faces);
        }
    }

    /// A solid lost at `faces`, recorded once (PF3173).
    fn lose(&mut self, faces: [FaceId; 2]) {
        if !self.lost.contains(&faces) {
            self.lost.push(faces);
        }
    }

    /// The film between `faces`, of `owner`'s material, no thicker than `bound`: a wall whose
    /// dropped pieces are held to the result's connectivity, recorded at the largest bound
    /// read on the pair.
    fn film(&mut self, faces: [FaceId; 2], owner: Side, bound: f64) {
        self.walls.insert(faces);
        match self.films.iter_mut().find(|f| f.faces == faces) {
            Some(f) => f.bound = f.bound.max(bound),
            None => self.films.push(Film {
                faces,
                owner,
                bound,
            }),
        }
    }
}

/// A film [`thin_at_contacts`] let the build drop (PF2684, PF2748): between the coincident
/// pair `faces` (`a`'s, then `b`'s), or a planar face and the plane a convex edge of its
/// operand lies on ([`pinched_corner`]), of `owner`'s material alone, between two voids of
/// the result, and no thicker than `bound` mm anywhere over the pair. The build answers for
/// it: its dropped pieces are held to the result's connectivity ([`sheets_held`]), and the
/// edges of the pair's kept pieces are recorded as off the exact result by `bound`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Film {
    pub(crate) faces: [FaceId; 2],
    pub(crate) owner: Side,
    pub(crate) bound: f64,
}

/// A piece on a face of the other side that the selection dropped (PF2784), read before it
/// went: its `side`'s operand face `of`, the other side's operand faces whose pieces share
/// an edge with it (`across`: the face it lies on is among them), whether the cells either
/// side of it are solid (a dropped piece has both sides of one kind) and the edges it used.
pub(crate) struct Dropped {
    pub(crate) side: Side,
    pub(crate) of: FaceId,
    pub(crate) across: BTreeSet<FaceId>,
    pub(crate) solid: bool,
    pub(crate) edges: Vec<EdgeId>,
    /// For each face of `across` (the other side's) whose plane the piece is proved to lie
    /// under the zone of, that offset ([`piece_within_plane`]; thin-review-2).
    pub(crate) off: BTreeMap<FaceId, f64>,
}

impl Dropped {
    /// Whether the piece is one of `pair`'s (`a`'s face, then `b`'s).
    fn on(&self, pair: [FaceId; 2]) -> bool {
        let (own, other) = match self.side {
            Side::A => (pair[0], pair[1]),
            Side::B => (pair[1], pair[0]),
        };
        own == self.of && self.across.contains(&other)
    }
}

/// One connected sheet of what the build drops between coincident pairs (PF2784, Brett's
/// sub-resolution ruling (c)): a wall thinner than the resolution between two voids
/// (`wall`), or a gap thinner than it between two solids, collapsed onto the pair. `faces` is
/// one of its pairs, named in a refusal; `beside` the kept faces along its outline, the edges
/// its pieces use once (an edge between two of its pieces, or a seam, is inside it); for a
/// closed sheet, which uses no edge once, the kept faces at any of its edges (PF3189).
/// `lone` where every piece of it is on pairs of [`Thin::lone`] alone. `proved` where every
/// piece of it lies on a pair whose offset is proved under the zone (a film's bound, else the
/// piece's own corners' heights over the other face's plane, [`Dropped::off`], else the
/// pair's [`pair_depth`]): only such a sheet may remove a lump or a body whole
/// (thin-review-2; Brett's ruling (e), nothing at or above the resolution is removed).
#[derive(Debug)]
pub(crate) struct Sheet {
    pub(crate) faces: [FaceId; 2],
    pub(crate) wall: bool,
    pub(crate) beside: BTreeSet<FaceId>,
    pub(crate) lone: bool,
    pub(crate) proved: bool,
}

/// The sheets the build drops: the `dropped` pieces of the pairs `thin` read a wall on with
/// both their sides void, and of those it read a gap on with both sides solid, joined across
/// the edges they share; each with the faces of the draft (`uses`, each face's edges: the
/// kept ones, after the selection) along its outline. Nothing for a build that drops none.
pub(crate) fn sheets(
    ops: Operands<'_>,
    dropped: &[Dropped],
    thin: &Thin,
    uses: impl Iterator<Item = (FaceId, Vec<EdgeId>)>,
) -> Vec<Sheet> {
    let pieces: Vec<(usize, bool)> = dropped
        .iter()
        .enumerate()
        .filter(|(_, d)| {
            let pairs = if d.solid { &thin.gaps } else { &thin.walls };
            pairs.iter().any(|&p| d.on(p))
        })
        .map(|(i, d)| (i, !d.solid))
        .collect();
    if pieces.is_empty() {
        return Vec::new();
    }
    // Each sheet: its pieces, joined across shared edges (of one kind), by search.
    let mut at: BTreeMap<(bool, EdgeId), Vec<usize>> = BTreeMap::new();
    for &(i, wall) in &pieces {
        for &e in dropped.get(i).map_or(&[][..], |d| &d.edges[..]) {
            at.entry((wall, e)).or_default().push(i);
        }
    }
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    let mut sheets: Vec<(Sheet, BTreeSet<EdgeId>)> = Vec::new();
    for &(first, wall) in &pieces {
        if !seen.insert(first) {
            continue;
        }
        let mut uses_of: BTreeMap<EdgeId, usize> = BTreeMap::new();
        let mut todo = vec![first];
        let mut faces = None;
        let mut lone = true;
        let mut proved = true;
        let zone = ops.a.resolution().zone().mm();
        while let Some(i) = todo.pop() {
            let Some(d) = dropped.get(i) else {
                continue;
            };
            let pairs = if d.solid { &thin.gaps } else { &thin.walls };
            if faces.is_none() {
                faces = pairs.iter().find(|&&p| d.on(p)).copied();
            }
            // perf: a film's bound, else one pair_depth per pair of a dropped piece (a few
            // corner reads; only builds that drop a sheet).
            proved &= pairs.iter().filter(|&&p| d.on(p)).any(|&p| {
                let other = match d.side {
                    Side::A => p[1],
                    Side::B => p[0],
                };
                let bound = thin
                    .films
                    .iter()
                    .find(|f| f.faces == p)
                    .map(|f| f.bound)
                    .or_else(|| d.off.get(&other).copied())
                    .unwrap_or_else(|| pair_depth(ops, p));
                bound < zone
            });
            lone &= pairs
                .iter()
                .filter(|&&p| d.on(p))
                .all(|p| thin.lone.contains(p));
            for &e in &d.edges {
                *uses_of.entry(e).or_default() += 1;
                for &j in at.get(&(wall, e)).into_iter().flatten() {
                    if seen.insert(j) {
                        todo.push(j);
                    }
                }
            }
        }
        // A sheet with no edge used once is closed: a wall opened at a pinch whose pieces on
        // both faces are dropped (a hole's flat end within the zone of a bore, PF3189). Its
        // neighbours are the kept faces at its edges, where the mouth's lines meet them.
        let once: BTreeSet<EdgeId> = uses_of
            .iter()
            .filter(|&(_, &n)| n == 1)
            .map(|(&e, _)| e)
            .collect();
        let outline = if once.is_empty() {
            uses_of.into_keys().collect()
        } else {
            once
        };
        if let Some(faces) = faces {
            sheets.push((
                Sheet {
                    faces,
                    wall,
                    beside: BTreeSet::new(),
                    lone,
                    proved,
                },
                outline,
            ));
        }
    }
    for (face, edges) in uses {
        for (sheet, outline) in &mut sheets {
            if edges.iter().any(|e| outline.contains(e)) {
                sheet.beside.insert(face);
            }
        }
    }
    sheets.into_iter().map(|(s, _)| s).collect()
}

/// Whether each weld (PF2785, [`crate::weld`]) leaves one solid: the kept pieces of its two
/// faces (draft ids, `live` mapping each to the face of `body` it became) bound one solid
/// region between them. The weld's curve joins them by construction; a build that still
/// parts them is refused, never returned as two solids where the exact one is one.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] on the weld's faces where the pieces bound more
/// than one solid region, or none is found.
pub(crate) fn welds_held(
    body: &Brep,
    live: impl Fn(FaceId) -> FaceId,
    welds: &[(Vec<FaceId>, [FaceId; 2])],
) -> Result<(), BooleanError> {
    for (pieces, faces) in welds {
        let mut regions = BTreeSet::new();
        for face in pieces.iter().filter_map(|&f| body.face(live(f))) {
            for s in [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back] {
                let region = face.shell(s).region();
                if region.is_solid() {
                    regions.insert(region.id());
                }
            }
        }
        if regions.len() != 1 {
            return Err(BooleanError::Refused(
                BooleanRefusal::ThinnerThanResolution { faces: *faces },
            ));
        }
    }
    Ok(())
}

/// Whether dropping the `sheets` leaves the result one where it was one, read on the built
/// `body` (PF2784), `live` mapping a kept face to the face of `body` it became. A wall's
/// neighbours are the solid regions of the result beside it, across its outline: one, and it
/// was a skin of that solid; none, and it was a lump of its own, removed; two or more, and it
/// was the only bridge between them, the body split. A gap's are the void regions beside it:
/// none, and it was a void shell of its own, closed. By Brett's 12-12 ruling (PF3173,
/// amending the 12-10 ruling's (c)) geometry thinner than the resolution is gone: a lump or a
/// whole body removed (an empty result: the strip cubes' wedge, intersected, as the pin
/// answers) and a void shell closed are the answer, named where the build left them out,
/// where the sheet is proved under the zone ([`Sheet::proved`]; ruling (e): nothing at or
/// above the resolution is removed, and a recorded accuracy does not widen it,
/// thin-review-2); an unproved one is refused. So is a body split by a wall's opening:
/// built as the solids either side where the sheet is proved, else refused
/// `ThinnerThanResolution` (PF3319, Brett 12-12 ruling (b)). A lone piece's sheet
/// ([`Sheet::lone`], `PF2867`) beside two solids stays as built (the pin's grooved-target
/// wedge cuts, #22878/#21931, keep a groove sliver on the wedge's plane, the cut two
/// leftovers).
///
/// A face beside a sheet that a later stage collapsed as a lens or a strip is read as the
/// face across that took its place (`live`), one of its own shell, so with the same regions
/// either side (PF2857: the screw's crevice beside its hole's film). One that `live` does not
/// lead to a face of the body is refused the same way, never read as fewer neighbours.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] as above.
pub(crate) fn sheets_held(
    body: &Brep,
    live: impl Fn(FaceId) -> FaceId,
    sheets: &[Sheet],
) -> Result<(), BooleanError> {
    // An empty result splits nothing: every sheet in it went with the rest, a body removed
    // whole, which only a sheet proved under the zone may remove (thin-review-2).
    let empty = body.faces().next().is_none();
    for sheet in sheets.iter().filter(|s| s.wall) {
        let refused =
            || BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces: sheet.faces });
        if empty {
            if !sheet.proved {
                return Err(refused());
            }
            continue;
        }
        let mut regions = BTreeSet::new();
        for &f in &sheet.beside {
            let face = body.face(live(f)).ok_or_else(refused)?;
            for s in [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back] {
                let region = face.shell(s).region();
                if region.is_solid() {
                    regions.insert(region.id());
                }
            }
        }
        // A lump removed whole, or a body split in two or more (PF3319, Brett 12-12 ruling
        // (b): the bridge is gone, the solids either side built apart, each valid, the
        // film's record naming it), needs its sheet proved under the zone; a lone piece's
        // sheet beside two solids stays as built.
        let removes = regions.is_empty() || (regions.len() > 1 && !sheet.lone);
        if removes && !sheet.proved {
            return Err(refused());
        }
    }
    Ok(())
}

/// What [`film_bound`] reads.
#[derive(Debug, Clone, Copy, PartialEq)]
struct FilmBound {
    /// The largest distance, with rounding.
    bound: f64,
    /// The rounding `bound` carries.
    rounding: f64,
}

/// The largest distance from any point of `b`'s surface inside `within` to `a`'s surface,
/// with rounding, where the two are cylinders, balls or planes; `None` for any other pair, whose
/// film is not bounded here.
///
/// Two cylinders (axes `LA`, `LB`, radii `rA`, `rB`): a point `q` of `b`'s at `rB` from `LB`
/// is within `rB + |c LA|` of `LA` (`c` its foot on `LB`) and at least `rB - |f LB|` (`f`
/// its foot on `LA`), so off `a`'s surface by at most `|rA - rB|` plus the larger of the two
/// lines' distances from each other over the heights `within` spans on each; a point's
/// distance from a line is convex along another line, so those are read at the heights'
/// ends. Two planes: `a`'s height of `within`'s corners, an affine function's largest over
/// the box.
fn film_bound(a: &Surface, b: &Surface, within: &scx_num::extent3d::Extent3d) -> Option<FilmBound> {
    let corners = within.corners();
    let reach = corners
        .iter()
        .flat_map(|c| [c.x.abs(), c.y.abs(), c.z.abs()])
        .fold(0.0_f64, f64::max);
    let rounding = COORD_ROUNDINGS * f64::EPSILON * reach * 4.0;
    let height = |o: Point3, z: Vec3| {
        corners
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| {
                let h = (*c - o).dot(z);
                (lo.min(h), hi.max(h))
            })
    };
    match (a, b) {
        (Surface::Cylinder(ca), Surface::Cylinder(cb)) => {
            let line = |c: &scx_surface::Cylinder| (c.frame().origin(), c.frame().z().as_vec());
            let ((oa, za), (ob, zb)) = (line(ca), line(cb));
            let off = |o: Point3, z: Vec3, (p, d): (Point3, Vec3)| {
                let (lo, hi) = height(o, z);
                [lo, hi]
                    .into_iter()
                    .map(|t| (o + z * t - p).cross(d).length())
                    .fold(0.0_f64, f64::max)
            };
            let apart = off(ob, zb, (oa, za)).max(off(oa, za, (ob, zb)));
            Some(FilmBound {
                bound: (ca.radius().mm() - cb.radius().mm()).abs() + apart + rounding,
                rounding,
            })
        }
        // Two balls (centres `cA`, `cB`): a point of `b`'s is `rB` from `cB`, so within
        // `rB + |cA cB|` of `cA` and at least `rB - |cA cB|`: off `a`'s by at most
        // `|rA - rB| + |cA cB|` (PF3173).
        (Surface::Sphere(sa), Surface::Sphere(sb)) => Some(FilmBound {
            bound: (sa.radius().mm() - sb.radius().mm()).abs()
                + sa.frame().origin().distance(sb.frame().origin())
                + rounding,
            rounding,
        }),
        (Surface::Plane(pa), Surface::Plane(_)) => {
            let (o, n) = (pa.frame().origin(), pa.frame().z().as_vec());
            let (lo, hi) = height(o, n);
            Some(FilmBound {
                bound: lo.abs().max(hi.abs()) + rounding,
                rounding,
            })
        }
        _ => None,
    }
}

/// Whether the face beside a lying edge and the face whose boundary edge it runs along
/// ([`Beside`]) leave the line opposite ways at `at`, their natural normals there `[na, nb]`
/// (`a`'s face's, then `b`'s): each lies on its own side of the line, so nothing lies between
/// them. Both directions lie in the faces' common tangent plane square to the line, so they
/// agree or oppose; read at the point the lying edge is asked at, as the feet are. One foot on
/// the other edge.
///
/// # Errors
///
/// The edge search's budget and stop, and [`BooleanUnsupported::Nurbs`] for a NURBS edge
/// whose weights are not all positive.
fn abut(
    ops: Operands<'_>,
    beside: Beside,
    tangent: Vec3,
    at: Point3,
    [na, nb]: [Vec3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let other = beside.side.other();
    let Some(edge) = ops.of(other).edge(beside.edge) else {
        return Err(BooleanError::Defect(BooleanDefect::Build));
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    budget.charge(1)?;
    let t = curve
        .invert_within(at, Some(interval), budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(x) => BooleanError::of_budget(x),
            CurveError::Stopped => BooleanError::Cancelled,
            _ => nurbs_at(edge.id(), other, NurbsSite::CurveSearch),
        })?
        .foot()
        .at;
    let Some(along) = curve.tangent_dir(t, Approach::Above) else {
        return Ok(false);
    };
    let (n_own, n_other) = match beside.side {
        Side::A => (na, nb),
        Side::B => (nb, na),
    };
    let leave_own = n_own.cross(tangent) * beside.own.sign();
    let leave_other = n_other.cross(along.as_vec()) * beside.other.sign();
    Ok(leave_own.dot(leave_other) < 0.0)
}

/// The operands' faces stage 4 found coincident with a face of the other side over a patch,
/// `a`'s then `b`'s: the only faces a result cell of no volume can be bounded by (see
/// [`encloses_volume`]).
pub(crate) fn near_faces(ff: &FaceFace) -> BTreeSet<(Side, FaceId)> {
    ff.coincident
        .iter()
        .flat_map(|c| [(Side::A, c.faces[0]), (Side::B, c.faces[1])])
        .collect()
}

/// Defect unless every solid region of `body` encloses a certified volume above the cube of
/// its resolution: its shells' signed volumes, each refined until it excludes zero, sum above
/// it. A region whose shell scx-mass cannot read (a face with no series form) is passed: the
/// guard answers only where the enclosure does.
///
/// A closed shell encloses no volume only where its faces lie within coincidence of each
/// other over patches: faces that cross transversally, or meet tangentially along a curve or
/// at a point, bound a cell of some volume (a sliver at a tangent contact is
/// [`thin_at_contacts`]' to refuse). So a region is asked only where every face of its shells
/// is `near` (its draft face's operand face is one of [`near_faces`], or it has none); a
/// region with a face that is not is passed unasked, which keeps the guard's cost (a sign
/// enclosure per shell) off every Boolean but those whose result is all coincident faces.
///
/// # Errors
///
/// [`BooleanDefect::NoVolume`]; the budget and the stop flag.
pub(crate) fn encloses_volume(
    body: &Brep,
    near: impl Fn(FaceId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let zone = body.resolution().zone().mm();
    let floor = zone * zone * zone;
    let mut scratch = scx_brep::op::Scratch::new();
    for region in body.regions().filter(|r| r.is_solid()) {
        if !region
            .shells()
            .all(|s| s.faces().all(|(f, _)| near(f.id())))
        {
            continue;
        }
        let no_volume = || {
            BooleanError::Defect(BooleanDefect::NoVolume {
                region: region.id(),
            })
        };
        let mut hi = 0.0;
        for shell in region.shells() {
            match scx_mass::volume_signed(body, shell.id(), &mut scratch, budget, stop) {
                Ok(v) if v.sign == Sign::Zero => return Err(no_volume()),
                Ok(v) => hi += v.hi,
                Err(MassError::Unsupported(MassUnsupported::SignUndecided { .. })) => {
                    return Err(no_volume());
                }
                Err(MassError::Exhausted { limit }) => {
                    return Err(BooleanError::Exhausted { limit });
                }
                Err(MassError::Cancelled) => return Err(BooleanError::Cancelled),
                Err(_) => return Ok(()),
            }
        }
        if hi <= floor {
            return Err(no_volume());
        }
    }
    Ok(())
}
