// Written for solidcorex. Apache-2.0.
//! The mitre turn that ends on an end face (row `PF1619`; the pin's
//! `blend_corner::end_face_mitre` and `FilletCorner::make_end_face_mitre_topology`).

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_surface::{CurveSurfaceHit, Surface, SurfaceError, intersect_curve, pcurve_of};

use crate::corner::{At, CornerError, axis, meet_two, plane_cut};
use crate::plan::Character;
use crate::turn::{
    crossing, curve_foot, face, face_mut, in_run, march_rounds, meet_three, rail_foot, side_cut,
    trim,
};
use crate::{BlendFace, Corner, CornerKind, FaceEnd, FaceRail, Rib};

/// The ring of four faces round the vertex of an end-face mitre.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Ring {
    /// T: the face both rounds share.
    pub(crate) common: FaceId,
    /// W and C: each round's other face, in the order of the blended edges.
    pub(crate) walls: [FaceId; 2],
    /// F: the face between the two side edges.
    pub(crate) end: FaceId,
    /// Each wall's side edge (between it and F), in the order of `walls`.
    pub(crate) sides: [EdgeId; 2],
}

fn two_faces(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let fs: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    fs.try_into().ok()
}

/// The ring at `v` of the blended edges `blended`.
pub(crate) fn ring(body: &Brep, v: VertexId, blended: [EdgeId; 2]) -> Option<Ring> {
    let vertex = body.vertex(v)?;
    let mut others: Vec<EdgeId> = Vec::with_capacity(2);
    for e in vertex.edges() {
        let id = e.id();
        if !blended.contains(&id) && !others.contains(&id) {
            others.push(id);
        }
    }
    let [x, y] = others.as_slice() else {
        return None;
    };
    let [fa, fb] = blended.map(|e| two_faces(body, e));
    let (fa, fb) = (fa?, fb?);
    let shared: Vec<FaceId> = fa.iter().copied().filter(|f| fb.contains(f)).collect();
    let [common] = shared.as_slice() else {
        return None;
    };
    let other = |pair: [FaceId; 2], not: FaceId| pair.into_iter().find(|f| *f != not);
    let walls = [other(fa, *common)?, other(fb, *common)?];
    let side_of = |w: FaceId| {
        [*x, *y]
            .into_iter()
            .find(|e| two_faces(body, *e).is_some_and(|p| p.contains(&w)))
    };
    let sides = [side_of(walls[0])?, side_of(walls[1])?];
    if sides[0] == sides[1] {
        return None;
    }
    let ends = [
        other(two_faces(body, sides[0])?, walls[0])?,
        other(two_faces(body, sides[1])?, walls[1])?,
    ];
    let end = ends[0];
    let all = [*common, walls[0], walls[1], end];
    let distinct = all
        .iter()
        .enumerate()
        .all(|(i, f)| !all.iter().skip(i + 1).any(|g| g == f));
    (ends[1] == end && distinct).then_some(Ring {
        common: *common,
        walls,
        end,
        sides,
    })
}

/// Whether the turn at `corner` is the mitre that ends on its end face.
pub(crate) fn takes(body: &Brep, corner: &Corner) -> bool {
    let ([a, b], [_, _]) = (corner.blended(), corner.others()) else {
        return false;
    };
    matches!(corner.kind(), CornerKind::Turn) && ring(body, corner.vertex(), [*a, *b]).is_some()
}

/// Why an end-face mitre (row `PF1619`) is refused: the pin's `CornerStep::EndFaceMitre*`
/// refusals, each decided from its own geometry before the corner is built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum EndFaceStep {
    /// The rounds' rails on the face they share do not cross beside the vertex
    /// (`EndFaceMitreRailsDoNotCrossAhead`): there is no mitre's start.
    RailsDoNotCross,
    /// As [`Self::RailsDoNotCross`], where the blended edges run on into each other at the
    /// vertex (`EndFaceMitreRailsRunOn`): their rounds would meet in a step on the end face,
    /// which is not built.
    RailsRunOn,
    /// As [`Self::RailsDoNotCross`], where the blended edges leave the vertex along one
    /// tangent (`EndFaceMitreEdgesTurnBack`): the face they share closes to a cusp there.
    EdgesTurnBack,
    /// A side edge is not of the rounds' convexity (`EndFaceMitreSideEdgeOtherConvexity`).
    SideEdgeOtherConvexity,
    /// A round's rail on its other face does not end on its side edge
    /// (`EndFaceMitreRailMissesSideEdge`).
    RailMissesSideEdge,
    /// A round's rail on its other face meets the other round, at their crossing nearest the
    /// vertex, inside that face (`EndFaceMitreCreaseLeavesRound`): the crease crosses that
    /// rail there and leaves the round before it reaches the end face.
    CreaseLeavesRound,
    /// No point common to both rounds and the end face is found
    /// (`EndFaceMitreCreaseEndNotFound`): not found is not a decision about the rounds.
    CreaseEndNotFound,
    /// The common point is not inside the end face, not strictly inside both rounds or not
    /// on the vertex's side of the mitre's start (`EndFaceMitreCreaseEndOffEndFace`).
    CreaseEndOffEndFace,
}

impl core::fmt::Display for EndFaceStep {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::RailsDoNotCross => "the rounds' rails on their shared face do not cross",
            Self::RailsRunOn => "the blended edges run on into each other at the vertex",
            Self::EdgesTurnBack => "the blended edges leave the vertex along one tangent",
            Self::SideEdgeOtherConvexity => "a side edge is of the other convexity",
            Self::RailMissesSideEdge => "a round's rail does not end on its side edge",
            Self::CreaseLeavesRound => "the rounds' crease leaves a round before the end face",
            Self::CreaseEndNotFound => "the rounds' crease is not found to meet the end face",
            Self::CreaseEndOffEndFace => "the rounds' crease meets the end face off the corner",
        })
    }
}

fn refused(step: EndFaceStep) -> CornerError {
    CornerError::EndFace(step)
}

/// Why rails on T that do not cross are refused, named from the blended edges `a` and `b` at
/// `v` as the pin's `classify` names it: edges whose tangents there are parallel
/// ([`crate::chain::touch`], the chain's joint test) run on into each other where they leave
/// `v` in opposite senses ([`EndFaceStep::RailsRunOn`]) and turn back where they leave it in
/// one ([`EndFaceStep::EdgesTurnBack`]); any other pair is [`EndFaceStep::RailsDoNotCross`].
/// Read only on that refusal.
fn not_crossing(body: &Brep, [a, b]: [EdgeId; 2], v: VertexId) -> EndFaceStep {
    if !crate::chain::touch(body, a, b, v).unwrap_or(false) {
        return EndFaceStep::RailsDoNotCross;
    }
    match (
        crate::runout::leaving(body, a, v),
        crate::runout::leaving(body, b, v),
    ) {
        (Some(ta), Some(tb)) if ta.dot(tb) < 0.0 => EndFaceStep::RailsRunOn,
        (Some(_), Some(_)) => EndFaceStep::EdgesTurnBack,
        _ => EndFaceStep::RailsDoNotCross,
    }
}

/// How far a rail end may lie from the side edge `e` and the end face and still be on that
/// edge (the pin's `rail_end_on_side_edge`): `reach`, or the edge's own recorded accuracy
/// where that is larger (the end is on the rail's face, which a tolerant edge's curve stands
/// that far off; the pin's `tol.max(zone_tol3d(edge tolerance))`).
fn side_reach(body: &Brep, e: EdgeId, reach: f64) -> f64 {
    body.edge(e)
        .and_then(scx_brep::Edge::accuracy)
        .map_or(reach, |a| reach.max(a.acc.length().mm()))
}

/// The distance from `p` to the edge `e` within its span.
fn off_edge(
    body: &Brep,
    e: EdgeId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, CornerError> {
    let edge = body.edge(e).ok_or(CornerError::Faces)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(CornerError::Faces);
    };
    match curve.invert_within(p, Some(interval), budget, stop) {
        Ok(i) => Ok(curve.foot_within(interval, p, i).distance),
        Err(CurveError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Shape),
    }
}

/// The distance from `p` to `surface`.
fn off_surface(
    surface: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, CornerError> {
    match surface.invert(p, None, None, budget, stop) {
        Ok(i) => Ok(i.into_foot().distance),
        Err(SurfaceError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Shape),
    }
}

/// The query's error as the corner's: stopped and out of budget as themselves, any other
/// a refusal of the corner (the pin's `?`).
fn of_bodyq(cause: scx_bodyq::BodyqError) -> CornerError {
    match cause {
        scx_bodyq::BodyqError::Cancelled => CornerError::Stopped,
        scx_bodyq::BodyqError::Exhausted { limit } => CornerError::Exhausted(Exhausted { limit }),
        _ => CornerError::Shape,
    }
}

/// Whether `p` lies inside face `face`, off its boundary (the pin's `inside_face`,
/// [`scx_bodyq::face_interior`]).
fn inside_face(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    scx_bodyq::face_interior(body, face, p, budget, stop).map_err(of_bodyq)
}

/// The round `f`'s surface over its own patch, the pin's round surface over its natural
/// domain: where the round is exact, across it from rail to rail (each rail of an exact round
/// is a line of its parameters, so its across parameter is the one its run keeps; the box of
/// the rails' ends there) and along it over the run continued on past the rails' ends as
/// [`crate::turn::face_box`] continues it (the pin's rounds run on past the vertex). A round
/// that is not exact is its net, over the same box, each line continued past the net's ends
/// as its end piece's polynomial ([`crate::turn::widen`]): the net ends where the trace left,
/// on the end face, so the crease's end there stood on the net's rim, inside or out by the
/// last digit of the leave's parameter (row `PF4778`, a four-edge corner's mitre on a twin).
fn patch(f: &BlendFace) -> Result<(Surface, Extent2d), CornerError> {
    let net = f.exact.is_none();
    let surface = if net {
        crate::turn::net_of(f)?.0
    } else {
        f.surface.clone()
    };
    let ends: Vec<[scx_num::vector2d::Point2; 2]> = f
        .rails
        .iter()
        .map(|r| [r.over.min(), r.over.max()].map(|t| r.on_blend.point(t)))
        .collect();
    let hull = Extent2d::hull(ends.iter().flatten().copied()).ok_or(CornerError::Shape)?;
    let run_on = crate::turn::face_box(f).ok_or(CornerError::Shape)?;
    // the parameter each rail's run moves least in is the across one
    let (du, dv) = ends.iter().fold((0.0_f64, 0.0_f64), |(du, dv), [a, b]| {
        (du.max((b.x - a.x).abs()), dv.max((b.y - a.y).abs()))
    });
    let d = if du <= dv {
        Extent2d::from_intervals(hull.x_interval(), run_on.y_interval())
    } else {
        Extent2d::from_intervals(run_on.x_interval(), hull.y_interval())
    };
    if net {
        let wide = crate::turn::widen(&surface, d)
            .ok_or_else(|| CornerError::NotNet { edge: f.lead() })?;
        return Ok((wide, d));
    }
    Ok((surface, d))
}

/// Whether `uv` lies strictly inside `d` (the pin's `strictly_inside`).
fn strictly_inside(d: &Extent2d, uv: scx_num::vector2d::Point2) -> bool {
    let (u, v) = (d.x_interval(), d.y_interval());
    uv.x > u.min() && uv.x < u.max() && uv.y > v.min() && uv.y < v.max()
}

/// Whether `p` lies strictly inside the patch `(s, d)`: its foot on `s` over `d`, which a
/// point past `d` has on `d`'s side.
fn in_patch(
    (s, d): &(Surface, Extent2d),
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    match s.invert(p, None, Some(d), budget, stop) {
        Ok(i) => Ok(strictly_inside(d, i.into_foot().at)),
        Err(SurfaceError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Shape),
    }
}

/// Where `rail` crosses the patch `(s, d)` nearest `near`: the pin's `rail_crossing_nearest`
/// (`fillet_geom::p4`), every crossing of the rail over its run with the surface over its
/// patch, the one nearest `near`; an overlap counts by its nearer end.
fn crossing_nearest(
    rail: &FaceRail,
    (s, d): &(Surface, Extent2d),
    near: Point3,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CornerError> {
    let hits = match intersect_curve(&rail.curve, &rail.over, s, d, res, budget, stop) {
        Ok(h) => h,
        Err(SurfaceError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(CornerError::Stopped),
        Err(_) => return Err(CornerError::Shape),
    };
    let points = hits.into_iter().flat_map(|h| match h {
        CurveSurfaceHit::Point { point, .. } => [Some(point), None],
        CurveSurfaceHit::Overlap { t } => [t.min(), t.max()].map(|t| Some(rail.curve.point(t))),
    });
    Ok(points
        .flatten()
        .min_by(|a, b| (*a - near).length().total_cmp(&(*b - near).length())))
}

/// The round `f`'s cut by the end face's surface `end` from `from` (the crease's end) to `to`
/// (its rail's end on the side edge): in closed form where there is one (a cylinder's, a
/// cone's or an axial torus's by a plane, [`side_cut`]), its ends' feet on it within `reach`;
/// else the pin's march of the round and the face (`calc_fillet_int_side_face`,
/// [`crate::corner::side_march`]), sampled and owed its certificate ([`Owed::SideFaceTurn`]).
#[allow(clippy::too_many_arguments)]
fn end_cut(
    f: &BlendFace,
    end: &Surface,
    [from, to]: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rib, CornerError> {
    let closed = match (end, &f.exact) {
        (Surface::Plane(plane), Some(round)) => side_cut(round, plane, from, res.zone().mm()),
        _ => None,
    };
    if let Some(cut) = closed {
        let (u0, d0) = curve_foot(&cut, from, budget, stop)?;
        let (u1, d1) = curve_foot(&cut, to, budget, stop)?;
        if !(d0 <= reach && d1 <= reach) {
            return Err(CornerError::Apart { gap: d0.max(d1) });
        }
        let over = if cut.domain().period().is_some() {
            crate::corner::short_arc(u0, u1)
        } else {
            Extent1d::new(u0.min(u1), u0.max(u1)).filter(|o| o.length() > 0.0)
        }
        .ok_or(CornerError::Shape)?;
        return Ok(Rib {
            grown: None,
            on_blend: pcurve_of(&cut, &f.surface, over, res).map_err(CornerError::Pcurve)?,
            on_face: Some(pcurve_of(&cut, end, over, res).map_err(CornerError::Pcurve)?),
            curve: cut,
            over,
            standoff: None,
            sampled: None,
            stands: None,
            corner: None,
        });
    }
    let m = crate::corner::side_march(&f.surface, end, [from, to], reach, res, budget, stop)?
        .ok_or_else(|| CornerError::Apart {
            gap: (to - from).length(),
        })?;
    let [on_blend, on_face] = m.on;
    Ok(Rib {
        grown: None,
        curve: m.curve,
        over: m.over,
        on_blend,
        on_face: Some(on_face),
        standoff: None,
        sampled: Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(m.gap)).ok_or(CornerError::Shape)?,
            basis: Basis::Sampled {
                owed: m.owed.unwrap_or(Owed::SideFaceTurn),
            },
        })),
        stands: None,
        corner: None,
    })
}

/// Whether edge `e` is of `bend`'s character, read as the plan reads it.
fn character(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Character, CornerError> {
    crate::plan::character(body, e, size, budget, stop).map_err(|cause| match cause {
        crate::PlanError::Exhausted(x) => CornerError::Exhausted(x),
        crate::PlanError::Stopped => CornerError::Stopped,
        _ => CornerError::Shape,
    })
}

/// Solves the mitre at `v` of the faces `[a, b]` that ends on the end face of `ring` (row
/// `PF1619`; the pin's `blend_corner::end_face_mitre`, solidcore's own: upstream refuses two
/// blended edges next to each other round a vertex of four). Two rounds share the face T;
/// their other faces W and C are separated by the face F between the two unblended side
/// edges. Both rounds run on past the vertex: their rails on T end at P, where they cross;
/// their crease runs from P to Q, where it meets F (the common point of both rounds and F,
/// [`meet_three`], as the pin's `place_crease_end` solves it); each round then ends on F
/// along its cut, from Q to A (or B), where its rail on its other face meets its side edge.
/// Each round ends on the crease, shared by slot, and its cut, which F takes in its loop
/// ([`FaceEnd::SideCut`]); there is no corner face.
///
/// The crease of two cylinders of one radius whose axes meet, with P and Q on their plane
/// of symmetry, is the exact ellipse that plane cuts from them ([`exact_crease`], the pin's
/// `exact_mitre_curve` for the mitre placed on its end face). Any other crease is the pin's
/// march of the two round surfaces from Q to P, where they touch on T
/// (`calc_nx2_vert_fillet_x_fillet`, [`march_rounds`]), sampled and owed its certificate.
///
/// # Errors
///
/// [`CornerError::EndFace`] with the pin's step where the corner is not this mitre: rails on
/// T that do not cross within `reach`, a side edge of the other convexity, a rail end off its
/// side edge or F, a round's rail on its wall crossing the other round inside the wall, no
/// common point, or one off F, not strictly inside both rounds or not on the vertex's side
/// of P;
/// [`CornerError::Apart`] where a cut's ends miss it or its march finds none;
/// [`CornerError::Trace`] where the march finds no crease; [`CornerError::Faces`],
/// [`CornerError::Shape`], [`CornerError::Trim`], [`CornerError::Pcurve`],
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    ring: &Ring,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let end = body
        .face(ring.end)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    // each face's rail on T, and on its wall, by index; and its wall's side edge
    let mut on_t = [0_usize; 2];
    let mut sides = [ring.sides[0]; 2];
    for (i, x) in [a, b].into_iter().enumerate() {
        let f = face(all, x)?;
        let c = f
            .rails
            .iter()
            .position(|r| r.face == ring.common)
            .ok_or(CornerError::Faces)?;
        let wall = f.rails.get(1 - c).ok_or(CornerError::Faces)?.face;
        let w = ring
            .walls
            .iter()
            .position(|&g| g == wall)
            .ok_or(CornerError::Faces)?;
        *on_t.get_mut(i).ok_or(CornerError::Faces)? = c;
        *sides.get_mut(i).ok_or(CornerError::Faces)? =
            *ring.sides.get(w).ok_or(CornerError::Faces)?;
    }
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let rails = |f: &BlendFace, c: usize| -> Result<(FaceRail, FaceRail), CornerError> {
        Ok((
            f.rails.get(c).ok_or(CornerError::Faces)?.clone(),
            f.rails.get(1 - c).ok_or(CornerError::Faces)?.clone(),
        ))
    };
    let ((ta, wa), (tb, wb)) = (rails(fa, on_t[0])?, rails(fb, on_t[1])?);
    // P: the rails on T cross beside the vertex (the pin's `rails_cross_beside_vertex`)
    let (p, gap) = crossing(&ta, &tb, vertex, budget, stop)?;
    if gap.is_nan() || gap > reach {
        return Err(refused(not_crossing(
            body,
            [fa.at_vertex(body, v), fb.at_vertex(body, v)],
            v,
        )));
    }
    // A and B: each rail on its wall ends on its side edge, on F (the pin's
    // `rail_end_on_side_edge`)
    let ends = [wa.end_point(a.2), wb.end_point(b.2)];
    for (x, side) in ends.into_iter().zip(sides) {
        let within = side_reach(body, side, reach);
        if !(off_edge(body, side, x, budget, stop)? <= within
            && off_surface(&end, x, budget, stop)? <= within)
        {
            return Err(refused(EndFaceStep::RailMissesSideEdge));
        }
    }
    // the side edges are of the rounds' convexity (the pin's `same_convexity_edges`), read
    // at the rounds' width
    let size = (ta.end_point(a.2) - ends[0]).length();
    for (blended, side) in [fa.at_vertex(body, v), fb.at_vertex(body, v)]
        .into_iter()
        .zip(sides)
    {
        if character(body, side, size, budget, stop)?
            != character(body, blended, size, budget, stop)?
        {
            return Err(refused(EndFaceStep::SideEdgeOtherConvexity));
        }
    }
    // the crease is on both rounds: where one's rail on its wall meets the other round
    // inside that wall, the crease crosses that rail there, before F (the pin's
    // `place_crease_end`)
    let (pa, pb) = (patch(fa)?, patch(fb)?);
    for (wall_rail, other) in [(&wa, &pb), (&wb, &pa)] {
        if let Some(at) = crossing_nearest(wall_rail, other, vertex, res, budget, stop)?
            && inside_face(body, wall_rail.face, at, budget, stop)?
        {
            return Err(refused(EndFaceStep::CreaseLeavesRound));
        }
    }
    // Q: the common point of both rounds and F nearest the vertex, on its side of P
    let three = [
        crate::turn::queried(fa)?,
        crate::turn::queried(fb)?,
        (end.clone(), None),
    ];
    let q = match meet_three(&three, vertex, res, budget, stop) {
        Ok(q) => q,
        Err(e @ (CornerError::Exhausted(_) | CornerError::Stopped)) => return Err(e),
        Err(_) => return Err(refused(EndFaceStep::CreaseEndNotFound)),
    };
    // strictly inside both rounds, on the vertex's side of P, and inside F
    if !in_patch(&pa, q, budget, stop)?
        || !in_patch(&pb, q, budget, stop)?
        || (q - p).dot(vertex - p).partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
        || !inside_face(body, ring.end, q, budget, stop)?
    {
        return Err(refused(EndFaceStep::CreaseEndOffEndFace));
    }
    // the crease, from Q to P where the rounds touch on T: exact where it is a plane cut,
    // else the pin's march
    let (crease_curve, crease_over, [on_a, on_b], sampled) =
        if let Some(cut) = exact_crease([fa, fb], [a.2, b.2], [p, q], vertex, reach, res)? {
            (cut.0, cut.1, cut.2, None)
        } else {
            let (m, sampled) = march_rounds([fa, fb], [q, p], reach, res, budget, stop)?;
            (m.curve, m.over, m.on, Some(sampled))
        };
    let cuts = [
        end_cut(fa, &end, [q, ends[0]], reach, res, budget, stop)?,
        end_cut(fb, &end, [q, ends[1]], reach, res, budget, stop)?,
    ];
    for (((x, c), on), cut) in [a, b].into_iter().zip(on_t).zip([on_a, on_b]).zip(cuts) {
        let f = face_mut(all, x)?;
        let (edge, surface) = (f.lead(), f.surface.clone());
        let rail = f.rails.get_mut(c).ok_or(CornerError::Faces)?;
        let (t, d) = rail_foot(rail, p, budget, stop)?;
        if d.is_nan() || d > reach {
            return Err(CornerError::Apart { gap: d });
        }
        trim(body, rail, x.2, in_run(rail, t), res, edge)?;
        rail.on_blend =
            pcurve_of(&rail.curve, &surface, rail.over, res).map_err(CornerError::Pcurve)?;
        let crease = Rib {
            grown: None,
            curve: crease_curve.clone(),
            over: crease_over,
            on_blend: on,
            on_face: None,
            standoff: None,
            sampled: sampled.as_ref().map(Arc::clone),
            stands: None,
            corner: None,
        };
        if let Some(e) = f.ends.get_mut(x.2) {
            *e = FaceEnd::SideCut {
                vertex: v,
                slot: 0,
                face: ring.end,
                ribs: Box::new([crease, cut]),
                // the chain runs from rail 0's end: the cut first where rail 0 is the wall's
                cut_first: c == 1,
                off: [None; 2],
                gap: None,
            };
        }
    }
    Ok(())
}

/// The exact crease from P to Q of the end-face mitre's rounds `f` (ending at `ends`), where
/// both are cylinders of one radius whose axes meet: two such cylinders meet in the two
/// ellipses their planes of symmetry cut from them, and the crease is the arc of the one
/// holding P and Q (the pin's `blend_corner::exact_mitre_curve`, its `far_placed` arm). `None`
/// where the rounds are not two such cylinders, the axes pass apart or near parallel, P or Q
/// is off a cylinder or off both planes, or the cut misses them, each by more than `reach`.
///
/// # Errors
///
/// [`CornerError::Pcurve`] where the arc has no pcurve on a round.
fn exact_crease(
    [fa, fb]: [&BlendFace; 2],
    [ka, kb]: [usize; 2],
    [p, q]: [Point3; 2],
    vertex: Point3,
    reach: f64,
    res: Resolution,
) -> Result<Option<(Curve, Extent1d, [Curve2; 2])>, CornerError> {
    let (Ok((ca, ua)), Ok((cb, ub))) = (axis(fa, ka), axis(fb, kb)) else {
        return Ok(None);
    };
    let r = ca.radius().mm();
    // the pin: two cylinders of unequal radii meet in a quartic, not a plane conic
    if !((cb.radius().mm() - r).abs() <= reach && r > reach) {
        return Ok(None);
    }
    // C: where the axes meet
    let Some(two) = meet_two(
        vertex,
        [(ca.frame().origin(), ua), (cb.frame().origin(), ub)],
    ) else {
        return Ok(None);
    };
    if !(two.gap <= reach && two.drift <= reach && two.sine > 0.0) {
        return Ok(None);
    }
    let c = two.point;
    // P and Q on both cylinders
    for x in [p, q] {
        for (o, u) in [(ca.frame().origin(), ua), (cb.frame().origin(), ub)] {
            let off = x - o;
            let gap = ((off - u * off.dot(u)).length() - r).abs();
            if gap.is_nan() || gap > reach {
                return Ok(None);
            }
        }
    }
    // the plane of symmetry holding both
    let Some(m) = [ua + ub, ua - ub].into_iter().find_map(|n| {
        let n = n.normalized()?.as_vec();
        ((p - c).dot(n).abs() <= reach && (q - c).dot(n).abs() <= reach).then_some(n)
    }) else {
        return Ok(None);
    };
    let Ok(cut) = plane_cut(c, m, ua, r, ca.frame().x().as_vec()) else {
        return Ok(None);
    };
    let Ok(over) = cut.arc(p, q) else {
        return Ok(None);
    };
    // the arc's ends at P and Q: neither is moved (P ends both rails on T, the end ribs start
    // from Q)
    let (s, e) = (cut.curve.point(over.min()), cut.curve.point(over.max()));
    let near = |x: Point3, y: Point3| (x - y).length() <= reach;
    if !((near(s, p) && near(e, q)) || (near(s, q) && near(e, p))) {
        return Ok(None);
    }
    let on = [
        pcurve_of(&cut.curve, &fa.surface, over, res).map_err(CornerError::Pcurve)?,
        pcurve_of(&cut.curve, &fb.surface, over, res).map_err(CornerError::Pcurve)?,
    ];
    Ok(Some((cut.curve, over, on)))
}

#[cfg(test)]
mod tests;
