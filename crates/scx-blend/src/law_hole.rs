// Written for solidcorex. Apache-2.0.
//! Three rolling-ball law rounds at a convex corner whose rails end apart on two or three of
//! its faces (row `PF1244` (b), ruled 12-07: the law as asked, the pin's n-sided route).
//!
//! Between planes each linear law makes its round a cone, a constant radius beside them a
//! cylinder ([`crate::law_coons`]), and each round ends at its parallel through the farther of
//! its two crossings (the pin's setback corner, `is_set_back`). On each face the two rails then
//! end both at their crossing (no side), one at it and one past it, or both past it. The
//! one-ball corner is [`crate::law_ball`]'s, the shape "one round at both its crossings, the
//! other two past theirs on one face" [`crate::law_coons`]'s four-sided patch. Every other
//! such corner is this module's: its hole has the three parallels' arcs and one side per face
//! where a rail ends past the crossing, five or six sides. The pin builds such a corner with
//! more than four curves by `create_corner_blend` -> `corner_blend_n` -> `create_n_sided_patch`
//! (`BSplineSurface::create_corner_blend_on_faces`), several surfaces; here the hole is a
//! [`SetbackHole`] and the fill is scx-make's n-sided patch made tangent to its neighbours
//! ([`n_sided_tangent`], the setback fill's): each parallel beside its cone
//! ([`scx_make::Neighbour::Cone`]), each side beside its face's plane. A face with a rail ending
//! past the crossing takes the pin's rail-rail interpolation ([`rail_rail`], ruled 12-07 (a)),
//! tangent to both rails at their ends: where both pass it the parabola `P, X, Q` (or the circular
//! arc), where one ends at it the cubic Hermite, which leaves the crossing along its own rail, so
//! the hole is convex there (the straight piece of the far rail's line would leave it reflex, and
//! the fill fold). A face where both end at their crossing takes no side ([`SpringForm::Point`]):
//! the two parallels meet there, where both cones are tangent to the face. A face whose interpolant
//! has none is refused ([`HoleError::Pinched`]) from the hole, before any fill is built.
//!
//! The fill is certified G1 along every side ([`scx_make::OuterJoin`]) or refused
//! ([`FillError::LawNotG1`]): nothing sampled is claimed. The pin instead holds each law at
//! its vertex value while it finds the corner (`bug:variable-law-corner-stretched-law`), which
//! makes its corner four-sided; here the laws are as asked.
//!
//! Work: three 2 x 2 solves before any trace (as [`crate::law_coons`]), then one n-sided
//! patch of five or six sides with its certificates.

// `!(gap <= tol)` refuses a NaN gap too
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_bodyq::BodyqError;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, FaceId};
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_make::{Neighbour, PatchError, PatchSide, n_sided_tangent};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::certificate::SpanBound;

use crate::BlendAsk;
use crate::corner::EdgeSetback;
use crate::fill::{CornerFill, FillError, section_neighbour, spring_side};
use crate::law_coons::Legs;
use crate::open_end::{Interpolant, interpolant};
use crate::plan::{Corner, Plan};
use crate::setback::{
    HoleError, HoleSection, SectionForm, SetbackHole, Spring, SpringForm, arc, loop_order,
};

/// The hole of the law corner `corner` (module docs): `None` where the corner is not three
/// linear law rounds (or radii beside a law) between planes with every crossing inside its
/// edges, or is [`crate::law_ball`]'s or [`crate::law_coons`]'s. The caller asks first whether it
/// is [`crate::corner::quadric_ball`]'s.
///
/// # Errors
///
/// [`HoleError::NoLoop`] where the faces do not close in one loop through the rounds,
/// [`HoleError::NoCentre`] for a parallel with no arc, [`HoleError::Pinched`] for a spring
/// with no room.
pub(crate) fn law_hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Result<Option<SetbackHole>, HoleError> {
    if crate::law_ball::takes(body, plan, asks, corner)
        || crate::law_coons::takes(body, plan, asks, corner)
    {
        return Ok(None);
    }
    // the law hole's sides are arcs: no Gⁿ section (row `PF2327`'s corners are
    // [`crate::law_coons`]'s or the vertex blend's)
    let Some(g) =
        Legs::read(body, plan, asks, corner).filter(|g| g.rounds.iter().all(|l| !l.smooth))
    else {
        return Ok(None);
    };
    let v = corner.vertex();
    let bad_loop = HoleError::NoLoop { vertex: v };
    let blended = corner.blended();
    // each leg's end station: the farther of its two crossings
    let mut ends = [0.0; 3];
    for (i, e) in ends.iter_mut().enumerate() {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        *e = g.st(i, j).ok_or(bad_loop)?.max(g.st(i, k).ok_or(bad_loop)?);
    }
    // each leg's supports, in its edge's fin order, each with the other leg on it
    let fins = |e: EdgeId| -> Option<[FaceId; 2]> {
        let fins: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
        <[FaceId; 2]>::try_from(fins).ok()
    };
    let faces: Vec<[FaceId; 2]> = blended
        .iter()
        .map(|&e| fins(e).ok_or(bad_loop))
        .collect::<Result<_, _>>()?;
    let other_on = |i: usize, f: FaceId| -> Option<usize> {
        (0..3).find(|&j| j != i && faces.get(j).is_some_and(|x| x.contains(&f)))
    };
    let mut sets = Vec::with_capacity(3);
    for (i, &edge) in blended.iter().enumerate() {
        let fs = *faces.get(i).ok_or(bad_loop)?;
        let s = *ends.get(i).ok_or(bad_loop)?;
        let mut section = [Point3::new(0.0, 0.0, 0.0); 2];
        for (p, f) in section.iter_mut().zip(fs) {
            let j = other_on(i, f).ok_or(bad_loop)?;
            *p = g.foot(i, g.n(i, j).ok_or(bad_loop)?, s).ok_or(bad_loop)?;
        }
        let at = Length::from_mm(s);
        sets.push(EdgeSetback {
            edge,
            least: at,
            default: at,
            chosen: at,
            faces: fs,
            section,
            owed: None,
        });
    }
    let order = loop_order(v, &sets)?;
    let mut hole = SetbackHole {
        vertex: v,
        setbacks: Vec::with_capacity(3),
        sections: Vec::with_capacity(3),
        springs: Vec::with_capacity(3),
    };
    let end_on = |s: &EdgeSetback, f: FaceId| {
        s.faces
            .iter()
            .zip(s.section)
            .find_map(|(x, p)| (*x == f).then_some(p))
            .ok_or(bad_loop)
    };
    for k in 0..3 {
        let (i, next_face) = *order.get(k).ok_or(bad_loop)?;
        let (_, prev_face) = *order.get((k + 2) % 3).ok_or(bad_loop)?;
        let (j, _) = *order.get((k + 1) % 3).ok_or(bad_loop)?;
        let (si, sj) = (sets.get(i).ok_or(bad_loop)?, sets.get(j).ok_or(bad_loop)?);
        let (p_prev, p) = (end_on(si, prev_face)?, end_on(si, next_face)?);
        let q = end_on(sj, next_face)?;
        let s = *ends.get(i).ok_or(bad_loop)?;
        let no_centre = HoleError::NoCentre { edge: si.edge };
        // the parallel: its centre on the cone's axis level with the feet
        let (c, axis) = g.centre_line(i, s).ok_or(no_centre)?;
        let h = 0.5 * ((p_prev - c).dot(axis) + (p - c).dot(axis));
        let origin = c + axis * h;
        let rho = 0.5 * ((p_prev - origin).length() + (p - origin).length());
        // the balls' radius changes by `m` per unit along the centre line, so the cone's
        // half angle has sine `m`, its radius `m / sqrt(1 - m^2)` per unit along the axis
        let leg = g.rounds.get(i).ok_or(no_centre)?;
        let m = leg.slope / g.speed(i).ok_or(no_centre)?;
        if !(m.abs() < 1.0) {
            return Err(no_centre);
        }
        let slope = m / (1.0 - m * m).sqrt();
        let mut section = arc(
            si.edge,
            axis,
            origin,
            rho,
            [p_prev, p],
            [prev_face, next_face],
        )?;
        section.form = SectionForm::Cone {
            origin,
            axis,
            radius: rho,
            slope,
        };
        hole.sections.push(section);
        // the spring on next_face: the rails' crossing there, and which rails end past it
        let n = g.n(i, j).ok_or(bad_loop)?;
        let x = g.foot(i, n, g.st(i, j).ok_or(bad_loop)?).ok_or(bad_loop)?;
        let tol = g.tol;
        let past = !(p.distance(x) <= tol) || !(q.distance(x) <= tol);
        let edges = [si.edge, sj.edge];
        hole.springs.push(if past {
            // the pin's rail-rail interpolation: leaving P along its rail toward the
            // vertex, arriving at Q along its rail away from it
            let pinched = HoleError::Pinched { face: next_face };
            let ds = -g.rail(i, n).ok_or(pinched)?;
            let de = g.rail(j, n).ok_or(pinched)?;
            rail_rail(next_face, edges, [p, q], [ds, de], n)?
        } else {
            point_spring(next_face, edges, x)?
        });
        hole.setbacks.push(*si);
    }
    Ok(Some(hole))
}

/// The spring on the plane `face` (unit normal `normal`) from `ends[0]` leaving along
/// `dirs[0]` to `ends[1]` arriving along `dirs[1]`: the pin's rail-rail interpolation on a
/// plane face (`FilletBrep::calc_rail_rail_interpolation_with_solvers`, its G1 branch
/// `interpolate_endpts_and_tangents`, one implementation with [`crate::open_end::interpolant`]
/// in the face's plane), tangent to each rail at its end:
///
/// - both rails past their crossing `X`: the parabola `P, X, Q` ([`SpringForm::Parabola`]),
///   or where `X` is as far from both ends the circular arc ([`SpringForm::Arc`]);
/// - one rail at `X` (`P = X`): the tangent lines meet at `P`, so the cubic Hermite
///   ([`SpringForm::Cubic`]), leaving `P` along its own rail, a convex corner with its
///   section;
/// - both tangents along the chord: the line, as a cubic.
///
/// The pin drops the interpolant onto the face and back; on a plane both are exact, so the
/// curve is the interpolant itself.
///
/// # Errors
///
/// [`HoleError::Pinched`] where the interpolant has none (the tangent lines parallel, a
/// tangent zero, the ends one point, or the curve not finite): the pin's
/// `line_line_closest_point` refusal, decided here before any fill is built.
fn rail_rail(
    face: FaceId,
    edges: [EdgeId; 2],
    ends: [Point3; 2],
    dirs: [Vec3; 2],
    normal: Vec3,
) -> Result<Spring, HoleError> {
    let pinched = HoleError::Pinched { face };
    let [p, q] = ends;
    // the face's plane as (P; e1, e2), e1 along the chord
    let e1 = (q - p).normalized().ok_or(pinched)?.as_vec();
    let e2 = normal.cross(e1);
    let flat = |v: Vec3| Vec2::new(v.dot(e1), v.dot(e2));
    let lift = |u: Point2| p + e1 * u.x + e2 * u.y;
    let chord = flat(q - p);
    let shape = interpolant(
        Point2::new(0.0, 0.0),
        Point2::new(chord.x, chord.y),
        flat(dirs[0]),
        flat(dirs[1]),
    )
    .ok_or(pinched)?;
    let (points, weights) = match shape {
        // a line through both ends: its cubic, the inner points at the thirds
        Interpolant::Line => (
            vec![p, p + (q - p) * (1.0 / 3.0), q - (q - p) * (1.0 / 3.0), q],
            None,
        ),
        Interpolant::Bezier { points, weights } => {
            let mut points: Vec<Point3> = points.into_iter().map(lift).collect();
            // the ends as given, not their round trip through the plane
            if let Some(first) = points.first_mut() {
                *first = p;
            }
            if let Some(last) = points.last_mut() {
                *last = q;
            }
            (points, weights)
        }
    };
    let (form, base) = match (points.as_slice(), weights.as_deref()) {
        (&[_, x, _], None) => (
            SpringForm::Parabola { crossing: x },
            p + ((x - p) * 2.0 + (q - p)) * 0.25,
        ),
        (&[_, x, _], Some(&[_, w, _])) => (
            SpringForm::Arc {
                crossing: x,
                weight: w,
            },
            p + ((x - p) * (2.0 * w) + (q - p)) * (1.0 / (2.0 + 2.0 * w)),
        ),
        (&[_, a, b, _], None) => (
            SpringForm::Cubic { inner: [a, b] },
            p + ((a - p) * 3.0 + (b - p) * 3.0 + (q - p)) * 0.125,
        ),
        _ => return Err(pinched),
    };
    let degree = points.len() - 1;
    let mut knots = vec![0.0; degree + 1];
    knots.resize(2 * (degree + 1), 1.0);
    let knots = KnotVector::new(degree, knots).map_err(|_| pinched)?;
    let curve = NurbsCurve::new(
        knots,
        points.iter().map(|x| x.to_array()).collect(),
        weights,
    )
    .map_err(|_| pinched)?;
    Ok(Spring {
        faces: [face; 2],
        from: edges[0],
        to: edges[1],
        curve: Curve::Nurbs(Arc::new(curve)),
        over: Extent1d::new(0.0, 1.0).ok_or(pinched)?,
        ends,
        form,
        base,
        base_at: 0.5,
        normals: [None; 2],
    })
}

/// No spring on `face`: both rails end at their crossing `x` ([`SpringForm::Point`]).
pub(crate) fn point_spring(
    face: FaceId,
    edges: [EdgeId; 2],
    x: Point3,
) -> Result<Spring, HoleError> {
    let pinched = HoleError::Pinched { face };
    let line = Line::new(x, Vec3::new(1.0, 0.0, 0.0)).map_err(|_| pinched)?;
    let over = Extent1d::new(0.0, 0.0).ok_or(pinched)?;
    Ok(Spring {
        faces: [face; 2],
        from: edges[0],
        to: edges[1],
        curve: Curve::Line(line),
        over,
        ends: [x, x],
        form: SpringForm::Point,
        base: x,
        base_at: 0.0,
        normals: [None; 2],
    })
}

/// The law corner's fill ([`law_hole`] filled by [`hole_fill`], module docs): `None` where
/// the corner is not this module's. Each parallel is one rational quadratic span beside its
/// cone.
///
/// # Errors
///
/// [`FillError::Hole`] as [`law_hole`]; [`FillError::Patch`] as [`n_sided_tangent`];
/// [`FillError::LawNotG1`] where a side of the patch is not proved tangent to its neighbour
/// (or between its own faces) within [`scx_make::G1_ANGLE`].
pub(crate) fn law_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CornerFill>, FillError> {
    match crate::corner::quadric_ball::takes_laws(body, plan, asks, corner, budget, stop) {
        Ok(false) => {}
        Ok(true) => return Ok(None),
        Err(BodyqError::Exhausted { limit }) => {
            return Err(FillError::Patch(PatchError::Exhausted(Exhausted { limit })));
        }
        Err(BodyqError::Cancelled) => return Err(FillError::Patch(PatchError::Stopped)),
        Err(cause) => return Err(FillError::BallUnread(cause)),
    }
    let Some(hole) = law_hole(body, plan, asks, corner)? else {
        return Ok(None);
    };
    let side = |section: &HoleSection| {
        // the parallel's arc as one rational quadratic span (the side beside a cone is read
        // one polynomial piece a half, `on_curved`), exactly the circle's points
        let (origin, [p, q]) = match section.form {
            SectionForm::Cone { origin, .. } => (origin, section.ends),
            _ => return Err(FillError::Hole(HoleError::NotCircle { edge: section.edge })),
        };
        let one_span = crate::law_coons::arc_crv(origin, p, q)
            .ok()
            .and_then(|c| crate::mixed::round::to_curve(&c).ok())
            .ok_or(FillError::Hole(HoleError::NoCentre { edge: section.edge }))?;
        Ok((
            PatchSide::new(
                Curve::Nurbs(Arc::new(one_span)),
                Extent1d::new(0.0, 1.0)
                    .ok_or(FillError::Hole(HoleError::NoCentre { edge: section.edge }))?,
            ),
            section_neighbour(section)?,
        ))
    };
    let (fill, within) = hole_fill(body, hole, side, budget, stop)?;
    if within.is_none() {
        return Err(FillError::LawNotG1 {
            vertex: corner.vertex(),
        });
    }
    Ok(Some(fill))
}

/// The pin's n-sided patch of a corner of more than four curves (`create_corner_blend` ->
/// `corner_blend_n` -> `create_n_sided_patch`) over `hole`: scx-make's n-sided patch made
/// tangent to its neighbours ([`n_sided_tangent`]), each section the side `side` gives with
/// its neighbour, each spring on its face's plane ([`spring_side`]), a point spring
/// ([`SpringForm::Point`]) no side. Also the largest angle proved between the patch and its
/// neighbours and between its own faces, `None` where a side is not proved within
/// [`scx_make::G1_ANGLE`].
///
/// # Errors
///
/// Those of `side` and [`spring_side`]; [`FillError::Patch`] as [`n_sided_tangent`].
pub(crate) fn hole_fill(
    body: &Brep,
    hole: SetbackHole,
    side: impl Fn(&HoleSection) -> Result<(PatchSide, Neighbour), FillError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(CornerFill, Option<f64>), FillError> {
    // the patch's sides in the hole's order, a point spring taking none; for each hole side
    // (section 2i, spring 2i + 1) its side in the patch
    let n = hole.sections.len();
    let mut sides = Vec::with_capacity(2 * n);
    let mut neighbours = Vec::with_capacity(2 * n);
    let mut slot: Vec<Option<usize>> = Vec::with_capacity(2 * n);
    for (section, spring) in hole.sections.iter().zip(&hole.springs) {
        slot.push(Some(sides.len()));
        let (s, neighbour) = side(section)?;
        sides.push(s);
        neighbours.push(neighbour);
        if spring.form == SpringForm::Point {
            slot.push(None);
        } else {
            slot.push(Some(sides.len()));
            let (s, neighbour) = spring_side(body, spring)?;
            sides.push(s);
            neighbours.push(neighbour);
        }
    }
    let doc = Document::with_resolution(body.resolution());
    let made = PlainCx::metered(budget, &doc, stop, |cx| {
        n_sided_tangent(&sides, &neighbours, cx)
    })?;
    let t = made.faces;
    let within = t
        .outer
        .iter()
        .map(|j| j.tangency)
        .chain(t.fill.joins.iter().map(|j| j.tangency))
        .try_fold(0.0_f64, |most, j| match j {
            scx_make::Tangency::Within { angle } => Some(most.max(angle)),
            scx_make::Tangency::Unproven { .. } => None,
        });
    let mut rims = Vec::with_capacity(slot.len());
    let mut bounds = Vec::with_capacity(slot.len());
    for s in slot {
        if let Some(k) = s {
            rims.push(
                t.outer
                    .get(k)
                    .map(|j| j.edges.to_vec())
                    .ok_or(FillError::Patch(PatchError::Defect {
                        why: "a side's join",
                    }))?,
            );
            bounds.push(t.fill.sides.get(k).copied().ok_or(FillError::Patch(
                PatchError::Defect {
                    why: "a side's bound",
                },
            ))?);
        } else {
            // no side: nothing to bound
            rims.push(Vec::new());
            bounds.push(SpanBound::Bounded(Length::from_mm(0.0)));
        }
    }
    Ok((
        CornerFill {
            retried: None,
            hole,
            sheet: made.body,
            faces: t.fill.faces,
            rims,
            sides: bounds,
        },
        within,
    ))
}
