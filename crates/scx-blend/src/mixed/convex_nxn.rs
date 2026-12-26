// Written for solidcorex. Apache-2.0.
//! The convex N x N corner of three blends (row `PF2442`): three blends of one convexity at a
//! vertex `V` with every edge there blended, a chord or a chamfer among ball rounds, each
//! along a line between planes ([`CornerRoute::ConvexNxN`](crate::corner::CornerRoute::ConvexNxN)).
//! The pin names a corner of one convexity, convex or concave, `FilletCornerKind::ConvexNByN`;
//! with a chord among the rounds no ball takes it (`classify_ball` finds none) and nothing
//! sets it back, so it is the pin's blending corner
//! (`fillet_corner::topology::make_convex_nxn_corner_topology`) and its default patch
//! (`FilletCorner::create_corner_patch_default_with`).
//!
//! **The topology (the pin's).** Each two blends share a face, and their rails on it cross
//! (the pin's `RailXRail` vertex): three points, each a closed-form crossing of two lines in a
//! plane ([`super::concave_nxn::crossing`]). Each blend is trimmed to its two crossings and
//! ends on its cross-section rib between them (the pin's `CrossSection` edge): on a cylinder
//! round the image of the straight line between the rib's ends on its rational Bezier patch
//! (as the 3x2 corner's ribs, [`super::three_two`]), on a chamfer's or a chord's plane the
//! straight line.
//!
//! **The face.** The pin's three-sided Coons patch: the degenerate vertex is the crossing
//! whose two ribs are most nearly of one length (the pin's choice for a three-edge corner of
//! this kind; a tie goes to the first in the corner's order, which may differ from the
//! pin's), the patch's point side there, the opposite rib its `v = 0` side and the other two
//! its `u` sides. Its fill is [`super::concave_nxn::pin_fill`] (`corner_blend_4`'s Coons
//! patch of the pin's tangent fields) refined to the sides' tangent planes as the pin's
//! WR-547 ([`super::tangent_sides`]), as the 3x2 corner's. The patch meets the blends
//! tangent only to the fields' fit, so its ribs are Sampled ([`Owed::MixedCorner`]).
//!
//! **Against the setback fill.** Before this row the corner went to the setback vertex blend
//! (a chord among rounds, `SetbackWhy::Section`), which sets each blend back from `V` by its
//! default setback and fills the larger hole. On the L-step's inner corner (two rounds 0.5
//! and a chamfer 0.3 meeting square) that fill added 0.0593 mm^3 more than the pin, more
//! than any surface through the three crossings can add above the union of the three blends
//! run on to the walls (0.0355 at most, to the plane through the crossings); the pin's patch
//! adds 0.0047 above that union (docs/88 blend-rails-11 slice 1).
//!
//! **What it is taken for (row `PF8825`).** That union is what the corner should be: the rounds
//! ending on the chamfer, as they do where the chamfer is cut first
//! ([`crate::corner::bevel_rim`]). The patch stands in for it, with a warning, only at a corner
//! whose blends no order takes (row `PF9001`).

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::{Neighbour, PatchError, PatchSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::ExactRound;
use scx_surface::certificate::SpanBound;
use scx_surface::{Cylinder, Surface, pcurve_of};

use super::algebra::{self, Crv, MixedStep};
use super::concave_nxn::{FIELD_PIECES, FieldFit, FillBlend, crossing, pin_fill};
use super::flat_gap::hull_gap;
use super::round::{round_patch, to_curve, u_of};
use super::tangent_sides::tangent_to_sides;
use super::three_two::{oriented, rib_on_patch};
use super::{MixedError, Solved, run_faces, trim_to};
use crate::corner::curved::general;
use crate::corner::{
    At, BlendOptions, CornerError, CornerEvent, CornerFace, CornerRoute, EdgeSetback, SetbackError,
    SetbackWhy, SidesFrom, bend_of, classify, closed_setbacks, ends_at, face_at, line_away,
    rail_lines, setbacks, span_room, unasked_least,
};
use crate::fill::{CornerFill, FillError};
use crate::law_hole::{hole_fill, point_spring};
use crate::plan::Bend;
use crate::setback::flat_on::cut_error;
use crate::setback::{
    HoleError, HoleSection, SectionForm, SetbackHole, SpringForm, arc, loop_of, loop_order,
};
use crate::{BlendAsk, BlendFace, Corner, FaceEnd, Plan, Rib};

/// The step of the convex N x N corner that refuses ([`MixedError::ConvexNxN`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ConvexNxNStep {
    /// The plan has no corner of three blended edges and no other at the vertex.
    NotThree {
        /// The vertex.
        vertex: VertexId,
    },
    /// A pair of the blends shares no single face, or a blend's face ends at the vertex are
    /// not one each.
    Faces,
    /// Two blends' rails do not cross on their shared face inside both runs.
    Crossing {
        /// The face.
        face: FaceId,
    },
    /// A blend is neither a cylinder round nor a plane chord or chamfer.
    Section {
        /// The blend's edge.
        edge: EdgeId,
    },
    /// Two of the corner's points coincide.
    NoRoom,
    /// The patch's algebra refuses.
    Patch {
        /// The algebra's step.
        step: MixedStep,
    },
}

impl ConvexNxNStep {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotThree { .. } => "convex_nxn_not_three",
            Self::Faces => "convex_nxn_faces",
            Self::Crossing { .. } => "convex_nxn_crossing",
            Self::Section { .. } => "convex_nxn_section",
            Self::NoRoom => "convex_nxn_no_room",
            Self::Patch { .. } => "convex_nxn_patch",
        }
    }
}

const fn refuse(step: ConvexNxNStep) -> CornerError {
    CornerError::Mixed(MixedError::ConvexNxN { step })
}

const fn patch(step: MixedStep) -> CornerError {
    refuse(ConvexNxNStep::Patch { step })
}

/// Solves the convex N x N corner at `v` (module docs).
///
/// Work: three crossings of two lines; three ribs, each a cylinder's rational Bezier patch and
/// one line image or a line; one Coons patch of three tangent fields fitted in four Hermite
/// pieces each and its refinement to the sides' tangent planes; six rail trims; three ribs'
/// pcurves on their blends and on the patch.
///
/// # Errors
///
/// [`CornerError::Mixed`] with [`MixedError::ConvexNxN`] naming the step, or a round's patch
/// refused; [`CornerError::Faces`] where the blends' face ends are not the corner's three;
/// [`CornerError::Trim`] where a rail does not reach its new end; [`CornerError::Pcurve`] for
/// a pcurve.
pub(crate) fn corner(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    tolerance: Length,
    res: Resolution,
) -> Result<Solved, CornerError> {
    let tol = tolerance.mm();
    let not_three = refuse(ConvexNxNStep::NotThree { vertex: v });
    let c = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == v)
        .ok_or(not_three)?;
    let (&[e0, e1, e2], []) = (c.blended(), c.others()) else {
        return Err(not_three);
    };
    let edges = [e0, e1, e2];
    let vp = body.vertex(v).ok_or(not_three)?.point();
    let faces = [
        run_faces(plan, e0).map_err(CornerError::Mixed)?,
        run_faces(plan, e1).map_err(CornerError::Mixed)?,
        run_faces(plan, e2).map_err(CornerError::Mixed)?,
    ];

    // each blend's face end at the corner
    let at = ends_at(all, v);
    let mut found: [Option<At>; 3] = [None; 3];
    for &x in &at {
        let edge = face_at(all, x)?.at_vertex(body, v);
        if let Some(k) = edges.iter().position(|&e| e == edge)
            && let Some(slot) = found.get_mut(k)
        {
            if slot.is_some() {
                return Err(CornerError::Faces);
            }
            *slot = Some(x);
        }
    }
    let ([Some(x0), Some(x1), Some(x2)], 3) = (found, at.len()) else {
        return Err(CornerError::Faces);
    };
    let xs = [x0, x1, x2];
    let x_of = |i: usize| xs.get(i).copied().ok_or(CornerError::Faces);
    let edge_of = |i: usize| edges.get(i).copied().ok_or(CornerError::Faces);
    let rail = |all: &mut [Vec<BlendFace>], i: usize, f: FaceId| {
        face_at(all, x_of(i)?)?
            .rails
            .iter()
            .find(|r| r.face == f)
            .map(|r| (r.curve.clone(), r.over))
            .ok_or(CornerError::Faces)
    };
    // each pair's one shared face
    let shared = |i: usize, j: usize| {
        let (Some(fi), Some(fj)) = (faces.get(i), faces.get(j)) else {
            return Err(CornerError::Faces);
        };
        let common: Vec<FaceId> = fi.iter().copied().filter(|f| fj.contains(f)).collect();
        match common.as_slice() {
            &[f] => Ok(f),
            _ => Err(refuse(ConvexNxNStep::Faces)),
        }
    };
    // the crossing of blends i and j on their shared face (the pin's RailXRail vertex)
    let meet = |all: &mut [Vec<BlendFace>], i: usize, j: usize| {
        let f = shared(i, j)?;
        let (ri, rj) = (rail(all, i, f)?, rail(all, j, f)?);
        crossing(&ri, &rj, vp, tol)
            .map(|p| (f, p))
            .ok_or_else(|| refuse(ConvexNxNStep::Crossing { face: f }))
    };
    // the corner's vertices in its order: vertex m between blends m - 1 and m
    let pairs = [(2, 0), (0, 1), (1, 2)];
    let mut points = [(faces[0][0], vp); 3];
    for (slot, &(i, j)) in points.iter_mut().zip(&pairs) {
        *slot = meet(all, i, j)?;
    }
    for (i, (_, p)) in points.iter().enumerate() {
        if points
            .iter()
            .skip(i + 1)
            .any(|(_, q)| p.distance(*q) <= tol)
        {
            return Err(refuse(ConvexNxNStep::NoRoom));
        }
    }

    // the degenerate vertex: the one whose two ribs are most nearly of one length, the first
    // on a tie (the pin's `create_corner_patch_default_with`, three edges): vertex m's ribs run
    // to vertices m - 1 and m + 1
    let p_of = |m: usize| points.get(m % 3).map(|x| x.1).ok_or(CornerError::Faces);
    let mut d = 0;
    let mut least = f64::INFINITY;
    for m in 0..3 {
        let here = p_of(m)?;
        let diff = (here.distance(p_of(m + 2)?) - here.distance(p_of(m + 1)?)).abs();
        if diff < least {
            least = diff;
            d = m;
        }
    }
    // D between blends a and b; o the opposite blend, from P (shared with a) to Q (with b)
    let (a, b) = pairs.get(d).copied().ok_or(CornerError::Faces)?;
    let o = 3 - a - b;
    let pt = |i: usize, j: usize| -> Result<(FaceId, Point3), CornerError> {
        let m = pairs
            .iter()
            .position(|&(x, y)| (x == i && y == j) || (x == j && y == i))
            .ok_or(CornerError::Faces)?;
        points.get(m).copied().ok_or(CornerError::Faces)
    };
    let (dd, pp, qq) = (pt(a, b)?, pt(o, a)?, pt(o, b)?);

    // each rib from its first end to its second: a cylinder round's line image on its patch, a
    // chord's or a chamfer's line
    let rib = |all: &mut [Vec<BlendFace>], i: usize, from: Point3, to: Point3| {
        let e = edge_of(i)?;
        let f = face_at(all, x_of(i)?)?;
        let c = match &f.exact {
            Some(ExactRound::Plane(_)) => Crv {
                brk: vec![0.0, 1.0],
                seg: vec![vec![algebra::point(from, 1.0), algebra::point(to, 1.0)]],
            },
            Some(ExactRound::Cylinder(_)) => {
                let srf = round_patch(plan, e, from, to).map_err(CornerError::Mixed)?;
                let u = |p: Point3| u_of(plan, e, &srf, p).map_err(CornerError::Mixed);
                let (u0, u1) = (u(from)?, u(to)?);
                let mut run = 0.0_f64;
                for r in &f.rails {
                    run = run.max(
                        (u(r.curve.point(r.over.max()))? - u(r.curve.point(r.over.min()))?).abs(),
                    );
                }
                rib_on_patch(&srf, [u0, u1], run, e)?
            }
            _ => return Err(refuse(ConvexNxNStep::Section { edge: e })),
        };
        let c =
            oriented(Some(c), from).ok_or_else(|| refuse(ConvexNxNStep::Section { edge: e }))?;
        Ok::<_, CornerError>((c, f.surface.clone()))
    };
    let (side_o, surf_o) = rib(all, o, pp.1, qq.1)?;
    let (side_a, surf_a) = rib(all, a, pp.1, dd.1)?;
    let (side_b, surf_b) = rib(all, b, qq.1, dd.1)?;
    let side_d = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![algebra::point(dd.1, 1.0), algebra::point(dd.1, 1.0)]],
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or(refuse(ConvexNxNStep::NoRoom))?;
    let as_curve = |c: &Crv| -> Result<Curve, CornerError> {
        Ok(Curve::Nurbs(Arc::new(
            to_curve(c).map_err(CornerError::Mixed)?,
        )))
    };
    let (curve_o, curve_a, curve_b) = (as_curve(&side_o)?, as_curve(&side_a)?, as_curve(&side_b)?);
    let on_blend = |c: &Curve, s: &Surface| pcurve_of(c, s, unit, res).map_err(CornerError::Pcurve);
    let (pc_o, pc_a, pc_b) = (
        on_blend(&curve_o, &surf_o)?,
        on_blend(&curve_a, &surf_a)?,
        on_blend(&curve_b, &surf_b)?,
    );
    // the sides: o's rib P to Q (v = 0), the point D (v = 1), a's rib P to D (u = 0), b's rib Q
    // to D (u = 1)
    let on = [
        Some((Arc::new(surf_o.clone()), pc_o.clone())),
        None,
        Some((Arc::new(surf_a.clone()), pc_a.clone())),
        Some((Arc::new(surf_b.clone()), pc_b.clone())),
    ];
    let srf = pin_fill(
        [&side_o, &side_d, &side_a, &side_b],
        on.clone(),
        FieldFit::Even(FIELD_PIECES),
        FillBlend::Homogeneous,
    )
    .map_err(patch)?;
    // refined and its side rows projected into the sides' tangent planes, as the pin's WR-547
    let face = Surface::Nurbs(Arc::new(
        tangent_to_sides(&srf, &on, crate::MixedPatch::Current).map_err(patch)?,
    ));
    // tangent to the blends only to the fields' fit: the ribs are Sampled
    let acc = Accuracy::new(tolerance).ok_or(CornerError::Patch)?;
    let fitted = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::MixedCorner,
        },
    });
    let iso = |s: [f64; 2], e: [f64; 2]| -> Result<Curve2, CornerError> {
        Line2::new(Point2::new(s[0], s[1]), Vec2::new(e[0] - s[0], e[1] - s[1]))
            .map(Curve2::Line)
            .map_err(|_| refuse(ConvexNxNStep::NoRoom))
    };

    // each blend trimmed to its two crossings and ended on its rib
    let ends = |i: usize| -> [(FaceId, Point3); 2] {
        if i == o {
            [pp, qq]
        } else if i == a {
            [pp, dd]
        } else {
            [qq, dd]
        }
    };
    let mut ribs = Vec::with_capacity(3);
    for (slot, (i, curve, pc, uv)) in [
        (o, curve_o, pc_o, iso([0.0, 0.0], [1.0, 0.0])?),
        (a, curve_a, pc_a, iso([0.0, 0.0], [0.0, 1.0])?),
        (b, curve_b, pc_b, iso([1.0, 0.0], [1.0, 1.0])?),
    ]
    .into_iter()
    .enumerate()
    {
        let x = x_of(i)?;
        let f = face_at(all, x)?;
        let (s, edge) = (f.surface.clone(), f.lead());
        for r in &mut f.rails {
            let p = ends(i)
                .into_iter()
                .find(|(face, _)| *face == r.face)
                .map(|(_, p)| p)
                .ok_or(CornerError::Faces)?;
            trim_to(body, &s, r, x.2, p, res, tol, edge)?;
        }
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib: Rib {
                    curve,
                    over: unit,
                    on_blend: pc,
                    on_face: None,
                    sampled: Some(fitted.clone()),
                    grown: None,
                    stands: None,
                    standoff: None,
                    corner: None,
                },
            };
        }
        ribs.push((slot, uv));
    }
    Ok(Solved {
        // a chord or a chamfer among rounds: no name of its own
        shape: crate::made_corner::CornerShape::Other,
        faces: vec![CornerFace {
            vertex: v,
            surface: face,
            ribs,
            like: x_of(o)?,
            sides: SidesFrom::Rib,
            contacts: Vec::new(),
            seams: Vec::new(),
            pole: true,
        }],
        points: vec![(dd.1, vec![dd.0]), (pp.1, vec![pp.0]), (qq.1, vec![qq.0])],
    })
}

impl scx_brep::Located for ConvexNxNStep {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotThree { vertex } => vertex.loci(),
            Self::Crossing { face } => face.loci(),
            Self::Section { edge } => edge.loci(),
            Self::Faces | Self::NoRoom | Self::Patch { .. } => Vec::new(),
        }
    }
}

/// Whether the convex N x N corner `corner` takes the pin's n-sided patch: more than four
/// sides. The pin's default corner patch (`create_corner_patch_default_with`, then
/// `BSplineSurface::create_corner_blend`) is three-sided for three edges ([`corner`]), a
/// Coons patch for four and `corner_blend_n`'s n-sided patch for more ([`fill`]).
pub(crate) fn n_sided(corner: &Corner) -> bool {
    corner.blended().len() > 4
}

/// The hole of the convex N x N corner `corner` of more than four ball rounds between planes
/// (rows `PF5933`, `PF6121`, [`crate::corner::mixed_convex_nxn`]), as the pin's regular
/// topology makes it (`make_convex_nxn_corner_topology` without a setback): on each face the
/// rails of the two rounds beside it cross (its `RailXRail` vertex, a closed-form crossing of
/// two lines in the face's plane), and each round ends on its cross-section rib between its
/// two crossings (the pin's `FilletBrep::calc_cross_section`). Each rib is [`rib`]
/// ([`SectionForm::Rib`]): the round's arc between its crossings carried along its axis by a
/// cubic that turns its tangent at each crossing onto the other round's rail, so the patch
/// can be tangent to both rounds there (why the pin's ellipse rib does not serve: [`rib`]).
/// Where that lift is proved less than the corner's ends may stand apart ([`unlifted`];
/// untapered it is only the coordinates' rounding: the crossings at one distance along the
/// round, the rails there square to it) the rib is the round's section, the arc of its ball
/// ([`SectionForm::Arc`]), as one rational quadratic. Each spring is a point ([`SpringForm::Point`]); the hole is the
/// one the fill machinery of the vertex blend (row `BL14d`) takes, each round's setback its
/// least ([`crate::corner::setbacks`]) with its section's points its rib's ends.
///
/// Work: the corner's closed-form setbacks; one crossing of two lines per face; one rib per
/// round, a rational quadratic arc, of degree 5 where lifted (one cubic Hermite lift).
///
/// # Errors
///
/// [`HoleError::Setback`] as [`crate::corner::setbacks`]; [`HoleError::NoLoop`] where the
/// faces close in no one loop; [`HoleError::Pinched`] where the rails on a face do not cross;
/// [`HoleError::NotCircle`] for a round that is no cylinder; [`HoleError::NoCentre`]
/// for a rib not made on its round.
pub(crate) fn hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<SetbackHole, HoleError> {
    let v = corner.vertex();
    let bad_loop = HoleError::NoLoop { vertex: v };
    let tol = body.resolution().approx().mm();
    let mut sets: Vec<(EdgeSetback, Vec3)> = Vec::with_capacity(corner.blended().len());
    for s in closed_setbacks(body, plan, asks, corner, opts)? {
        let (a, _) = line_away(body, s.edge, v).ok_or(HoleError::NoCentre { edge: s.edge })?;
        // each rail is a line along the edge: its end at the least
        let back = a * (s.chosen.mm() - s.least.mm());
        let [p, q] = s.section;
        sets.push((
            EdgeSetback {
                chosen: s.least,
                section: [p - back, q - back],
                ..s
            },
            a,
        ));
    }
    let plain: Vec<EdgeSetback> = sets.iter().map(|x| x.0).collect();
    let order = loop_order(v, &plain)?;
    let end_on = |s: &EdgeSetback, f: FaceId| {
        s.faces
            .iter()
            .zip(s.section)
            .find_map(|(x, p)| (*x == f).then_some(p))
            .ok_or(bad_loop)
    };
    let n = order.len();
    // on each face, where the rails of the round before it in the loop and the round after
    // cross (the pin's RailXRail vertex), as a point of each round's own rail: one point up
    // to the rails' gap, within the body's accuracy
    let mut crossings: Vec<([Point3; 2], f64)> = Vec::with_capacity(n);
    for k in 0..n {
        let (i, face) = *order.get(k).ok_or(bad_loop)?;
        let (j, _) = *order.get((k + 1) % n).ok_or(bad_loop)?;
        let (si, ai) = *sets.get(i).ok_or(bad_loop)?;
        let (sj, aj) = *sets.get(j).ok_or(bad_loop)?;
        let (p, q) = (end_on(&si, face)?, end_on(&sj, face)?);
        let pinched = HoleError::Pinched { face };
        let (s, t) = scx_algo::geom::line::line_line_closest_point(p, ai, q, aj).ok_or(pinched)?;
        let (x, y) = (p + ai * s, q + aj * t);
        let gap = x.distance(y);
        if gap > tol || gap.is_nan() {
            return Err(pinched);
        }
        crossings.push(([x, y], gap));
    }
    let mut out = SetbackHole {
        vertex: v,
        setbacks: Vec::with_capacity(n),
        sections: Vec::with_capacity(n),
        springs: Vec::with_capacity(n),
    };
    for k in 0..n {
        let (i, next_face) = *order.get(k).ok_or(bad_loop)?;
        let (_, prev_face) = *order.get((k + n - 1) % n).ok_or(bad_loop)?;
        let (j, _) = *order.get((k + 1) % n).ok_or(bad_loop)?;
        let (si, ai) = *sets.get(i).ok_or(bad_loop)?;
        let (sj, aj) = *sets.get(j).ok_or(bad_loop)?;
        let (h, _) = *order.get((k + n - 1) % n).ok_or(bad_loop)?;
        let (_, a_prev) = *sets.get(h).ok_or(bad_loop)?;
        let ([_, from], gap_from) = *crossings.get((k + n - 1) % n).ok_or(bad_loop)?;
        let ([to, _], gap_to) = *crossings.get(k).ok_or(bad_loop)?;
        let feet = [
            RibFoot {
                at: from,
                gap: gap_from,
                face: prev_face,
                partner: a_prev,
            },
            RibFoot {
                at: to,
                gap: gap_to,
                face: next_face,
                partner: aj,
            },
        ];
        let section = rib(plan, si.edge, ai, &feet, tol)?;
        let [from, to] = section.ends;
        out.sections.push(section);
        out.springs
            .push(point_spring(next_face, [si.edge, sj.edge], to)?);
        let [f0, f1] = si.faces;
        let end = |f: FaceId| if f == prev_face { from } else { to };
        out.setbacks.push(EdgeSetback {
            section: [end(f0), end(f1)],
            ..si
        });
    }
    Ok(out)
}

/// One end of a round's rib ([`rib`]): its crossing with the rail of a round beside it.
#[derive(Debug, Clone, Copy)]
struct RibFoot {
    /// The crossing, as a point of the rib's own round's rail.
    at: Point3,
    /// How far the other round's rail is from it there.
    gap: f64,
    /// The face both rails are on.
    face: FaceId,
    /// The unit direction of the other round's edge.
    partner: Vec3,
}

/// Whether a rib may be its section's arc, its lift ([`rib`], Bernstein coefficients `lift`)
/// left out: what that moves is bounded, not guessed from the size of the coordinates.
///
/// - **Place.** The rib is the arc plus `h(t)` along the axis at the same parameter, so no point
///   moves by more than `max |h_i|` (the cubic is in its coefficients' hull). Its end is
///   then at most `off + max |h_i|` from its crossing, `off` how far the crossing was moved
///   onto the cylinder. Two ribs meet at a crossing whose two rail points are `gap` apart: with
///   each held to half of `tol` less `gap`, their ends stay within `tol` of each other.
/// - **Direction.** The arc's derivative is square to the axis, so leaving out `h'` turns the
///   tangent by `atan(|h'| / |arc'|)` at most, `|h'| <= 3 max |h_{i+1} - h_i|`. The quadratic's
///   speed is `2 r sin(half) / W(t)`, and its weight `W <= 1` (the end weights 1, the middle one
///   a cosine), so it is at least `2 r sin(half)`, the `chord`. A quarter of
///   [`scx_make::G1_ANGLE`] each: the two ribs at a crossing spend half of what the patch
///   must be proved tangent within, which leaves it the other half.
///
/// A lift of exactly none leaves nothing out. A bound that is no number keeps the lift.
fn unlifted(lift: &[f64; 4], chord: f64, ends: [(f64, f64); 2], tol: f64) -> bool {
    if lift.iter().all(|h| *h == 0.0) {
        return true;
    }
    let most = lift.iter().fold(0.0_f64, |m, h| m.max(h.abs()));
    let [h0, h1, h2, h3] = *lift;
    let step = [h1 - h0, h2 - h1, h3 - h2]
        .iter()
        .fold(0.0_f64, |m, d| m.max(d.abs()));
    // the fold drops a NaN, the sum does not
    lift.iter().sum::<f64>().is_finite() && left_out(most, step, chord, ends, tol)
}

/// [`unlifted`]'s two bounds, for a lift in any direction: `most` the largest of its
/// coefficients' lengths, `step` of their differences'. No bound that is no number holds.
fn left_out(most: f64, step: f64, chord: f64, ends: [(f64, f64); 2], tol: f64) -> bool {
    ends.iter()
        .all(|(gap, off)| 0.5 * gap + off + most <= 0.5 * tol)
        && 3.0 * step <= 0.25 * scx_make::G1_ANGLE * chord
}

/// Round `edge`'s rib from `feet[0]` to `feet[1]`, its crossings with the rails
/// of the rounds beside it ([`hole`], row
/// `PF6121`): its ball's arc about the axis from the first, round to the angle of the second
/// (one rational quadratic, [`crate::law_coons::arc_crv`]), carried along the axis by the
/// cubic `h` of `h(0) = 0`, `h(1) = dz` (the ends' distance along the axis) whose slopes at
/// the ends turn the rib's tangent there onto the partner's rail: the rational curve of degree
/// 5 whose homogeneous points are the arc's times `1 + (h, 0)`, on the round's cylinder
/// exactly (its radial part is the arc's, whose ends are put on the cylinder first: an arc
/// between points of unequal distance from the axis leaves it between them). Where `h` is
/// none, or leaving it out is proved to move the rib by less than the ends at the corner may
/// stand apart (`tol`, [`unlifted`]), the rib is the round's section, kept as its arc, and its
/// second end is the arc's own, moved back along the rail by `dz`: the one pair of ends the
/// section, the patch's side and the rails are all given.
///
/// Why the partner's rail: at a crossing `X` of rounds `i` and `j` the patch's sides are the
/// ribs, `T_i` and `T_j` their tangents, and one twist must serve both sides' tangency:
/// `T_j . W_i(T_i) = s T_i . W_j(T_j)`, `W` each cylinder's shape operator for its outward
/// normal (`(1/r)` times the part square to its axis) and `s = N_i . N_j = +-1` (`-1` where
/// a convex round meets a concave one, as at every crossing of this corner). `T_i` along `j`'s
/// axis and `T_j` along `i`'s make both sides zero for either sign and any radii; ribs square
/// to their axes meet it only where the axes are square (`T_i . T_j (1/r_i + 1/r_j) = 0`
/// otherwise), and the pin's rib (`create_uv_curve`'s carried section, the ellipse in the
/// plane through the ends) does not on drafted faces. Beyond the pin (own
/// design; Brett ruled the smooth corner, D104).
///
/// # Errors
///
/// [`HoleError::NotCircle`] where the round is no cylinder; [`HoleError::NoCentre`] where
/// the arc has no span (its ends a half turn apart or more) or a partner runs along the axis.
fn rib(
    plan: &Plan,
    edge: EdgeId,
    along: Vec3,
    feet: &[RibFoot; 2],
    tol: f64,
) -> Result<HoleSection, HoleError> {
    let not_round = HoleError::NotCircle { edge };
    let (run, _) = crate::runout::run_of(plan, edge).ok_or(not_round)?;
    let Some(ExactRound::Cylinder(cyl)) = run.exact() else {
        return Err(not_round);
    };
    rib_on(&cyl, edge, along, feet, tol)
}

/// [`rib`] on the round's cylinder `cyl`.
fn rib_on(
    cyl: &Cylinder,
    edge: EdgeId,
    along: Vec3,
    feet: &[RibFoot; 2],
    tol: f64,
) -> Result<HoleSection, HoleError> {
    let bad = HoleError::NoCentre { edge };
    let faces = feet.map(|f| f.face);
    let frame = cyl.frame();
    let (o, z, r) = (frame.origin(), frame.z().as_vec(), cyl.radius());
    // the axis's point beside `p`, and `p` put on the cylinder square to the axis
    let on = |p: Point3| {
        let foot = o + z * (p - o).dot(z);
        let out = p - foot;
        let k = r.mm() / out.length();
        k.is_finite().then(|| (foot, foot + out * k)).ok_or(bad)
    };
    let [a, b] = feet;
    let ((centre, from), (_, to)) = (on(a.at)?, on(b.at)?);
    let dz = (to - from).dot(z);
    let level = to - z * dz;
    let round = crate::law_coons::arc_crv(centre, from, level).map_err(|_| bad)?;
    let q = round.seg.first().ok_or(bad)?;
    let [q0, q1, q2] = q.as_slice() else {
        return Err(bad);
    };
    // square to the axis
    let [d0, d1] = arc_ends([q0, q1, q2]);
    // the lift's slope that turns the derivative `d` onto the partner `a`: with `a`'s part
    // square to the axis along `d`, `d + z m` is `a` times `(d . a) / |a x z|^2`
    let slope = |d: Vec3, a: Vec3| {
        let m = a.dot(z) * d.dot(a) / a.cross(z).length_squared();
        m.is_finite().then_some(m).ok_or(bad)
    };
    let (m0, m1) = (slope(d0, a.partner)?, slope(d1, b.partner)?);
    // the cubic Hermite lift in Bernstein form
    let lift = [0.0, m0 / 3.0, dz - m1 / 3.0, dz];
    // perf: one rational quadratic (degree 2, not 5) where the lift is less than the corner's
    // ends may stand apart: the patch over six sides of degree 5 costs hundreds of times as
    // much. An untapered body off the axes' directions reads its square crossings no closer
    // than their rounding.
    let off = [(a.gap, a.at.distance(from)), (b.gap, b.at.distance(to))];
    if unlifted(&lift, from.distance(level), off, tol) {
        return arc(edge, along, centre, r.mm(), [from, level], faces);
    }
    let ends = [from, to];
    let curve = lifted(q, |j, w| lift.get(j).map(|h| z * w * *h))
        .and_then(|c| to_curve(&c).ok())
        .ok_or(bad)?;
    Ok(HoleSection {
        edge,
        form: SectionForm::Rib {
            origin: o,
            axis: z,
            radius: r,
        },
        curve: Curve::Nurbs(Arc::new(curve)),
        over: Extent1d::new(0.0, 1.0).ok_or(bad)?,
        ends,
        faces,
        along,
    })
}

/// The derivatives at the ends of the rational quadratic of homogeneous points `q`:
/// `2 (w1 / w0) (P1 - P0)` and `2 (w1 / w2) (P2 - P1)`, `P` a homogeneous point over its weight.
fn arc_ends([q0, q1, q2]: [&[f64; 4]; 3]) -> [Vec3; 2] {
    let pt = |&[x, y, zz, w]: &[f64; 4]| Point3::new(x / w, y / w, zz / w);
    let ([.., w0], [.., w1], [.., w2]) = (*q0, *q1, *q2);
    [
        (pt(q1) - pt(q0)) * (2.0 * w1 / w0),
        (pt(q2) - pt(q1)) * (2.0 * w1 / w2),
    ]
}

/// The rational quadratic span `arc` carried by a cubic lift: the arc (degree 2) times the
/// lift, degree 5, `L_k = sum over i + j = k of C(2, i) C(3, j) / C(5, k) (q_i + w_i h_j)`,
/// `lift(j, w)` the lift's Bernstein coefficient `h_j` times the weight `w`. With no lift it is
/// the arc raised to degree 5, the same curve by the same parameter. `None` for a span of
/// another degree, or a lift of fewer than four coefficients.
fn lifted(arc: &[[f64; 4]], lift: impl Fn(usize, f64) -> Option<Vec3>) -> Option<Crv> {
    let c2 = [1.0, 2.0, 1.0];
    let c3 = [1.0, 3.0, 3.0, 1.0];
    let c5 = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
    if arc.len() != c2.len() {
        return None;
    }
    let mut seg = vec![[0.0; 4]; 6];
    for (i, (qi, &ci)) in arc.iter().zip(&c2).enumerate() {
        for (j, &cj) in c3.iter().enumerate() {
            let (slot, &ck) = seg.get_mut(i + j).zip(c5.get(i + j))?;
            let f = ci * cj / ck;
            let [x, y, zz, w] = *qi;
            let h = lift(j, w)?;
            let [sx, sy, sz, sw] = slot;
            *sx += f * (x + h.x);
            *sy += f * (y + h.y);
            *sz += f * (zz + h.z);
            *sw += f * w;
        }
    }
    Some(Crv {
        brk: vec![0.0, 1.0],
        seg: vec![seg],
    })
}

/// The most the normal of a net round's own face may lean from its rib's field along the rib
/// ([`net_rib`], [`super::rib_normal`]): half of what the patch may from the round, the patch
/// having the other half from that field ([`fill`]).
pub(crate) const RIB_ANGLE: f64 = 0.5 * scx_make::G1_ANGLE;

/// Whether some face at `corner` is a NURBS surface: its rails cross where they are solved on
/// the faces ([`net_hole`]), not in the closed form of planes ([`hole`]).
fn on_nets(body: &Brep, corner: &Corner) -> bool {
    corner
        .blended()
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter_map(|f| body.face(f))
        .any(|f| matches!(f.surface(), Surface::Nurbs(_)))
}

/// [`hole`] where a face at the corner is a NURBS surface (row `PF6552`): the same hole, its
/// crossings solved on the faces themselves ([`general::crossings`], sampled under
/// [`Owed::CrossingNewton`], which the setbacks carry). A round between two planes keeps its
/// cylinder and its [`rib`], the partner's direction its rail's at the crossing; any other
/// is a net, and its rib is [`net_rib`]. No face is read as a plane and no centre's path as a
/// line.
///
/// Work: one Newton solve per face with its checks; one rib per round.
///
/// # Errors
///
/// [`HoleError::Setback`] as [`general::crossings`]; [`HoleError::NoLoop`]; [`net_rib`]'s and
/// [`rib`]'s.
fn net_hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackHole, HoleError> {
    let v = corner.vertex();
    let bad_loop = HoleError::NoLoop { vertex: v };
    let tol = body.resolution().approx().mm();
    let (crossings, sets) = general::crossings(body, plan, asks, corner, opts, budget, stop)
        .map_err(HoleError::Setback)?;
    let order = loop_order(v, &sets)?;
    let n = order.len();
    let mut out = SetbackHole {
        vertex: v,
        setbacks: Vec::with_capacity(n),
        sections: Vec::with_capacity(n),
        springs: Vec::with_capacity(n),
    };
    for k in 0..n {
        let (i, next_face) = *order.get(k).ok_or(bad_loop)?;
        let (_, prev_face) = *order.get((k + n - 1) % n).ok_or(bad_loop)?;
        let (j, _) = *order.get((k + 1) % n).ok_or(bad_loop)?;
        let (si, sj) = (*sets.get(i).ok_or(bad_loop)?, *sets.get(j).ok_or(bad_loop)?);
        let foot = |face: FaceId| -> Result<NetFoot, HoleError> {
            let x = crossings.iter().find(|x| x.face == face).ok_or(bad_loop)?;
            let own = x.rounds.iter().find(|r| r.edge == si.edge);
            let partner = x.rounds.iter().find(|r| r.edge != si.edge);
            Ok(NetFoot {
                at: x.at,
                face,
                own: *own.ok_or(bad_loop)?,
                partner: partner.ok_or(bad_loop)?.rail,
            })
        };
        let feet = [foot(prev_face)?, foot(next_face)?];
        let exact = crate::runout::run_of(plan, si.edge)
            .is_some_and(|(run, _)| matches!(run.exact(), Some(ExactRound::Cylinder(_))));
        let section = if exact {
            let plain = feet.map(|f| RibFoot {
                at: f.at,
                gap: 0.0,
                face: f.face,
                partner: f.partner,
            });
            let [f, _] = &feet;
            rib(plan, si.edge, f.own.path, &plain, tol)?
        } else {
            net_rib(si.edge, &feet, tol)?
        };
        let [from, to] = section.ends;
        out.sections.push(section);
        out.springs
            .push(point_spring(next_face, [si.edge, sj.edge], to)?);
        let [f0, f1] = si.faces;
        let end = |f: FaceId| if f == prev_face { from } else { to };
        out.setbacks.push(EdgeSetback {
            section: [end(f0), end(f1)],
            ..si
        });
    }
    Ok(out)
}

/// One end of a net round's rib ([`net_rib`]): its crossing with the rail beside it.
#[derive(Debug, Clone, Copy)]
struct NetFoot {
    /// The crossing.
    at: Point3,
    /// The face both rails are on.
    face: FaceId,
    /// The round itself there.
    own: general::RailAt,
    /// The velocity of the other round's rail there.
    partner: Vec3,
}

/// Net round `edge`'s rib from `feet[0]` to `feet[1]` (row `PF6552`): [`rib`] with the ball's
/// centre on a curved path. `R = r e + L`: `e` the great-circle arc between the two contact
/// normals (one rational quadratic) and `L` a cubic, so `R` is of degree 5.
///
/// - **The ends.** `R` leaves each crossing along the partner's rail `B`: `R' = a B`, `a` set so
///   that the part of `a B` across the round is the arc's own, `r |e'|`. For that motion of the
///   contact the ball's centre moves at `k T`, `T` its path's unit direction and
///   `k = a (B . T) / (A . T)`, `A` the round's own rail's velocity where the centre moves at `T`
///   (the contact circle is square to the path: its equation differentiated along both).
/// - **The centre.** `c` is the cubic through both centres with those velocities, and `L` the
///   one through them with `a B - r e'`.
/// - **The normal.** `(R - c) / r` is the round's own normal at both ends, and its derivative
///   along the rib there too, `(a B - k T) / r`. So at a crossing both rounds' twists are the
///   face's second form on the two rails, `-dN(A) . B`, and one twist serves both sides
///   ([`rib`]'s condition, zero there between planes). Between the ends it is an
///   approximation, bounded against the round's own face where that is trimmed
///   ([`super::rib_normal`]).
/// - **A straight path.** `a B - r e' = k T`, so `L = c`, along the axis: today's lifted rib,
///   parameter for parameter.
///
/// Where `L` is proved to move the rib by less than the corner's ends may stand apart
/// ([`left_out`]) the rib is the arc about the first centre, a rational quadratic.
///
/// # Errors
///
/// [`HoleError::NoCentre`] where the arc has no span or an end is no number;
/// [`HoleError::Pinched`] where the two rails on a face are not resolved apart.
fn net_rib(edge: EdgeId, feet: &[NetFoot; 2], tol: f64) -> Result<HoleSection, HoleError> {
    let bad = HoleError::NoCentre { edge };
    let [a, b] = feet;
    let radius = a.own.radius;
    let r = radius.mm();
    let unit = |f: &NetFoot| {
        (f.at - f.own.centre)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
            .ok_or(bad)
    };
    let (e0, e1) = (unit(a)?, unit(b)?);
    let o = Point3::ORIGIN;
    let round = crate::law_coons::arc_crv(o, o + e0, o + e1).map_err(|_| bad)?;
    let q = round.seg.first().ok_or(bad)?;
    let [q0, q1, q2] = q.as_slice() else {
        return Err(bad);
    };
    let [d0, d1] = arc_ends([q0, q1, q2]);
    // the slopes of `L` and of `c` at a foot, the arc's derivative there `d`
    let slopes = |d: Vec3, f: &NetFoot| {
        let len = d.length();
        let across = f.partner.dot(d) / len;
        // the partner's rail runs along the round's own: the rails do not cross
        if across.is_nan() || across.abs() * r <= tol {
            return Err(HoleError::Pinched { face: f.face });
        }
        let along = f.partner * (r * len / across);
        // `A . T` is proved clear of zero where the crossing is solved
        let k = along.dot(f.own.path) / f.own.rail.dot(f.own.path);
        Ok((along - d * r, f.own.path * k))
    };
    let ((l0, c0), (l1, c1)) = (slopes(d0, a)?, slopes(d1, b)?);
    let (from, to) = (a.at - e0 * r, b.at - e1 * r);
    let cubic = |m0: Vec3, m1: Vec3| [from, from + m0 / 3.0, to - m1 / 3.0, to];
    let (lift, centre) = (cubic(l0, l1), cubic(c0, c1));
    let finite = |c: &[Point3; 4]| c.iter().all(|p| p.to_vec().length().is_finite());
    if !(finite(&lift) && finite(&centre)) {
        return Err(bad);
    }
    // perf: one rational quadratic, as [`rib_on`], where the lift moves nothing resolved
    let [_, p1, p2, p3] = lift;
    let most = [p1, p2, p3]
        .iter()
        .fold(0.0_f64, |m, p| m.max(p.distance(from)));
    let step = p1.distance(from).max(p2.distance(p1)).max(p3.distance(p2));
    let chord = r * (e1 - e0).length();
    let faces = feet.map(|f| f.face);
    let (curve, centre, ends) = if left_out(most, step, chord, [(0.0, 0.0); 2], tol) {
        let level = from + e1 * r;
        let arc = crate::law_coons::arc_crv(from, a.at, level).map_err(|_| bad)?;
        (to_curve(&arc).map_err(|_| bad)?, [from; 4], [a.at, level])
    } else {
        let sized: Vec<[f64; 4]> = q
            .iter()
            .map(|&[x, y, z, w]| [x * r, y * r, z * r, w])
            .collect();
        let curve = lifted(&sized, |j, w| lift.get(j).map(|p| p.to_vec() * w))
            .and_then(|c| to_curve(&c).ok())
            .ok_or(bad)?;
        (curve, centre, [a.at, b.at])
    };
    Ok(HoleSection {
        edge,
        form: SectionForm::Ball { centre, radius },
        curve: Curve::Nurbs(Arc::new(curve)),
        over: Extent1d::new(0.0, 1.0).ok_or(bad)?,
        ends,
        faces,
        along: a.own.path,
    })
}

/// Whether `corner` (already the convex N x N corner of more than four ball rounds along
/// lines between planes or NURBS faces, no face's corner concave: [`crate::corner::mixed_convex_nxn`]) is
/// the crossing of two convex ridges over four valleys (row `PF5994`): eight rounds, in the
/// faces' loop about the vertex convex and concave in turn. Only the rounds' own kinds and
/// order are asked, not the angle between a ridge's two halves: no dimension of the body turns
/// one class into the other while its rounds stay as they are (row `PF6121`). Work: the loop.
pub(crate) fn crossing_class(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let v = corner.vertex();
    let blended = corner.blended();
    if blended.len() != 8 {
        return false;
    }
    let mut faces = Vec::with_capacity(blended.len());
    for &e in blended {
        let Some(edge) = body.edge(e) else {
            return false;
        };
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let &[a, b] = fins.as_slice() else {
            return false;
        };
        faces.push([a, b]);
    }
    let Ok(order) = loop_of(v, &faces) else {
        return false;
    };
    let edge_at = |k: usize| order.get(k % 8).and_then(|&(i, _)| blended.get(i).copied());
    let mut convex = Vec::with_capacity(8);
    for k in 0..8 {
        let Some(e) = edge_at(k) else {
            return false;
        };
        let Some(bend) = bend_of(plan, e) else {
            return false;
        };
        convex.push(bend == Bend::Convex);
    }
    let first = convex.first().copied().unwrap_or(false);
    convex
        .iter()
        .enumerate()
        .all(|(k, &c)| c == (first == (k % 2 == 0)))
}

/// Whether `corner` is set back by this route, past its rails' crossings: the crossing class
/// ([`crossing_class`]) where the corner is routed here, or will be once its faces, planes
/// written as NURBS surfaces, are put on their planes ([`crate::flat::flattens`]). So a
/// setback asked there is one this corner takes ([`crate::corner::mixed_setback`], row
/// `PF5803`). Work: the corner's route and its class.
pub(crate) fn sets_back(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> bool {
    let here = match classify(body, plan, asks, corner, opts) {
        CornerRoute::ConvexNxN => n_sided(corner),
        CornerRoute::ViaSetback {
            event: CornerEvent::Mixed,
            why: SetbackWhy::NotPlanar,
            ..
        } => true,
        _ => false,
    };
    here && crossing_class(body, plan, corner)
}

/// The hole of the crossing class (row `PF5994`, [`crossing_class`]): the setback hole
/// ([`crate::setback::setback_hole`]), every round set back to its default or the setback
/// asked, past both its crossings (its least is the farther, [`setbacks`]), its section the
/// arc of its ball about the centre found from the vertex's foot on its line (row `PF5999`),
/// and on each face the parabola spring between the two rails' ends, its reaches to the
/// rails' crossing positive ([`crate::setback::spring`], [`HoleError::Pinched`] else). Then
/// checked as a whole, as the hole's own rules do not: each edge's two final end claims
/// together ([`end_claims`]); each spring on its face's side of both edges at the vertex
/// ([`HoleError::SpringSide`]); each clear of the face's other edges and their rounds' rails,
/// and of the other set-back corners' springs on its face ([`HoleError::SpringClearance`]).
///
/// Work: the setback hole; per face its edges and the springs of the set-back corners at its
/// other vertices, a unit each and one for each corner of the plan looked through.
///
/// # Errors
///
/// [`FillError::Hole`] with [`crate::setback::setback_hole`]'s, with [`HoleError::Setback`]
/// ([`crate::corner::SetbackError::TooLong`]) where the claims at an edge's ends overlap, and
/// with [`HoleError::SpringSide`] or [`HoleError::SpringClearance`]; [`FillError::Patch`]
/// where `stop` is set or the budget runs out.
fn crossing_hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackHole, FillError> {
    let v = corner.vertex();
    let hole = match crate::setback::setback_hole(body, plan, asks, corner, opts, budget, stop) {
        Err(HoleError::Setback(SetbackError::TooLong { edge, largest }))
            if opts.asked(edge, v).is_some() =>
        {
            let largest = asked_room(body, plan, asks, opts, v, edge, largest, budget, stop)?;
            return Err(HoleError::Setback(SetbackError::TooLong { edge, largest }).into());
        }
        hole => hole?,
    };
    end_claims(body, plan, asks, opts, &hole, budget, stop)?;
    let at = body
        .vertex(v)
        .ok_or(HoleError::NoLoop { vertex: v })?
        .point();
    for spring in &hole.springs {
        let face = spring.faces[0];
        let SpringForm::Parabola { crossing: x } = spring.form else {
            return Err(HoleError::SpringSide { face }.into());
        };
        let (Some((a, _)), Some((b, _))) = (
            line_away(body, spring.from, v),
            line_away(body, spring.to, v),
        ) else {
            return Err(HoleError::SpringSide { face }.into());
        };
        let [p, q] = spring.ends;
        let tri = [p, x, q];
        if !tri.iter().all(|&y| inside_corner(at, a, b, y)) {
            return Err(HoleError::SpringSide { face }.into());
        }
        clear_on_face(
            body,
            plan,
            asks,
            opts,
            [spring.from, spring.to],
            (face, spring.normals[0]),
            tri,
            v,
            budget,
            stop,
        )?;
    }
    Ok(hole)
}

/// Whether `y` lies strictly inside the plane corner at `at` between the unit directions `a`
/// and `b` (less than a half turn apart): `y - at = s a + t b` (in their plane) with `s`, `t`
/// both positive.
fn inside_corner(at: Point3, a: Vec3, b: Vec3, y: Point3) -> bool {
    let d = y - at;
    let c = a.dot(b);
    let det = 1.0 - c * c;
    if det.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return false;
    }
    let s = (d.dot(a) - c * d.dot(b)) / det;
    let t = (d.dot(b) - c * d.dot(a)) / det;
    s > 0.0 && t > 0.0
}

/// Each round of `hole`'s setback at its vertex and the claim at its edge's far end held
/// together (t2 1221zzRT): [`crate::corner::room`] reserves the far corner's least only, where
/// a far corner that is set back too ([`far_setback`]) claims its own setback. Both must fit
/// on the edge short of its margin ([`crate::corner::span_room`]).
///
/// # Errors
///
/// [`HoleError::Setback`] with [`crate::corner::SetbackError::TooLong`] naming the edge and
/// the largest setback the far claim leaves, or [`far_setback`]'s; [`FillError::Patch`] where
/// `stop` is set or the budget runs out.
fn end_claims(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    hole: &SetbackHole,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), FillError> {
    let v = hole.vertex;
    for s in &hole.setbacks {
        let Some(edge) = body.edge(s.edge) else {
            return Err(HoleError::NoCentre { edge: s.edge }.into());
        };
        let [a, b] = edge.ends();
        let far = if a == v { b } else { a };
        if far == v {
            continue;
        }
        let Some(c) = set_back_at(body, plan, asks, opts, far, budget, stop)? else {
            continue;
        };
        let theirs = setbacks(body, plan, asks, c, opts, budget, stop)
            .map_err(HoleError::Setback)?
            .into_iter()
            .find(|x| x.edge == s.edge)
            .ok_or(HoleError::NoCentre { edge: s.edge })?
            .chosen
            .mm();
        let span = span_room(body, s.edge).map_err(HoleError::Setback)?;
        let taken = s.chosen.mm() + theirs;
        if taken.is_nan() || span.is_nan() || taken > span {
            return Err(HoleError::Setback(SetbackError::TooLong {
                edge: s.edge,
                largest: Length::from_mm(span - theirs),
            })
            .into());
        }
    }
    Ok(())
}

/// The largest setback that may be asked along `e` at `v`: `largest`, what the far corner's
/// rails leave, less the quarter of the radius an unasked setback there keeps past them, so
/// that the size a refusal names is one both ends hold.
///
/// # Errors
///
/// [`set_back_at`]'s; [`HoleError::Setback`] where the far end has no closed form.
#[allow(clippy::too_many_arguments)]
fn asked_room(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    v: VertexId,
    e: EdgeId,
    largest: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Length, FillError> {
    let Some([a, b]) = body.edge(e).map(scx_brep::Edge::ends) else {
        return Ok(largest);
    };
    let far = if a == v { b } else { a };
    if far == v || opts.asked(e, far).is_some() {
        return Ok(largest);
    }
    let Some(c) = set_back_at(body, plan, asks, opts, far, budget, stop)? else {
        return Ok(largest);
    };
    let theirs = unasked_least(body, plan, asks, c, e, budget, stop).map_err(HoleError::Setback)?;
    let span = span_room(body, e).map_err(HoleError::Setback)?;
    Ok(Length::from_mm(largest.mm().min(span - theirs)))
}

/// Charges `work` units of the checks' scans and polls `stop`.
///
/// # Errors
///
/// [`FillError::Patch`] with [`PatchError::Stopped`] or [`PatchError::Exhausted`].
fn step(work: usize, budget: &mut Budget, stop: &Stop) -> Result<(), FillError> {
    stop.check().map_err(|_| PatchError::Stopped)?;
    budget.charge(work as u64).map_err(PatchError::Exhausted)?;
    Ok(())
}

/// The corner of `plan` at `w` where it is set back: by a setback fill
/// ([`CornerRoute::ViaSetback`]) or by this route past the crossings
/// ([`crossing_class`]); `None` for any other corner, or none. Work: a unit for each corner
/// of the plan.
///
/// # Errors
///
/// [`FillError::Patch`] where `stop` is set or the budget runs out.
fn set_back_at<'p>(
    body: &Brep,
    plan: &'p Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    w: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<&'p Corner>, FillError> {
    step(plan.corners().len(), budget, stop)?;
    let Some(c) = plan.corners().iter().find(|c| c.vertex() == w) else {
        return Ok(None);
    };
    let set_back = match classify(body, plan, asks, c, opts) {
        CornerRoute::ViaSetback { .. } => true,
        CornerRoute::ConvexNxN => n_sided(c) && crossing_class(body, plan, c),
        _ => false,
    };
    Ok(set_back.then_some(c))
}

/// Points whose hull, widened by the distance returned with them, holds the rail on `face` of
/// the round `planned` along `edge`: over each span's uv box, which is certified to hold the
/// ball's exact feet ([`scx_surface::blend::RailSpan::cells`]), the corners of the box on a
/// plane the round was planned on, the control points of the net over it on a net
/// ([`on_net`]). The distance is what the restriction's and the points' arithmetic, and that of
/// the gap measured to them, may be out by. `None` where the round has no such spans on the
/// face, its support is another surface, or a box has no one place on the net. Work: a unit for each
/// span, and for each control point of a net it is cut from, charged first.
///
/// # Errors
///
/// [`FillError::Patch`] where `stop` is set or the budget runs out.
fn rail_hull(
    planned: &crate::Planned,
    edge: EdgeId,
    face: FaceId,
    apart: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec<Point3>, f64)>, FillError> {
    let mut out = Vec::new();
    let mut degrees = [0, 0];
    let mut margin = 0.0_f64;
    let Some(trace) = planned.trace() else {
        return Ok(None);
    };
    for run in trace.runs().iter().filter(|r| r.covers(edge)) {
        let Some(k) = run.faces().iter().position(|&f| f == face) else {
            return Ok(None);
        };
        let Some(support) = run
            .blend()
            .supports()
            .get(k)
            .map(scx_surface::blend::Support::surface)
        else {
            return Ok(None);
        };
        for span in run.spans() {
            let Some(cell) = span.cells().get(k).copied() else {
                return Ok(None);
            };
            match support {
                Surface::Plane(p) => {
                    step(1, budget, stop)?;
                    out.extend(
                        [
                            (cell.x_min(), cell.y_min()),
                            (cell.x_max(), cell.y_min()),
                            (cell.x_max(), cell.y_max()),
                            (cell.x_min(), cell.y_max()),
                        ]
                        .map(|(u, v)| p.point(Point2::new(u, v))),
                    );
                }
                Surface::Nurbs(net) => {
                    step(1 + net.points().points().len(), budget, stop)?;
                    let cell = match on_net(net, cell, apart) {
                        OnNet::Part(cell) => cell,
                        OnNet::Off => continue,
                        OnNet::Unplaced => return Ok(None),
                    };
                    let Ok(part) = net.restrict(&cell) else {
                        return Ok(None);
                    };
                    let positive = |w: &f64| *w > 0.0;
                    if !part
                        .weights()
                        .is_none_or(|w| w.points().iter().all(positive))
                    {
                        return Ok(None);
                    }
                    // the points cut are divided by weights no smaller than the least
                    let weights = net.weights().map_or(1.0, |w| {
                        let (lo, hi) = (w.points().iter())
                            .fold((f64::INFINITY, 0.0_f64), |(lo, hi), &x| {
                                (lo.min(x), hi.max(x))
                            });
                        hi / lo
                    });
                    if !(weights > 0.0 && weights.is_finite()) {
                        return Ok(None);
                    }
                    for (d, axis) in degrees.iter_mut().zip([ParamAxis::U, ParamAxis::V]) {
                        *d = net.degree(axis).max(*d);
                    }
                    let largest = (net.points().points().iter().flatten())
                        .fold(0.0_f64, |m, x| m.max(x.abs()));
                    margin = margin.max(2.0 * weights * cut_error(largest, degrees));
                    let points = part.points().points().iter();
                    out.extend(points.map(|&p| Point3::from_array(p)));
                }
                _ => return Ok(None),
            }
        }
    }
    let largest = out.iter().fold(0.0_f64, |m, p| m.max(p.to_vec().length()));
    margin += cut_error(largest, []);
    Ok((!out.is_empty()).then_some((out, margin)))
}

/// Where a rail's uv box lies on a net ([`on_net`]).
enum OnNet {
    /// The part of the net's domain that holds all of the box that is on the net.
    Part(Extent2d),
    /// Wholly past the net's ends.
    Off,
    /// Not in one piece on the net.
    Unplaced,
}

/// The part of `net`'s domain that `cell` covers, widened outward by a hair, so that a box
/// along the net's side, of no width inside it, is kept.
///
/// A march may run past the end of a net that does not close: what lies past it is on no face
/// of the net, whose trims are in its domain, and is left out. Along a direction whose ends may
/// meet (a corner of the one end within `apart` of the other's), what lies past an end may be on
/// the net again, at the other: such a box is [`OnNet::Unplaced`].
fn on_net(net: &NurbsSurface<3>, cell: Extent2d, apart: f64) -> OnNet {
    let size = net.domain();
    let axes = [
        (ParamAxis::U, cell.x_interval(), size.x_interval()),
        (ParamAxis::V, cell.y_interval(), size.y_interval()),
    ];
    let mut kept = [size.x_interval(), size.y_interval()];
    for (slot, (axis, cell, size)) in kept.iter_mut().zip(axes) {
        let hair = 1e-9 * size.length();
        let (lo, hi) = (
            (cell.min() - hair).next_down(),
            (cell.max() + hair).next_up(),
        );
        if (lo < size.min() || hi > size.max()) && may_close(net, axis, apart) {
            return OnNet::Unplaced;
        }
        if hi < size.min() || lo > size.max() {
            return OnNet::Off;
        }
        let Some(part) =
            Extent1d::new(lo.max(size.min()), hi.min(size.max())).filter(|e| e.length() > 0.0)
        else {
            return OnNet::Unplaced;
        };
        *slot = part;
    }
    let [u, v] = kept;
    OnNet::Part(Extent2d::from_intervals(u, v))
}

/// Whether the two ends of `net` along `axis` may be one curve: not where a corner of the one
/// is further than `apart` from the same corner of the other (a clamped end's corners are its
/// first and last control points; an end not clamped is taken to meet).
fn may_close(net: &NurbsSurface<3>, axis: ParamAxis, apart: f64) -> bool {
    let clamped = |axis| {
        let (knots, d) = (net.knots(axis), net.degree(axis));
        let same = |a: Option<&f64>, b: Option<&f64>| a.is_some() && a == b;
        same(knots.first(), knots.get(d))
            && same(
                knots.last(),
                knots.len().checked_sub(d + 1).and_then(|k| knots.get(k)),
            )
    };
    let points = net.points();
    let (m, n) = (
        points.nrows().saturating_sub(1),
        points.ncols().saturating_sub(1),
    );
    let pairs = match axis {
        ParamAxis::U => [[(0, 0), (m, 0)], [(0, n), (m, n)]],
        ParamAxis::V => [[(0, 0), (0, n)], [(m, 0), (m, n)]],
    };
    let far = |pair: [(usize, usize); 2]| {
        let [Some(p), Some(q)] = pair.map(|(i, j)| points.get(i, j).copied()) else {
            return false;
        };
        (Point3::from_array(p) - Point3::from_array(q)).length() > apart
    };
    let open = clamped(ParamAxis::U) && clamped(ParamAxis::V) && pairs.into_iter().any(far);
    !open
}

/// Spring triangle `tri` (its ends and its rails' crossing, which hold it) at vertex `v` on
/// plane `face`, between the rounds along `own`, clear of what else is on the face (t2
/// 1221zzRT): of each of the face's edges but `own` by more than its round's rail reach there
/// (zero for a sharp edge; on a NURBS face of the hull of the edge and its rail, [`rail_hull`]), and of the springs of the set-back corners ([`set_back_at`]) at
/// the face's other vertices. Each spring is held by the hull of all its controls, and a
/// contact is decided exactly ([`hull_gap`], t2 1221zzTZ); clear is by more than the body's
/// accuracy, under which the points themselves are not told apart.
///
/// # Errors
///
/// [`HoleError::SpringClearance`] naming the face, where it is not clear or that is not
/// decided; the other corners' own where their springs have no closed form;
/// [`FillError::Patch`] where `stop` is set or the budget runs out.
#[allow(clippy::too_many_arguments)]
fn clear_on_face(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    own: [EdgeId; 2],
    (face, proved): (FaceId, Option<Vec3>),
    tri: [Point3; 3],
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), FillError> {
    let blocked = HoleError::SpringClearance { face };
    let f = body.face(face).ok_or(blocked)?;
    // on a net, seen along the normal proved along the spring: what is apart so seen is apart
    let n = match (f.surface(), proved) {
        (Surface::Plane(plane), _) => Vec3::from(plane.normal(Point2::new(0.0, 0.0))),
        (_, Some(n)) => n,
        _ => return Err(blocked.into()),
    };
    let apart = body.resolution().approx().mm();
    let clear = |held: &[Point3], reach: f64| match hull_gap(&tri, held, n) {
        Some(gap) if gap > reach + apart => Ok(()),
        _ => Err(blocked),
    };
    let mut others: Vec<VertexId> = Vec::new();
    for u in f.uses() {
        step(1, budget, stop)?;
        let edge = u.edge();
        if own.contains(&edge.id()) {
            continue;
        }
        let [a, b] = edge.ends();
        let (Some(pa), Some(pb)) = (body.vertex(a), body.vertex(b)) else {
            return Err(blocked.into());
        };
        let (pa, pb) = (pa.point(), pb.point());
        if line_away(body, edge.id(), a).is_none() {
            return Err(blocked.into());
        }
        if let (Surface::Nurbs(_), Some(planned)) =
            (f.surface(), crate::corner::planned_of(plan, edge.id()))
        {
            let mut strip = vec![pa, pb];
            let (rail, margin) =
                rail_hull(planned, edge.id(), face, apart, budget, stop)?.ok_or(blocked)?;
            strip.extend(rail);
            step(strip.len(), budget, stop)?;
            clear(&strip, margin)?;
            continue;
        }
        let reach = if crate::corner::planned_of(plan, edge.id()).is_some() {
            let mut most = 0.0_f64;
            for end in [a, b] {
                for (fc, [alpha, beta], _) in
                    rail_lines(body, plan, asks, edge.id(), end).map_err(HoleError::Setback)?
                {
                    if fc == face {
                        let len = (pb - pa).length();
                        most = most.max(alpha.abs()).max((alpha + beta * len).abs());
                    }
                }
            }
            most
        } else {
            0.0
        };
        clear(&[pa, pb], reach)?;
    }
    // a vertex off the two rounds, or at their far ends
    for u in f.uses() {
        for w in u.edge().ends() {
            step(others.len() + 1, budget, stop)?;
            if w != v && !others.contains(&w) {
                others.push(w);
            }
        }
    }
    for w in others {
        let Some(c) = set_back_at(body, plan, asks, opts, w, budget, stop)? else {
            continue;
        };
        // the springs are the same for a round of a Gn section (`smooth`)
        let theirs = crate::setback::hole(body, plan, asks, c, opts, true, budget, stop)?;
        for s in theirs.springs.iter().filter(|s| s.faces.contains(&face)) {
            let mut held = s.controls();
            step(held.len(), budget, stop)?;
            if s.weights()
                .is_some_and(|w| !w.iter().all(|&w| w.is_finite() && w > 0.0))
            {
                return Err(blocked.into());
            }
            // across a sharp edge each half lies on its own face
            if let (SpringForm::Crease { .. }, [from, to]) = (s.form, s.faces)
                && from != to
            {
                held = if from == face {
                    held.into_iter().take(3).collect()
                } else {
                    held.into_iter().skip(2).collect()
                };
            }
            clear(&held, 0.0)?;
        }
    }
    Ok(())
}

/// The convex N x N corner of more than four rounds filled: the pin's n-sided patch
/// ([`hole_fill`]) over one of two holes, chosen for the whole corner from its edges before
/// anything is built ([`crossing_class`]). Where eight rounds are convex and concave in turn,
/// two ridges crossing over four valleys, the crossing class's setback hole past the rails'
/// crossings ([`crossing_hole`], row `PF5994`): eight arcs and eight parabola springs, sixteen sides.
/// Anywhere else the rounds' ribs at the crossings ([`hole`], rows `PF5933`, `PF6121`). Both
/// go straight to the metered tangent fill (the setback fill's graph route needs a
/// certificate axis of one sign the mixed corner has not, `planar_fill/certify.rs`).
///
/// Each arc is one rational quadratic span over `[0, 1]`, exactly the circle's points, and a
/// lifted rib ([`rib`]) its own curve, each beside its round's cylinder read as a cone of
/// slope zero: the patch is then made tangent to it along the whole side (`on_curved`, which
/// takes a side running any way on the cylinder), where the cylinder neighbour holds it along
/// the axis only and leaves the outer joins 0.75 degrees off at r 3 (t2 1220zzLK); each spring
/// beside its face's plane. The patch must be proved G1 along every side, inner and outer;
/// past the crossings also each side's edges within the resolution of its curve, and the patch
/// one-to-one over one axis ([`over_one_axis`]): regular, unfolded and free of self-contact,
/// which G1 alone does not show.
///
/// # Errors
///
/// [`FillError::Hole`] as [`hole`] and [`crossing_hole`]; [`FillError::Patch`] as
/// [`scx_make::n_sided_tangent`]; [`FillError::ConvexNxNNotG1`] where a side is not proved
/// tangent to its round, or the patch's faces to each other, within [`scx_make::G1_ANGLE`];
/// [`FillError::ConvexNxNNotOneToOne`] past the crossings where a side is not bounded within
/// the resolution or the patch is not proved one-to-one over its axis.
pub(crate) fn fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFill, FillError> {
    let past = crossing_class(body, plan, corner);
    let hole = if past {
        crossing_hole(body, plan, asks, corner, opts, budget, stop)?
    } else if on_nets(body, corner) {
        net_hole(body, plan, asks, corner, opts, budget, stop)?
    } else {
        hole(body, plan, asks, corner, opts)?
    };
    let (fill, within) = hole_fill(body, hole, patch_side, budget, stop)?;
    let vertex = corner.vertex();
    // beside a net round the patch is held to its rib's field, which has the other half
    let ball = |s: &HoleSection| matches!(s.form, SectionForm::Ball { .. });
    let most = if fill.hole.sections.iter().any(ball) {
        scx_make::G1_ANGLE - RIB_ANGLE
    } else {
        scx_make::G1_ANGLE
    };
    if !within.is_some_and(|a| a <= most) {
        return Err(FillError::ConvexNxNNotG1 { vertex });
    }
    if past {
        let zone = body.resolution().zone().mm();
        let bounded = fill
            .sides
            .iter()
            .all(|b| matches!(b, SpanBound::Bounded(d) if d.mm() <= zone));
        if !bounded || !over_one_axis(body, &fill, budget, stop)? {
            return Err(FillError::ConvexNxNNotOneToOne { vertex });
        }
    }
    Ok(fill)
}

/// The patch's side along the section `s` and the round beside it: an arc one rational
/// quadratic between the section's own ends, a rib its own curve; beside a net round the
/// neighbour is its ball about the rib's own centre path.
fn patch_side(s: &HoleSection) -> Result<(PatchSide, Neighbour), FillError> {
    let no_ball = || FillError::Hole(HoleError::NoCentre { edge: s.edge });
    match (s.form, &s.curve) {
        (SectionForm::Arc { centre, .. }, Curve::Circle(circle)) => {
            let [p, q] = s.ends;
            let one_span = crate::law_coons::arc_crv(centre, p, q)
                .ok()
                .and_then(|c| to_curve(&c).ok())
                .ok_or_else(no_ball)?;
            Ok((
                PatchSide::new(
                    Curve::Nurbs(Arc::new(one_span)),
                    Extent1d::new(0.0, 1.0).ok_or_else(no_ball)?,
                ),
                Neighbour::Cone {
                    origin: centre,
                    axis: circle.frame().z().as_vec(),
                    radius: p.distance(centre),
                    slope: 0.0,
                },
            ))
        }
        (
            SectionForm::Rib {
                origin,
                axis,
                radius,
            },
            _,
        ) => Ok((
            PatchSide::new(s.curve.clone(), s.over),
            Neighbour::Cone {
                origin,
                axis,
                radius: radius.mm(),
                slope: 0.0,
            },
        )),
        (SectionForm::Ball { centre, .. }, _) => {
            // a ball also where its centre stands still: the patch is proved against the rib's
            // own field, the one [`super::rib_normal`] proves the round against
            Ok((
                PatchSide::new(s.curve.clone(), s.over),
                Neighbour::Ball { centre },
            ))
        }
        _ => Err(FillError::Hole(HoleError::NotCircle { edge: s.edge })),
    }
}

/// Whether `fill`'s patch is proved one-to-one over one axis `d`, the sum of the outward
/// normals of the hole's faces (row `PF5994`): every face's normal proved within a quarter
/// turn of `d` (or every one of `-d`; [`face_way`]), so each face is regular and none folds;
/// and the patch's boundary, seen along `d`, winding once about the vertex with every control
/// point of it (all weights positive) turning one way about it, so that each half side, held
/// by its control polygon, turns one way too (variation diminishing) and the boundary is
/// simple. The boundary read is the patch's own, its faces' outer rows of control points, not
/// the arcs and parabolas it was made to follow within the resolution (t2 1221zzTZ): what the
/// fit moved is counted. A patch whose faces each face one way along `d`, joined along inner
/// sides they share, maps to the plane square to `d` without a fold, once about its boundary:
/// it is one sheet over that plane, with no self-contact.
///
/// Work: one proved normal cone search per face; the boundary's control points, a unit each.
///
/// # Errors
///
/// [`face_way`]'s; [`FillError::Patch`] where `stop` is set or the budget runs out.
fn over_one_axis(
    body: &Brep,
    fill: &CornerFill,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, FillError> {
    let hole = &fill.hole;
    let mut d = Vec3::new(0.0, 0.0, 0.0);
    for s in &hole.springs {
        let Some(n) = crate::fill::spring_outward(body, s.faces[0], s.normals[0]) else {
            return Ok(false);
        };
        d += n;
    }
    let Some(d) = d.normalized().map(scx_num::math::UnitVec3::as_vec) else {
        return Ok(false);
    };
    // every face of the patch within a quarter turn of d, all one way
    let mut way = None;
    for &f in &fill.faces {
        let Some(face) = fill.sheet.face(f) else {
            return Ok(false);
        };
        let Some(uv) = face.uv_box() else {
            return Ok(false);
        };
        let Some(here) = face_way(face.surface(), uv, d, budget, stop)? else {
            return Ok(false);
        };
        if way.is_some_and(|w| w != here) {
            return Ok(false);
        }
        way = Some(here);
    }
    // the boundary's control points seen along d, turning one way once about the vertex
    let v = hole.vertex;
    let zone = body.resolution().zone().mm();
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(false);
    };
    // the patch's own boundary: each face's row at its least v, then its column at its
    // greatest u, the halves of two sides of the hole as the patch was made (`n_sided_tangent`)
    let mut points: Vec<Point3> = Vec::new();
    // each half's first control point's index in `points`
    let mut starts: Vec<usize> = Vec::with_capacity(2 * fill.faces.len());
    // where the half before ends
    let mut last: Option<Point3> = None;
    let mut first: Option<Point3> = None;
    for &f in &fill.faces {
        let Some(Surface::Nurbs(net)) = fill.sheet.face(f).map(scx_brep::Face::surface) else {
            return Ok(false);
        };
        let over = net.domain();
        for (axis, t) in [(ParamAxis::V, over.y_min()), (ParamAxis::U, over.x_max())] {
            let Ok(half) = net.iso(axis, t) else {
                return Ok(false);
            };
            step(half.points().len(), budget, stop)?;
            if half
                .weights()
                .is_some_and(|w| !w.iter().all(|&w| w.is_finite() && w > 0.0))
            {
                return Ok(false);
            }
            let (Some(&from), Some(&to)) = (half.points().first(), half.points().last()) else {
                return Ok(false);
            };
            let (from, to) = (Point3::from_array(from), Point3::from_array(to));
            if last.is_some_and(|p| p.distance(from) > zone) {
                return Ok(false);
            }
            first = first.or(Some(from));
            last = Some(to);
            starts.push(points.len());
            points.extend(
                half.points()
                    .iter()
                    .take(half.points().len().saturating_sub(1))
                    .map(|&x| Point3::from_array(x)),
            );
        }
    }
    if !matches!((first, last), (Some(a), Some(b)) if a.distance(b) <= zone) {
        return Ok(false);
    }
    let flat = |p: Point3| {
        let r = p - at;
        r - d * r.dot(d)
    };
    let mut turn = 0.0_f64;
    let mut sign = 0.0_f64;
    let n = points.len();
    let mut steps = Vec::with_capacity(n);
    for k in 0..n {
        let (Some(&p), Some(&q)) = (points.get(k), points.get((k + 1) % n)) else {
            return Ok(false);
        };
        let (a, b) = (flat(p), flat(q));
        let step = scx_num::fmath::atan2(a.cross(b).dot(d), a.dot(b));
        if step.abs().partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
            || (sign != 0.0 && step.signum() != sign)
        {
            return Ok(false);
        }
        sign = step.signum();
        turn += step;
        steps.push(step);
    }
    // each half's polygon within less than a half turn, so a line through the vertex meets it
    // (and the side) at most once
    for (k, &from) in starts.iter().enumerate() {
        let to = starts.get(k + 1).copied().unwrap_or(n);
        let span: f64 = steps
            .get(from..to)
            .map_or(f64::INFINITY, |s| s.iter().sum());
        if span.abs().partial_cmp(&core::f64::consts::PI) != Some(core::cmp::Ordering::Less) {
            return Ok(false);
        }
    }
    // the steps sum to a whole number of turns, up to their rounding
    Ok((turn / core::f64::consts::TAU).round().abs() == 1.0)
}

/// Which way `surface` over `uv` faces about `d`: `Some(true)` where every normal is proved
/// within a quarter turn of `d`, `Some(false)` where every one is proved within one of `-d`,
/// `None` where neither is proved.
///
/// # Errors
///
/// [`FillError::Patch`] with [`PatchError::Stopped`] where `stop` is set, with
/// [`PatchError::Exhausted`] where the budget runs out, and with the certificate's
/// own error else.
fn face_way(
    surface: &Surface,
    uv: Extent2d,
    d: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, FillError> {
    surface
        .normal_side_over(uv, d, budget, stop)
        .map_err(|e| FillError::Patch(e.into()))
}

#[cfg(test)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EdgeShape};
    use scx_num::frame::Frame;
    use scx_num::math::Affine;
    use scx_nurbs::Approach;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};
    use scx_testkit::relations::{self as rel, Map};

    use super::*;
    use crate::Size;

    /// A cone search that is stopped or runs out of budget says which, so a caller that
    /// cancelled, or can give more, is told (t2 1221zzTZ: both were a defect).
    #[test]
    fn a_stop_and_a_spent_budget_keep_their_kinds() {
        let plane = Surface::Plane(scx_surface::Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let d = Vec3::new(0.0, 0.0, 1.0);
        let stop = Stop::new();
        let e = face_way(&plane, uv, d, &mut Budget::new(0), &stop).unwrap_err();
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted);
        stop.set();
        let e = face_way(&plane, uv, d, &mut Budget::unlimited(), &stop).unwrap_err();
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Cancelled);
    }

    /// The radius of every round.
    const R: f64 = 3.0;

    fn prism(pts: &[[f64; 2]], z: [f64; 2]) -> Brep {
        let doc = Document::default();
        let at = |i: usize| Point2::new(pts[i % pts.len()][0], pts[i % pts.len()][1]);
        let segs = (0..pts.len())
            .map(|i| Segment::line(at(i), at(i + 1)))
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let [lo, hi] = z.map(Length::from_mm);
        made::extrude(&region, &Frame::WORLD, Span::new(lo, hi), &doc)
            .unwrap()
            .body
    }

    /// A corner of six rounds: its body, plan, asks and the corner.
    struct Six<'a> {
        body: &'a Brep,
        plan: &'a Plan,
        asks: &'a [BlendAsk],
        corner: &'a Corner,
    }

    impl Six<'_> {
        fn hole(&self) -> SetbackHole {
            let opts = BlendOptions::default();
            hole(self.body, self.plan, self.asks, self.corner, &opts).unwrap()
        }
    }

    /// `f` of the six rounds' corner at `v` of `body`.
    fn on_corner<T>(body: &Brep, v: VertexId, f: impl FnOnce(&Six<'_>) -> T) -> T {
        let edges: Vec<EdgeId> = body
            .edges()
            .filter(|e| e.ends().contains(&v) && !matches!(e.shape(), EdgeShape::Collapsed))
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(edges.len(), 6);
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(R)),
            section: Section::Circle,
        }];
        let plan = crate::plan::plan(
            body,
            &asks,
            Length::from_mm(1e-7),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let corner = plan
            .corners()
            .iter()
            .find(|c| c.blended().len() == 6)
            .unwrap();
        f(&Six {
            body,
            plan: &plan,
            asks: &asks,
            corner,
        })
    }

    /// The untapered tower on its L of wings (`tests/six_edge_vertex.rs`), its vertex
    /// `V = (5, 5, 10)` put `off` its edges' lines as a tolerant one, then moved by `map`, and
    /// `f` of the plan and the hole of its six rounds' corner there.
    fn on_hole<T>(map: &Map, off: Vec3, f: impl FnOnce(&Six<'_>) -> T) -> T {
        on_moved(&[map.affine], off, f)
    }

    /// [`on_hole`] with the body moved by `steps` one after another.
    fn on_moved<T>(steps: &[Affine], off: Vec3, f: impl FnOnce(&Six<'_>) -> T) -> T {
        let ell = [
            [-5.0, -5.0],
            [15.0, -5.0],
            [15.0, 5.0],
            [5.0, 5.0],
            [5.0, 15.0],
            [-5.0, 15.0],
        ];
        let square = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
        let doc = Document::default();
        let body = boolean(
            &prism(&ell, [0.0, 10.0]),
            &prism(&square, [10.0, 20.0]),
            BooleanOp::Union,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let at = Point3::new(5.0, 5.0, 10.0);
        let v = body
            .vertices()
            .find(|v| v.point().distance(at) < 1e-9)
            .unwrap()
            .id();
        let mut draft = body.edit();
        let record = draft.vertex_mut(v).unwrap();
        record.point = at + off;
        if off.length() > 0.0 {
            record.accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(4.0 * off.length())).unwrap(),
                basis: Basis::Measured,
            }));
        }
        let mut body = draft.finish(&doc).unwrap().0;
        for &affine in steps {
            let map = Map {
                name: "step",
                affine,
                scale: 1.0,
            };
            body = rel::moved(&body, &map).unwrap();
        }
        on_corner(&body, v, f)
    }

    /// The untapered tower on its L of wings as one polyhedron, the tower's two walls at `V`
    /// leaning in by `k` a unit of height.
    fn leaning(k: f64) -> Brep {
        let (c, d) = (5.0 - 10.0 * k, -5.0);
        let pts = [
            // the L's foot, then its top, then the two points where the tower's far walls start
            [d, d, 0.0],
            [15.0, d, 0.0],
            [15.0, 5.0, 0.0],
            [5.0, 5.0, 0.0],
            [5.0, 15.0, 0.0],
            [d, 15.0, 0.0],
            [15.0, d, 10.0],
            [15.0, 5.0, 10.0],
            [5.0, 5.0, 10.0],
            [5.0, 15.0, 10.0],
            [d, 15.0, 10.0],
            [5.0, d, 10.0],
            [d, 5.0, 10.0],
            // the tower's top
            [d, d, 20.0],
            [c, d, 20.0],
            [c, c, 20.0],
            [d, c, 20.0],
        ]
        .map(|[x, y, z]| Point3::new(x, y, z));
        let rings: [&[usize]; 12] = [
            &[5, 4, 3, 2, 1, 0],
            &[0, 1, 6, 11, 14, 13],
            &[1, 2, 7, 6],
            &[2, 3, 8, 7],
            &[3, 4, 9, 8],
            &[4, 5, 10, 9],
            &[5, 0, 13, 16, 12, 10],
            &[11, 6, 7, 8],
            &[8, 9, 10, 12],
            &[11, 8, 15, 14],
            &[8, 12, 16, 15],
            &[13, 14, 15, 16],
        ];
        let doc = Document::default();
        scx_make::polyhedron(&pts, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// `f` of `body`'s corner at `V`.
    fn at_v<T>(body: &Brep, f: impl FnOnce(&Six<'_>) -> T) -> T {
        let at = Point3::new(5.0, 5.0, 10.0);
        let v = body.vertices().find(|v| v.point().distance(at) < 1e-9);
        on_corner(body, v.unwrap().id(), f)
    }

    /// The feet `s` was made on, as if its rails met their partners' exactly.
    fn feet(hole: &SetbackHole, k: usize) -> [RibFoot; 2] {
        let (n, s) = (hole.sections.len(), &hole.sections[k]);
        [(0, (k + n - 1) % n), (1, (k + 1) % n)].map(|(i, j)| RibFoot {
            at: s.ends[i],
            gap: 0.0,
            face: s.faces[i],
            partner: hole.sections[j].along,
        })
    }

    /// `s`'s curve, the patch's side made of it and its own ends are one pair of points.
    fn one_pair_of_ends(s: &HoleSection, eps: f64) {
        let (side, _) = patch_side(s).unwrap();
        for (c, over) in [(&s.curve, s.over), (&side.curve, side.interval)] {
            for (t, end) in [(over.min(), s.ends[0]), (over.max(), s.ends[1])] {
                let d = c.point(t).distance(end);
                assert!(d <= eps, "{d} off its end: {s:?}");
            }
        }
    }

    /// Row `PF6121`: untapered, every rib is the round's section as the setback hole makes it
    /// (the arc of its ball, a circle), as before the row: along the axes, turned off them once
    /// and up to eight times, and out at 1e3 and 1e6, where the crossings read a lift of
    /// their rounding. A lifted rib is [`SectionForm::Rib`], on a degree 5 curve.
    #[test]
    fn untapered_no_rib_is_lifted_by_a_rounding() {
        let mut maps = vec![Map::IDENTITY, rel::mirrored()];
        for out in [0.0, 1e3, 1e6] {
            let away = Affine::translation(Vec3::new(out, -out, out));
            let (turn, mut affine) = (rel::turned().affine, away);
            for _ in 0..8 {
                affine = turn * affine;
                maps.push(Map {
                    name: "turned",
                    affine,
                    scale: 1.0,
                });
            }
        }
        for map in &maps {
            on_hole(map, Vec3::ZERO, |six| {
                let hole = six.hole();
                assert_eq!(hole.sections.len(), 6);
                for s in &hole.sections {
                    assert!(
                        matches!(s.form, SectionForm::Arc { .. })
                            && matches!(s.curve, Curve::Circle(_)),
                        "{:?}: {s:?}",
                        map.affine
                    );
                }
            });
        }
    }

    /// The same body moved one motion at a time, each rounding every coordinate.
    #[test]
    fn untapered_no_rib_is_lifted_after_eight_motions() {
        for out in [0.0, 1e3, 1e6] {
            let step =
                Affine::translation(Vec3::new(out, -out, out) * 0.125) * rel::turned().affine;
            let steps = [step; 8];
            on_moved(&steps, Vec3::ZERO, |six| {
                for s in &six.hole().sections {
                    assert!(matches!(s.form, SectionForm::Arc { .. }), "{out}: {s:?}");
                }
            });
        }
    }

    /// What leaving a lift out may move (t2 1222eQ): the place, with the crossing's own gap and
    /// the ends' moves onto the cylinder taken off first; the direction, on a short arc; never
    /// on a bound that is no number. No lift leaves nothing out.
    #[test]
    fn a_lift_is_left_out_only_on_a_bound() {
        let (tol, none) = (5e-6, [(0.0, 0.0); 2]);
        let up = |h: f64| [0.0, 0.0, h, h];
        assert!(unlifted(&up(0.49 * tol), 4.0, none, tol));
        assert!(unlifted(&up(-0.49 * tol), 4.0, none, tol));
        assert!(!unlifted(&up(0.51 * tol), 4.0, none, tol));
        assert!(!unlifted(&up(-0.51 * tol), 4.0, none, tol));
        // the whole crossing's gap is shared by its two ribs, a rib's own move is not
        for (gap, off, left_out) in [
            (0.5 * tol, 0.0, true),
            (0.7 * tol, 0.0, false),
            (0.0, 0.3 * tol, true),
            (0.0, 0.4 * tol, false),
            (f64::NAN, 0.0, false),
        ] {
            for ends in [[(gap, off), (0.0, 0.0)], [(0.0, 0.0), (gap, off)]] {
                assert_eq!(unlifted(&up(0.2 * tol), 4.0, ends, tol), left_out);
            }
        }
        // 1e-6 of lift over a chord of 1e-3 turns the tangent by up to 3e-3
        assert!(!unlifted(&up(1e-6), 1e-3, none, tol));
        assert!(unlifted(&up(1e-6), 2e-3, none, tol));
        assert!(!unlifted(&up(f64::NAN), 4.0, none, tol));
        assert!(unlifted(&[0.0; 4], 0.0, [(tol, tol); 2], tol));
    }

    /// The bound does not grow with the distance from the origin (t2 1222eQ's control): a
    /// quarter arc whose ends are 2e-5 mm apart along the axis is lifted at the origin and
    /// 1e9 mm out along `x`, where that rise is stored unchanged; one of 1e-6 is left out at both, its
    /// second end then the arc's own.
    #[test]
    fn a_real_rise_is_kept_far_from_the_origin() {
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let made = on_hole(&Map::IDENTITY, Vec3::ZERO, |six| six.hole().sections);
        let (edge, faces) = (made[0].edge, made[0].faces);
        for out in [0.0, 1e9] {
            let o = Point3::new(out, 0.0, 0.0);
            let cyl = Cylinder::new(
                Frame::new(o, z, x).unwrap(),
                Length::from_mm(R),
                scx_num::frame::Sense::Forward,
            )
            .unwrap();
            for (rise, lifted) in [(2e-5, true), (-2e-5, true), (1e-6, false)] {
                let y = Vec3::new(0.0, 1.0, 0.0);
                // each end's partner runs along the arc's tangent there
                let foot = |at, partner, face| RibFoot {
                    at,
                    gap: 0.0,
                    face,
                    partner,
                };
                let to = o + y * R + z * rise;
                let feet = [foot(o + x * R, y, faces[0]), foot(to, x, faces[1])];
                let s = rib_on(&cyl, edge, z, &feet, 5e-6).unwrap();
                assert_eq!(
                    matches!(s.form, SectionForm::Rib { .. }),
                    lifted,
                    "{out} {rise}: {s:?}"
                );
                assert_eq!(s.ends[1].z, if lifted { rise } else { 0.0 });
                one_pair_of_ends(&s, 4.0 * f64::EPSILON * (out + 10.0));
            }
        }
    }

    /// The hole's ends against the patch made in it: untapered, turned once and out at 1e3;
    /// and with the tower's walls leaning by 8e-7, where the lifts (at most `2.42 k`, as the
    /// test below) are left out, and by 1e-5, where they are not. Each section, the patch's side
    /// along it and its ends are one pair of points; it meets the next within the
    /// approximation tolerance; and the made patch's edges run between the same ends within
    /// the zone.
    #[test]
    fn a_section_its_side_and_the_patch_share_their_ends() {
        let away = Affine::translation(Vec3::new(1e3, -1e3, 1e3));
        let turned = Map {
            name: "turned",
            affine: rel::turned().affine * away,
            scale: 1.0,
        };
        let look = |six: &Six<'_>, lifted: bool| {
            let hole = six.hole();
            let res = six.body.resolution();
            let far = hole.sections[0].ends[0].distance(Point3::new(0.0, 0.0, 0.0));
            let eps = 16.0 * f64::EPSILON * (far + 10.0);
            assert_eq!(
                hole.sections
                    .iter()
                    .any(|s| matches!(s.form, SectionForm::Rib { .. })),
                lifted
            );
            let n = hole.sections.len();
            for (k, s) in hole.sections.iter().enumerate() {
                one_pair_of_ends(s, eps);
                let next = &hole.sections[(k + 1) % n];
                assert!(s.ends[1].distance(next.ends[0]) <= res.approx().mm());
                assert_eq!(hole.springs[k].ends, [s.ends[1]; 2]);
            }
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let opts = BlendOptions::default();
            let made = fill(
                six.body,
                six.plan,
                six.asks,
                six.corner,
                &opts,
                &mut budget,
                &stop,
            )
            .unwrap();
            for (k, s) in made.hole.sections.iter().enumerate() {
                let ends: Vec<Point3> = made.rims[2 * k]
                    .iter()
                    .flat_map(|e| made.sheet.edge(*e).unwrap().ends())
                    .map(|v| made.sheet.vertex(v).unwrap().point())
                    .collect();
                for end in s.ends {
                    let d = ends
                        .iter()
                        .fold(f64::INFINITY, |m, p| m.min(p.distance(end)));
                    assert!(d <= res.zone().mm(), "{d} off the patch: {s:?}");
                }
            }
        };
        on_hole(&Map::IDENTITY, Vec3::ZERO, |six| look(six, false));
        on_hole(&turned, Vec3::ZERO, |six| look(six, false));
        for (k, lifted) in [(8e-7, false), (-8e-7, false), (1e-5, true), (-1e-5, true)] {
            at_v(&leaning(k), |six| look(six, lifted));
        }
    }

    /// Either side of the bound the rounded body is a sound solid of the same faces and, the
    /// rounds adding what they take but for the lean, of the sharp body's volume.
    #[test]
    fn either_side_of_the_bound_the_body_is_sound() {
        for k in [8e-7, -1e-5] {
            let body = leaning(k);
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&doc);
            let asks = at_v(&body, |six| six.asks.to_vec());
            let out = crate::blend(&body, &asks, cx).unwrap().done.body;
            assert_eq!(out.faces().count(), body.faces().count() + 12);
            let report = scx_check::check(&out, cx, scx_check::Scope::Full).unwrap();
            assert_eq!(report.class, scx_check::Class::Solid, "{report:?}");
            assert!(report.list.is_empty(), "{:?}", report.list);
            assert!(report.undecided.is_empty(), "{:?}", report.undecided);
        }
    }

    /// The rounds stand on their edges' lines, not on the vertex: with it 1e-6 mm off every
    /// one of them, each rib has the same ends and stays on its round's cylinder (of the exact
    /// vertex's section).
    #[test]
    fn a_tolerant_vertex_moves_no_rib() {
        let exact = on_hole(&Map::IDENTITY, Vec3::ZERO, |six| six.hole().sections);
        on_hole(&Map::IDENTITY, Vec3::new(1e-6, -1e-6, 1e-6), |six| {
            let hole = six.hole();
            assert_eq!(hole.sections.len(), exact.len());
            for s in &hole.sections {
                let was = exact.iter().find(|x| x.edge == s.edge).unwrap();
                let SectionForm::Arc { centre, .. } = was.form else {
                    panic!("{was:?}");
                };
                for (face, end) in s.faces.iter().zip(s.ends) {
                    let k = was.faces.iter().position(|f| f == face).unwrap();
                    assert!(was.ends[k].distance(end) < 1e-12, "{s:?} was {was:?}");
                }
                for i in 0..=32 {
                    let t = s.over.min() + s.over.length() * f64::from(i) / 32.0;
                    let d = s.curve.point(t) - centre;
                    let out = (d - s.along * d.dot(s.along)).length();
                    assert!((out - R).abs() < 1e-12, "{out}: {s:?}");
                }
            }
        });
    }

    /// Row `PF6121`: one law: the arc is the rib of no lift, and as the draft goes to zero the
    /// lifted rib goes to it, position and derivative by the same parameter (each made with
    /// nothing allowed to be left out). Each untapered
    /// rib's far end is moved `e` along its axis and its partners tipped `e` toward it, either
    /// way: the lift's coefficients `[0, m0 / 3, dz - m1 / 3, dz]` are at most
    /// `e (1 + sqrt 2 r / 3)` (a quarter arc's end derivative is `sqrt 2 r`), `2.42 e` at `r = 3`,
    /// which bounds the move, and three times twice that its derivative's.
    #[test]
    fn the_lifted_rib_goes_to_the_arc_with_its_lift() {
        // the rounding of points of coordinates to 20
        let eps = 64.0 * f64::EPSILON * 20.0;
        on_hole(&Map::IDENTITY, Vec3::ZERO, |six| {
            let hole = six.hole();
            for (k, s) in hole.sections.iter().enumerate() {
                let exact = feet(&hole, k);
                let made =
                    |feet: &[RibFoot; 2], tol| rib(six.plan, s.edge, s.along, feet, tol).unwrap();
                assert_eq!(made(&exact, six.body.resolution().approx().mm()), *s);
                let SectionForm::Arc { centre, .. } = s.form else {
                    panic!("{s:?}");
                };
                let [from, to] = s.ends;
                let arc = crate::law_coons::arc_crv(centre, from, to).unwrap();
                let flat = Curve::Nurbs(Arc::new(to_curve(&arc).unwrap()));
                // the largest gap between points, and between derivatives
                let gaps = |c: &Curve| {
                    (0..=32).fold([0.0_f64; 2], |[p, d], i| {
                        let t = f64::from(i) / 32.0;
                        let side = if i == 32 {
                            Approach::Below
                        } else {
                            Approach::Above
                        };
                        let [a, b] = [c, &flat].map(|c| c.jet::<1>(t, side));
                        [
                            p.max(c.point(t).distance(flat.point(t))),
                            d.max((a.d[0] - b.d[0]).length()),
                        ]
                    })
                };
                let raised = lifted(&arc.seg[0], |_, _| Some(Vec3::ZERO)).unwrap();
                let [p, d] = gaps(&Curve::Nurbs(Arc::new(to_curve(&raised).unwrap())));
                assert!(p <= eps && d <= 10.0 * eps, "raised: {p} {d}");
                for e in [1e-3_f64, 1e-6, 1e-9, 1e-11]
                    .into_iter()
                    .flat_map(|e| [e, -e])
                {
                    let unit = 1.0 / (1.0 + e * e).sqrt();
                    let mut feet = exact.map(|f| RibFoot {
                        partner: (f.partner + s.along * e) * unit,
                        ..f
                    });
                    feet[1].at = to + s.along * e;
                    let rib = made(&feet, 0.0);
                    assert!(matches!(rib.form, SectionForm::Rib { .. }));
                    let [p, d] = gaps(&rib.curve);
                    let bound = 2.5 * e.abs();
                    assert!(p <= bound + eps, "{e}: {p}");
                    assert!(d <= 6.0 * bound + 10.0 * eps, "{e}: {d}");
                }
            }
        });
    }

    /// The centre of a rib that is its section's arc.
    fn today_centre(s: &HoleSection) -> Point3 {
        match s.form {
            SectionForm::Arc { centre, .. } => centre,
            _ => panic!("{:?}", s.form),
        }
    }

    /// Row `PF6552`: on a round whose centre runs along a line, [`net_rib`] is [`rib_on`]'s curve,
    /// control point for control point and weight for weight, not only the same shape; its ball's
    /// centre is the lift alone, on the axis. Either way along the axis, the partners' rails
    /// leaning along it unevenly, at any speed. With them square to it both are the section's
    /// arc: today's a circle, the net's that circle's one rational quadratic.
    #[test]
    fn a_net_rib_on_a_straight_path_is_the_cylinders_control_point_for_control_point() {
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(2.0, 1.0, 2.0) / 3.0,
            Vec3::new(1.0, -2.0, 0.0),
        )
        .unwrap();
        let (o, x, z) = (frame.origin(), frame.x().as_vec(), frame.z().as_vec());
        let y = z.cross(x);
        let radius = Length::from_mm(R);
        let cyl = Cylinder::new(frame, radius, scx_num::frame::Sense::Forward).unwrap();
        let (edge, faces) = (
            EdgeId::from_raw(0),
            [FaceId::from_raw(0), FaceId::from_raw(1)],
        );
        // each end's angle, height, and its partner's rail across the round and along the axis
        let leaning = [(0.3, 0.7, 1.0, 0.4), (1.7, 1.6, -2.5, 0.9)];
        let square = [(0.3, 0.7, 1.0, 0.0), (1.7, 0.7, -2.5, 0.0)];
        for (spots, degree) in [(leaning, 5), (square, 2)] {
            for path in [z, -z] {
                let feet = [0, 1].map(|i| {
                    let (t, h, across, up): (f64, f64, f64, f64) = spots[i];
                    let (sin, cos) = scx_num::fmath::sin_cos(t);
                    let centre = o + z * h;
                    let at = centre + (x * cos + y * sin) * R;
                    let partner = (y * cos - x * sin) * across + z * up;
                    let own = general::RailAt {
                        edge,
                        radius,
                        centre,
                        path,
                        rail: path,
                        station: h,
                    };
                    let face = faces[i];
                    let net = NetFoot {
                        at,
                        face,
                        own,
                        partner,
                    };
                    let today = RibFoot {
                        at,
                        gap: 0.0,
                        face,
                        partner: partner / partner.length(),
                    };
                    (net, today)
                });
                let net = net_rib(edge, &feet.map(|f| f.0), 1e-7).unwrap();
                let today = rib_on(&cyl, edge, path, &feet.map(|f| f.1), 1e-7).unwrap();
                let Curve::Nurbs(a) = &net.curve else {
                    panic!("{:?}", net.curve);
                };
                let (points, weights) = match &today.curve {
                    Curve::Nurbs(b) => {
                        assert_eq!(a.knots(), b.knots());
                        (b.points().to_vec(), b.weights().unwrap().to_vec())
                    }
                    Curve::Circle(_) => {
                        let ([(t0, h, ..), (t1, ..)], c) = (spots, today_centre(&today));
                        assert!(c.distance(o + z * h) <= 1e-13);
                        let (mid, cos) = (0.5 * (t0 + t1), scx_num::fmath::cos(0.5 * (t1 - t0)));
                        let on = |t: f64, r: f64| {
                            let (sin, cos) = scx_num::fmath::sin_cos(t);
                            (c + (x * cos + y * sin) * r).to_array()
                        };
                        let points = vec![on(t0, R), on(mid, R / cos), on(t1, R)];
                        (points, vec![1.0, cos, 1.0])
                    }
                    other => panic!("{other:?}"),
                };
                assert_eq!(points.len(), degree + 1);
                assert_eq!(a.points().len(), degree + 1);
                for (p, q) in a.points().iter().zip(&points) {
                    let d = Point3::from_array(*p).distance(Point3::from_array(*q));
                    assert!(d <= 1e-13, "{p:?} {q:?}: {d}");
                }
                for (p, q) in a.weights().unwrap().iter().zip(&weights) {
                    assert!((p - q).abs() <= 1e-15, "{p} {q}");
                }
                let SectionForm::Ball { centre, .. } = net.form else {
                    panic!("{:?}", net.form);
                };
                for c in centre {
                    assert!((c - o).cross(z).length() <= 1e-13, "{c:?}");
                }
            }
        }
    }
}
