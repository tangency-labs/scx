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

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::{Neighbour, PatchSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::ExactRound;
use scx_surface::{Surface, pcurve_of};

use super::algebra::{self, Crv, MixedStep};
use super::concave_nxn::{FIELD_PIECES, FieldFit, FillBlend, crossing, pin_fill};
use super::round::{round_patch, to_curve, u_of};
use super::tangent_sides::tangent_to_sides;
use super::three_two::{oriented, rib_on_patch};
use super::{MixedError, Solved, run_faces, trim_to};
use crate::corner::{
    At, BlendOptions, CornerError, CornerFace, EdgeSetback, SidesFrom, ends_at, face_at, line_away,
    setbacks,
};
use crate::fill::{CornerFill, FillError};
use crate::law_hole::{hole_fill, point_spring};
use crate::setback::{HoleError, HoleSection, SectionForm, SetbackHole, loop_order, section};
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
        let edge = face_at(all, x)?.edge;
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
    let face = Surface::Nurbs(Arc::new(tangent_to_sides(&srf, &on).map_err(patch)?));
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
        let (s, edge) = (f.surface.clone(), f.edge);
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
/// (row `PF5933`, [`crate::corner::mixed_convex_nxn`]), as the pin's regular topology makes it
/// (`make_convex_nxn_corner_topology` without a setback): on each face the rails of the two
/// rounds beside it cross (its `RailXRail` vertex), and each round ends on its cross-section
/// rib between its two crossings. Where both crossings of every round lie at one distance
/// along its edge, that rib is the round's section there, the arc of its ball, and the corner
/// is the setback hole of every round set back to its least ([`crate::corner::setbacks`]),
/// each spring a point ([`SpringForm::Point`]): the hole the fill machinery of the vertex
/// blend (row `BL14d`) takes. The pin's rib between crossings at different distances (drafted
/// faces) is no section; that hole is refused ([`HoleError::RibOffSection`]).
///
/// Work: the corner's closed-form setbacks; one arc per round.
///
/// # Errors
///
/// [`HoleError::Setback`] as [`crate::corner::setbacks`]; [`HoleError::NoLoop`] where the
/// faces close in no one loop; [`HoleError::RibOffSection`] as above;
/// [`HoleError::NoCentre`] for a section with no ball.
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
    let at = body.vertex(v).ok_or(bad_loop)?.point();
    let mut sets: Vec<(EdgeSetback, Vec3)> = Vec::with_capacity(corner.blended().len());
    for s in setbacks(body, plan, asks, corner, opts)? {
        let (a, _) = line_away(body, s.edge, v).ok_or(HoleError::NoCentre { edge: s.edge })?;
        // each rail is a line along the edge: its end at the least, where it meets the rail
        // beside it on one of its faces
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
        let (sj, _) = *sets.get(j).ok_or(bad_loop)?;
        let (p_prev, p) = (end_on(&si, prev_face)?, end_on(&sj, next_face)?);
        let mine = end_on(&si, next_face)?;
        // both rounds' rails end at their crossing on the face: the pin's RailXRail vertex
        if mine.distance(p) > tol || mine.distance(p).is_nan() {
            return Err(HoleError::RibOffSection { edge: si.edge });
        }
        let foot = at + ai * si.chosen.mm();
        out.sections.push(section(
            si.edge,
            ai,
            foot,
            [p_prev, mine],
            [prev_face, next_face],
        )?);
        out.springs
            .push(point_spring(next_face, [si.edge, sj.edge], mine)?);
        out.setbacks.push(si);
    }
    Ok(out)
}

/// The convex N x N corner of more than four rounds filled ([`hole`]): the pin's n-sided
/// patch over the rounds' sections ([`hole_fill`]), proved G1 along every side. Each section
/// is its arc as one rational quadratic span over `[0, 1]`, exactly the circle's points, beside
/// its round's cylinder read as a cone of slope zero (the arc's centre, the circle's axis, the
/// radius from the centre to the arc's start): the patch is then made tangent to it along the
/// whole arc (`on_curved`), where the cylinder neighbour holds it along the axis only and
/// leaves the outer joins 0.75 degrees off at r 3 (t2 1220zzLK).
///
/// # Errors
///
/// [`FillError::Hole`] as [`hole`]; [`FillError::Patch`] as [`scx_make::n_sided_tangent`];
/// [`FillError::ConvexNxNNotG1`] where a side is not proved tangent to its round, or the
/// patch's faces to each other, within [`scx_make::G1_ANGLE`].
pub(crate) fn fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFill, FillError> {
    let hole = hole(body, plan, asks, corner, opts)?;
    let side = |s: &HoleSection| {
        let no_ball = || FillError::Hole(HoleError::NoCentre { edge: s.edge });
        let (SectionForm::Arc { centre, .. }, Curve::Circle(circle)) = (s.form, &s.curve) else {
            return Err(FillError::Hole(HoleError::NotCircle { edge: s.edge }));
        };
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
    };
    let (fill, g1) = hole_fill(body, hole, side, budget, stop)?;
    if !g1 {
        return Err(FillError::ConvexNxNNotG1 {
            vertex: corner.vertex(),
        });
    }
    Ok(fill)
}
