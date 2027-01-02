// Written for solidcorex. Apache-2.0.
//! The concave N x N corner (rows `PT67g'b1` and `PT67g'b2`): three rounds of both
//! convexities at a vertex `V` with every edge rounded
//! ([`CornerRoute::ConcaveNxN`](crate::corner::CornerRoute::ConcaveNxN)), the pin's
//! `FilletCornerKind::ConcaveNByN` (`blend::fillet_corner::topology::concave_nxn`).
//!
//! **The roles.** Each two rounds share a face. Two rounds `A` and `B` bend alike and
//! share `T`, which turns past a half turn at `V` between them (the pin's
//! `find_concave_edgeuses`, the reflex face corner); the third round `K` bends the other way
//! and meets `A` on face `F_A` and `B` on face `F_B`. Other bends are refused
//! ([`ConcaveNxNStep::Roles`]). On `T` the rails run past `V` and may cross there, but the
//! corner does not use that crossing.
//!
//! **The vertices (the pin's topology).** `fa` is where `A`'s and `K`'s rails cross on
//! `F_A` (the pin's `RailXRail` vertex), `fb` the same for `B` and `K` on `F_B`. On `T`
//! the rails do not cross, so each of `A` and `B` ends at its own section: `ta` is the
//! point of `A`'s rail on `T` on `A`'s section through `fa` (the pin's `Mate` vertex), `tb`
//! the same for `B` through `fb`, the other contact of the ball's section (the pin's
//! `calc_mate_geom`): on a cylinder round the plane square to its axis, on a torus round
//! its meridian (row `PF1664`), on a net round (row `PF1717`: a round of a cone, a torus or
//! a sphere cut along a curve the round is not analytic about, its rails NURBS curves) its
//! section at the same spine parameter, its rails being by that parameter ([`net_mate`]).
//! Where a rail is NURBS the crossing is found by [`Curve::meetings`] over both runs.
//! Other rounds are refused ([`ConcaveNxNStep::Mate`]).
//!
//! **A curved `T` (row `PF1664`).** Where `T` is curved the pin builds the side in the
//! face's parameters and lifts it by a fit. Here `T` is a surface of revolution (a cylinder,
//! cone, sphere or torus) and the side is built in a local chart of it ([`TurnChart`]: one
//! exact rational patch, the revolve of its meridian's, an isometry at the window's middle)
//! by the same interpolant, and composed with the patch exactly, so it lies on `T`; its field
//! is the patch's partials along it. Only the corner face's interior differs from the pin's.
//! A NURBS `T` (row `PF1987`) is charted by its own parameters, as the pin interpolates the
//! side in the face's `(u, v)` ([`OwnChart`]), and the side is composed with its Bezier
//! patches exactly. A procedural `T` (row `PF2045`) is charted the same way through its
//! definition's NURBS image over a window about the corner ([`OwnChart::procedural`]): exact
//! where the definition has one; for a drafted wall, a sweep, an in-volume surface and an
//! offset, the kind's own certified fit over the window within [`T_FIT_AIM`] of the corner's
//! size, with the definition's breaks, joints and kinks in the window its own (a fit stopping
//! past the aim is refused, [`ConcaveNxNStep::TFit`]).
//!
//! **The sides.** The corner face has four sides: a curve on `K` from `fb` to `fa`, `A`'s
//! section from `fa` to `ta`, the conic from `ta` to `tb` on `T` (the pin's
//! `RailRailInterpolation` edge, a contact on `T` here) and `B`'s section from `tb` to
//! `fb`. Each round is written as one exact rational Bezier patch ([`super::round`]) and its
//! side is the image of a polynomial curve in its parameters: on a cylinder the line of its
//! section; on `K`'s torus, whose ends sit at different angles about its axis, a cubic in
//! u over linear v, leaving each end in the one direction where its twist agrees with the
//! neighbour's (`slope`: the two rounds' second fundamental forms must agree on the two
//! sides' directions, which for rounds of opposite bend meeting at an angle is not `K`'s
//! section). A net round's patch is its own net over the knot spans holding the side
//! ([`net_patch`]), its side the `u` line of the section and the side's pcurve that line
//! (row `PF1717`). The pin cuts its B-spline round by a plane through the ends there
//! (`create_uv_curve`); both are curves on the round between the same two points. On `T`
//! the side is the pin's (`calc_rail_rail_interpolation`, on a plane
//! `interpolate_endpts_and_tangents` in 3D; [`crate::open_end::interpolant`], one
//! implementation with the open end's): from `tb` leaving along `B`'s rail to `ta` arriving
//! along `A`'s, the conic whose middle control point is where the rails' tangent lines meet
//! (the circular arc where that point is as far from both ends, else the parabola), the
//! cubic Hermite where they meet behind an end, the line where both rails run along the
//! chord (row `PF1288`). Its transversal field is `T`'s normal crossed with the numerator of
//! its derivative, square to the side for the rational arc too. Where the corner vertex
//! lies on the side's convex side (the pin's `test_rail_rail_interpolation_curve`; the
//! `box_diff_cyl` rows lie on the concave side, a `K` much larger than `A` and `B` on the
//! convex side) the side is WR-300's cubic replacement ([`wr300_cubic`], the pin's
//! `create_cubic_rail_rail_interpolant` built as the cubic it names: docs/12
//! `wr300-cubic-degree-two`), two cubic pieces from `tb` to `ta` tangent to the rails and
//! pulled toward their crossing.
//!
//! **The face (`PT67g'b2`).** The bicubically blended Coons patch in homogeneous
//! coordinates of the four sides and their ribbons ([`algebra::coons`]), each ribbon in
//! the span of its side, the side's derivative and the neighbour's transversal field: the
//! round's own `S_u` along the side (exact), `T`'s in-plane normal to the conic. A net
//! round's `S_u` is the round's to the net's accuracy only, so at its mate, where the conic
//! leaves along the round's rail, the field's end is turned onto the conic's tangent (row
//! `PF2738`, [`end_along`]), by no more than the angle the net's certificate holds its `S_u`
//! to the round's (row `PF2843`, [`held`]; refused past it, and not turned on a net with no
//! such certificate). The
//! ribbons meet the adjacent sides at the corners ([`algebra::first_order`]) and their
//! twists agree ([`algebra::twists`], within `1e-8` of the corner's size), so the patch
//! meets each neighbour G1 along the whole side, exact to rounding. The pin builds its
//! patch from non-rational approximations of the sides and makes it tangent at stations
//! (WR-547, `make_coons_patch_tangent_to_sides`); this one interpolates the exact sides and
//! is tangent by construction, so no record is Sampled. Its interior is not the pin's: the
//! volumes are judged against the pin's at its mass record's accuracy.
//!
//! **Past the corner (`PT67h`).** Where a round's rail leaves its face past `V` (an
//! [`Overflow::Leaves`](crate::Overflow) whose window starts at `V`, accepted by
//! `overflow::past_nxn`: the corner's face cuts the rail off before it), the face is the
//! pin's `corner_blend_4` fill instead: `K`'s side the line between its ends in `K`'s
//! parameters (the pin's plane cut), each side's cross tangent the pin's tangent field
//! (`SmTangentField`, the neighbours' end derivatives blended by `0.5 + 0.5 cos(pi t)` and
//! projected into the side's support's tangent plane, fitted as a cubic Hermite spline) and
//! the twists the mean of the two fields' (`sm_CreateCoonsSrf`, [`algebra::coons_euclid`]).
//! WR-547 and WR-613 do not run. That face is tangent to the rounds only to the fields' fit,
//! so its ribs are Sampled ([`Owed::MixedCorner`]). The exact face misses the pin's volume
//! there (`box_diff_cyl` r1.0, `6.6e-4`); this one is within `2.4e-5`. On a curved `T`
//! (row `PF2059`) the side on `T` is the one built in `T`'s chart and composed with its
//! patch ([`side_on`]), and its field is projected into that patch's tangent planes along
//! the side's chart curve: the pin's field on `T` (the same planes, the patch being `T`).
//! The pin's own fill on a curved `T` is lopsided (docs/12
//! `concave-nxn-curved-fill-lopsided`); this one keeps the body's symmetry.
//!
//! A shape outside this (other than three rounds, a `T` neither a plane nor a surface of
//! revolution (cylinder, cone, sphere, torus), `A` or `B` neither a cylinder, a torus nor a
//! net round) is refused by name.

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::math::EFF_ZERO;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, NetProof, Surface, TangentField, pcurve_of};

use super::algebra::{self, Crv, MixedStep, Side, Srf, TwistTerm};
use super::round::{round_patch, to_curve, u_of};
use super::tangent_sides::tangent_to_sides;
use super::three_two::on_line;
use super::{MixedError, Solved, inside, run_faces, surface, trim_to};
use crate::chain::TANGENCY_TOL;
use crate::corner::{At, Contact, CornerError, CornerFace, SidesFrom, ends_at, face_at};
use crate::open_end::Interpolant;
use crate::pole_fault::over_pole;
use crate::{BlendAsk, BlendFace, FaceEnd, FaceRail, Plan, Rib};
use scx_surface::blend::Section;

/// The step of the concave N x N corner that refuses ([`MixedError::ConcaveNxN`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ConcaveNxNStep {
    /// The plan has no corner of three blended edges and no other at the vertex.
    NotThree {
        /// The vertex.
        vertex: VertexId,
    },
    /// A pair of the rounds shares no single face, a round's face ends at the vertex are
    /// not one each, or `T` is neither a plane, a cylinder, cone, sphere or torus, a NURBS
    /// surface nor a procedural surface, or its chart is not built (a window reaching a
    /// quarter turn or the axis; a NURBS `T`'s patches not read, or a point's foot on it not
    /// found).
    Faces,
    /// The rounds' bends are not two of one and one of the other (`K` the odd one).
    Roles,
    /// `K`'s rail and a neighbour's do not cross on their shared face inside both runs.
    Crossing {
        /// The neighbour's edge.
        edge: EdgeId,
    },
    /// A round beside `T` is neither a cylinder with its rail on `T` a line along its axis,
    /// a torus with that rail a circle about its axis nor a net round, or its section misses
    /// that rail's run.
    Mate {
        /// The round's edge.
        edge: EdgeId,
    },
    /// Two of the corner's points coincide.
    NoRoom,
    /// The corner is to be the ball's own ring torus and its sides do not lie on one
    /// ([`RingAsked::Only`]): no other face is made for it.
    NotRing,
    /// `T` is procedural and its definition has no NURBS image over the corner's window
    /// certified within [`T_FIT_AIM`] of the corner's size (the kind's fit stopping past the
    /// aim), or the side leaves the window (row `PF2045`).
    TFit,
    /// The patch's algebra refuses (a side's tangent off its neighbour's plane at a
    /// corner, twists that do not agree, a weight not positive).
    Patch {
        /// The algebra's step.
        step: MixedStep,
    },
}

impl ConcaveNxNStep {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotThree { .. } => "concave_nxn_not_three",
            Self::Faces => "concave_nxn_faces",
            Self::Roles => "concave_nxn_roles",
            Self::Crossing { .. } => "concave_nxn_crossing",
            Self::Mate { .. } => "concave_nxn_mate",
            Self::NoRoom => "concave_nxn_no_room",
            Self::NotRing => "concave_nxn_not_ring",
            Self::TFit => "concave_nxn_t_fit",
            Self::Patch { .. } => "concave_nxn_patch",
        }
    }
}

const fn refuse(step: ConcaveNxNStep) -> CornerError {
    CornerError::Mixed(MixedError::ConcaveNxN { step })
}

const fn patch(step: MixedStep) -> CornerError {
    refuse(ConcaveNxNStep::Patch { step })
}

/// What the corner's face may be ([`corner`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum RingAsked {
    /// The ring torus, or the fill the sides ask for.
    Any,
    /// The ring torus alone: the one pass was taken because it builds the rolled ball
    /// ([`crate::corner::saddle::one_pass_rolls`], row `PF6656`), so a corner that is not one
    /// is refused ([`ConcaveNxNStep::NotRing`]) and no other fill is tried.
    Only,
}

impl RingAsked {
    /// Whether another fill may be made for the corner.
    const fn fills(self) -> bool {
        matches!(self, Self::Any)
    }

    /// Whether the corner's face may be made, `ring` where its sides lie on the ring torus.
    ///
    /// # Errors
    ///
    /// [`ConcaveNxNStep::NotRing`] where only the torus is asked and they do not.
    const fn holds(self, ring: bool) -> Result<(), CornerError> {
        if ring || self.fills() {
            Ok(())
        } else {
            Err(refuse(ConcaveNxNStep::NotRing))
        }
    }
}

/// Solves the concave N x N corner at `v` (module docs), its face held to `asked`.
///
/// Work: two crossings of a line with a line or a circle (a curve meeting search where a
/// rail is NURBS), two closed-form mates (a rail inversion each on a net round); three
/// round patches, two slopes from four local frames, three compositions with a curve; one
/// Coons patch with eight first-order solves and one twist solve; six rail trims; three ribs' and one contact's
/// pcurves.
///
/// # Errors
///
/// [`CornerError::Mixed`] with [`MixedError::ConcaveNxN`] naming the step
/// (a chamfered `K` builds, row `PF2421`), or the round
/// patch's [`MixedError::NotClosedForm`]; [`CornerError::Faces`] where the rounds' face
/// ends are not the corner's three; [`CornerError::Trim`] where a rail does not reach its
/// new end; [`CornerError::Pcurve`] for a pcurve.
#[allow(clippy::too_many_lines)]
pub(crate) fn corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    asked: RingAsked,
    tolerance: Length,
    res: Resolution,
) -> Result<Solved, CornerError> {
    let tol = tolerance.mm();
    let not_three = refuse(ConcaveNxNStep::NotThree { vertex: v });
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

    // each round's face end at the corner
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
    let rail = |all: &mut [Vec<BlendFace>], i: usize, f: FaceId| {
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        face_at(all, x)?
            .rails
            .iter()
            .find(|r| r.face == f)
            .map(|r| (r.curve.clone(), r.over))
            .ok_or(CornerError::Faces)
    };

    // K: the round whose bend is the odd one; A and B share T
    let bend = |e: EdgeId| {
        plan.chains()
            .iter()
            .find(|c| c.chain().links().iter().any(|l| l.covers(e)))
            .map(crate::plan::Planned::bend)
    };
    let bends = edges.map(bend);
    let odd: Vec<usize> = bends
        .iter()
        .enumerate()
        .filter(|&(_, x)| bends.iter().filter(|&y| y == x).count() == 1)
        .map(|(i, _)| i)
        .collect();
    let (&[k], true) = (odd.as_slice(), bends.iter().all(Option::is_some)) else {
        return Err(refuse(ConcaveNxNStep::Roles));
    };
    let ek = edges.get(k).copied().ok_or(CornerError::Faces)?;
    let (a, b) = match k {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    // each pair's one shared face
    let edge_of = |i: usize| edges.get(i).copied().ok_or(CornerError::Faces);
    let shared = |i: usize, j: usize| {
        let (Some(fi), Some(fj)) = (faces.get(i), faces.get(j)) else {
            return Err(CornerError::Faces);
        };
        let common: Vec<FaceId> = fi.iter().copied().filter(|f| fj.contains(f)).collect();
        match common.as_slice() {
            &[f] => Ok(f),
            _ => Err(refuse(ConcaveNxNStep::Faces)),
        }
    };
    let top = shared(a, b)?;
    // K's rail and each neighbour's cross on their shared face
    let meet = |all: &mut [Vec<BlendFace>], i: usize| {
        let f = shared(i, k)?;
        let (ri, rk) = (rail(all, i, f)?, rail(all, k, f)?);
        crossing(&ri, &rk, vp, tol)
            .map(|x| (f, x))
            .ok_or(refuse(ConcaveNxNStep::Crossing { edge: edge_of(i)? }))
    };
    let ((fa_face, fa), (fb_face, fb)) = (meet(all, a)?, meet(all, b)?);
    // T: a plane, a surface of revolution read through its local chart (row `PF1664`), or a
    // NURBS surface in its own parameters (row `PF1987`)
    let top_shape = surface(body, top).cloned();
    let top_plane = match &top_shape {
        Some(Surface::Plane(p)) => Some(*p),
        Some(
            Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
            | Surface::Nurbs(_)
            | Surface::Procedural(_),
        ) => None,
        _ => return Err(refuse(ConcaveNxNStep::Faces)),
    };
    // the pin's Linear opposite edge: K's flat strip (`chamfer_patch`, row `PF2421`); the
    // pin refuses it on a plane T (docs/12 `concave-nxn-chamfer-k-refuses`), scx builds it
    // there by the same path (ruling 12-09)
    let chamfer =
        crate::corner::ask_of(plan, asks, ek).is_some_and(|x| x.section == Section::Chord);

    // the mates on T: each of A's and B's rail on T at its section through fa or fb
    let mate = |all: &mut [Vec<BlendFace>], i: usize, from: (FaceId, Point3)| {
        let edge = edge_of(i)?;
        let bad = refuse(ConcaveNxNStep::Mate { edge });
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        let r = rail(all, i, top)?;
        let f = face_at(all, x)?;
        let (p, d) = if f.exact.is_some() {
            let (p, d) = section_mate(&f.surface, &r.0, from.1, tol).ok_or(bad)?;
            if !inside(&r, p, tol) {
                return Err(bad);
            }
            (p, d)
        } else {
            net_mate(f, from, top, tol).ok_or(bad)?
        };
        // the rail leaves its run at `p` the way the run goes into its corner end (the pin's
        // incoming rail tangent, `calc_rail_rail_interpolation`'s `same_orient`), whichever
        // side of `V` the mate lies on: a wall leaning out puts it past `V`
        Ok((p, if x.2 == 0 { -d } else { d }))
    };
    let (ta, da) = mate(all, a, (fa_face, fa))?;
    let (tb, db) = mate(all, b, (fb_face, fb))?;
    let points = [fa, fb, ta, tb];
    for (i, p) in points.iter().enumerate() {
        if points.iter().skip(i + 1).any(|q| p.distance(*q) <= tol) {
            return Err(refuse(ConcaveNxNStep::NoRoom));
        }
    }
    // the side on T from tb to ta: the pin's rail-rail interpolation
    // (`calc_rail_rail_interpolation`, on a plane `interpolate_endpts_and_tangents` in 3D),
    // leaving tb along B's rail and arriving at ta along A's
    let top_chart = match (&top_shape, top_plane) {
        (_, Some(p)) => TChart::Plane(p),
        (Some(t @ Surface::Nurbs(_)), None) => {
            TChart::Own(OwnChart::new(t, &[ta, tb, vp], tol).ok_or(refuse(ConcaveNxNStep::Faces))?)
        }
        // a procedural T (row PF2045): its own parameters, read through its definition's
        // certified NURBS image over the corner's window
        (Some(t @ Surface::Procedural(_)), None) => TChart::Own(
            OwnChart::procedural(t, &[ta, tb, vp], tol).ok_or(refuse(ConcaveNxNStep::TFit))?,
        ),
        (Some(t), None) => {
            TChart::Turn(TurnChart::new(t, &[ta, tb, vp]).ok_or(refuse(ConcaveNxNStep::Faces))?)
        }
        (None, None) => return Err(refuse(ConcaveNxNStep::Faces)),
    };
    let chart = |p: Point3| top_chart.chart(p).ok_or(refuse(ConcaveNxNStep::Faces));
    let flat = |at: Point3, d: Vec3| top_chart.flat(at, d).ok_or(refuse(ConcaveNxNStep::Faces));
    let (bez, w) = interpolant(chart(tb)?, chart(ta)?, flat(tb, db)?, flat(ta, -da)?)
        .ok_or(refuse(ConcaveNxNStep::NoRoom))?;
    let mut side_t = TSide {
        brk: vec![0.0, 1.0],
        pieces: vec![(bez, w)],
    };
    // WR-300 (the pin's `test_rail_rail_interpolation_curve`): where the corner vertex lies
    // on the side's convex side, the side is replaced by the cubic through the rails'
    // crossing's pull (`create_cubic_rail_rail_interpolant`, built as the cubic it names:
    // docs/12 `wr300-cubic-degree-two`)
    if side_t
        .vertex_on_convex_side(chart(vp)?)
        .ok_or(patch(MixedStep::Table))?
    {
        let x = meeting(chart(tb)?, flat(tb, db)?, chart(ta)?, flat(ta, da)?)
            .ok_or(refuse(ConcaveNxNStep::NoRoom))?;
        side_t = wr300_cubic(chart(tb)?, flat(tb, db)?, chart(ta)?, flat(ta, da)?, x)
            .ok_or(refuse(ConcaveNxNStep::NoRoom))?;
    }
    // a procedural T's image is read over the window about the points only: the side must
    // stay in it
    if let TChart::Own(c) = &top_chart
        && !c.holds(&side_t)
    {
        return Err(refuse(ConcaveNxNStep::TFit));
    }

    // the sides: K fb to fa (v = 0), T tb to ta (v = 1), B fb to tb (u = 0), A fa to ta (u = 1)
    // each round's patch and the sides' ends in its parameters: an analytic round's one
    // rational Bezier patch (`v` 0 at `from`, 1 at `to`), a net round's own net about the
    // ends (row `PF1717`); A's and B's sides end at their mates, on their sections
    let patch_of = |all: &mut [Vec<BlendFace>],
                    i: usize,
                    from: (FaceId, Point3),
                    to: NetEnd|
     -> Result<(Srf, [f64; 2], [f64; 2]), CornerError> {
        let e = edge_of(i)?;
        let f = face_at(all, x_of(&xs, i)?)?;
        // a chamfered K along a line (row `PF2421`): its flat strip
        if let (Some(scx_surface::blend::ExactRound::Plane(pl)), true) = (&f.exact, i == k) {
            return chamfer_patch(pl, from.1, to.point())
                .ok_or(CornerError::Mixed(MixedError::NotClosedForm { edge: e }));
        }
        if f.exact.is_some() {
            let to = to.point();
            let srf = round_patch(plan, e, from.1, to).map_err(CornerError::Mixed)?;
            let u0 = u_of(plan, e, &srf, from.1).map_err(CornerError::Mixed)?;
            let u1 = u_of(plan, e, &srf, to).map_err(CornerError::Mixed)?;
            Ok((srf, [u0, 0.0], [u1, 1.0]))
        } else {
            net_patch(f, from, to, tol)
                .ok_or(CornerError::Mixed(MixedError::NotClosedForm { edge: e }))
        }
    };
    let (srf_k, k0, k1) = patch_of(all, k, (fb_face, fb), NetEnd::At(fa_face, fa))?;
    let (srf_a, a0, a1) = patch_of(all, a, (fa_face, fa), NetEnd::Mate(top, ta))?;
    let (srf_b, b0, b1) = patch_of(all, b, (fb_face, fb), NetEnd::Mate(top, tb))?;
    // K's side leaves each end in the direction whose twist agrees with the neighbour's
    // where a round's rail leaves past `V` (row `PT67h`), or where `A` and `B` differ in
    // radius (row `PF2424`), the corner is the pin's fill, whose K side is the line between
    // its ends in K's parameters. On rails of two sizes the patch is long and thin (at
    // A 0.1, B 2: an `A` side of 0.16 against a `B` side of 3.1), and the exact fill's
    // ribbons, set by the sides' own speeds at the corners, carry it about 0.5 off the
    // sides' span (face area 3.7 against the pin's 1.14 on the same four sides); the pin's
    // fill stays on it (1.14). Decided from the asks before any fill is made.
    // perf: (row PF2424) the three-edge bodies on a curved T cost 4-6x the pin's op (scx
    // 86.7e9 instructions against 13.8e9 at cylinder 20, test profile against the pin's
    // release), mostly NURBS surface enclosures (`enclose::piece_in`, `homogeneous`) of the
    // refined fill; not yet traced to its caller
    let one_size = crate::corner::equal_sizes(plan, asks, &[edge_of(a)?, edge_of(b)?]);
    let past = crate::overflow::leaves_past(body, plan, v);
    // the corner's sides as the fill `pin` names takes them: their pcurves, their fields and
    // the side on `T`
    let lay = |all: &mut [Vec<BlendFace>], pin: bool| -> Result<Laid, CornerError> {
        // a chamfered K (row `PF2421`): the corner kinks at fa and fb, where K's flat strip and
        // A's or B's round meet at an angle ([`kinked_fill`]); the sides leave those points at
        // zero speed, K's side the line between them
        let kinked = !pin && chamfer;
        let (s0, s1) = if pin || kinked {
            let along = line_slope(k0, k1);
            (along, along)
        } else {
            (
                slope(&srf_k, k0, &srf_b, b0).map_err(patch)?,
                slope(&srf_k, k1, &srf_a, a0).map_err(patch)?,
            )
        };
        // a kinked corner's sides leave fa and fb at zero speed ([`kinked_fill`]): K's the line
        // between them, A's and B's their sections
        let (pc_k, pc_a, pc_b) = if kinked {
            (vec![k0, k0, k1, k1], vec![a0, a0, a1], vec![b0, b0, b1])
        } else {
            (
                in_params(k0, k1, [s0, s1]),
                in_params(a0, a1, [0.0, 0.0]),
                in_params(b0, b1, [0.0, 0.0]),
            )
        };
        let side_k = image_of(&srf_k, &pc_k).map_err(patch)?;
        let mut side_a = image_of(&srf_a, &pc_a).map_err(patch)?;
        let mut side_b = image_of(&srf_b, &pc_b).map_err(patch)?;
        let (conic, across) = match &top_chart {
            TChart::Plane(p) => {
                let lift = |q: Point2| {
                    p.frame().origin() + p.frame().x().as_vec() * q.x + p.frame().y().as_vec() * q.y
                };
                // T's in-plane normal to the side, n x c' (c' by the numerator of its derivative)
                let across = side_t
                    .across(&lift, p.frame().z().as_vec())
                    .ok_or(patch(MixedStep::Table))?;
                (side_t.crv(&lift), across)
            }
            TChart::Turn(c) => side_on(&c.srf, &side_t, [1.0, 1.0]).map_err(patch)?,
            TChart::Own(c) => side_on(&c.srf, &side_t, c.metric).map_err(patch)?,
        };
        // (row `PF2738`) a net round's side meets the side on `T` at its mate, which leaves there
        // along the round's rail ([`net_mate`], the pin's incoming rail tangent): the round's own
        // `S_u` at that foot. The side's field read off the net is the net's `S_u` instead, off the
        // rail by the net's accuracy (2e-8 rad on a cubic wall's top round, past the first-order
        // bound), so its end there is turned onto the side on `T`'s tangent ([`end_along`]); the
        // pin's fill reads no field
        //
        // (row `PF2843`) The turn is bounded: it is taken only where the net's certificate bounds
        // how far its `S_u` stands from the round's ([`held`]), and refused past that angle. A
        // net with no such certificate keeps its field (the route before row `PF2738`).
        // how far each side's directions may stand from exact (row `PF6158`): only the exact
        // fill's conditions ask
        let mut errs = [[[0.0; 3]; 2]; 3];
        if !pin && !kinked {
            for (slot, (srf, pc, side)) in errs.iter_mut().zip([
                (&srf_k, &pc_k, &side_k),
                (&srf_a, &pc_a, &side_a),
                (&srf_b, &pc_b, &side_b),
            ]) {
                *slot =
                    algebra::image_errors(srf, &param_crv(pc), &side.0, &side.1).map_err(patch)?;
            }
        }
        if !pin {
            let [_, err_a, err_b] = &mut errs;
            for (i, srf, end, side, at, err) in [
                (a, &srf_a, a1, &mut side_a, 1.0, err_a),
                (b, &srf_b, b1, &mut side_b, 0.0, err_b),
            ] {
                let f = face_at(all, x_of(&xs, i)?)?;
                if f.exact.is_some() {
                    continue;
                }
                let field = algebra::eval(&side.1, 1.0).map_err(patch)?;
                if let Some(cap) = held(f, srf, end, field).map_err(patch)? {
                    let along = tangent(&conic, at).map_err(patch)?;
                    side.1 = end_along(&side.0, &side.1, 1, along, cap).map_err(patch)?;
                    // no longer the patch's own `S_u` there: no error of it is stated
                    let [_, [_, _, field]] = err;
                    *field = 0.0;
                }
            }
        }
        Ok(Laid {
            pcs: [pc_k, pc_a, pc_b],
            slopes: [s0, s1],
            sides: [side_k, side_a, side_b],
            errs,
            conic,
            across,
        })
    };
    let size = 1.0
        + points
            .iter()
            .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
            .fold(0.0, f64::max)
        + fa.distance(tb).max(fb.distance(ta));
    // the one fill of the corner, named before any face is made (rows `PF2845`, `PF6158`):
    // the pin's for `A` and `B` of two sizes; past the corner the ring torus where the sides lie
    // on one, a rail's leave beyond the corner's face changing nothing there (row `PF7198`), else
    // the pin's; the kinked fill
    // beside a chamfered `K`; the ring torus where the sides lie on one (row `PF2253`); the
    // exact G1 fill where the sides fit it. Its conditions are the first-order and twist equations
    // at the four corner points ([`exact_sides`]): where finite data are proved not to fit them
    // (the twists do not agree, or a side's tangent leaves its neighbour's tangent plane: the NURBS
    // wall's corners at `K` 1.5, the drafted wall's at draft 0; the same in every mode) the corner
    // is the pin's own fill, which it builds every concave N x N corner with (`corner_blend_4` and
    // WR-547): its ribs Sampled ([`Owed::MixedCorner`])
    let exact = if !one_size || (past && chamfer) {
        None
    } else if chamfer {
        Some((lay(all, false)?, Filling::Kinked))
    } else if let Some(laid) = solvable(lay(all, false))? {
        let ring = match &top_chart {
            TChart::Plane(p) => {
                let shape = |all: &mut [Vec<BlendFace>], i: usize| {
                    Ok::<_, CornerError>(face_at(all, x_of(&xs, i)?)?.surface.clone())
                };
                let rounds = [shape(all, k)?, shape(all, a)?, shape(all, b)?];
                ring_torus(p, &rounds, points, &side_t, laid.slopes, tol, size)
            }
            _ => None,
        };
        if let Some(t) = ring {
            Some((laid, Filling::Ring(t)))
        } else {
            asked.holds(false)?;
            if past {
                None
            } else {
                solvable(exact_sides(&laid, size))?.map(|q| (laid, Filling::Exact(Box::new(q))))
            }
        }
    } else {
        None
    };
    // a corner held to the ring torus (row `PF6656`) takes no other fill, the pin's included
    asked.holds(matches!(exact, Some((_, Filling::Ring(_)))))?;
    let (laid, filling) = match exact {
        Some(x) => x,
        None => (lay(all, true)?, Filling::Pin),
    };
    let pin = matches!(filling, Filling::Pin);
    let ring = matches!(filling, Filling::Ring(_));
    let Laid {
        pcs: [pc_k, pc_a, pc_b],
        sides: [side_k, side_a, side_b],
        conic,
        across,
        ..
    } = laid;
    let nurbs = |srf: &Srf| -> Result<Surface, CornerError> {
        Ok(Surface::Nurbs(Arc::new(
            algebra::srf_to_bspline(srf).map_err(patch)?,
        )))
    };
    let face = match filling {
        Filling::Ring(t) => Surface::Torus(t),
        Filling::Kinked => {
            // K's ribbon along L, K's rail direction, toward T
            let x = match &face_at(all, x_of(&xs, k)?)?.exact {
                Some(scx_surface::blend::ExactRound::Plane(pl)) => pl.frame().x().as_vec(),
                _ => return Err(patch(MixedStep::Table)),
            };
            let toward = (ta - fa) + (tb - fb);
            let along = if toward.dot(x) >= 0.0 { x } else { -x };
            let reach = 0.5 * (fa.distance(ta) + fb.distance(tb));
            nurbs(&kinked_fill(
                &side_k.0,
                along * reach,
                &side_a,
                &side_b,
                &conic,
                &across,
                size,
            )?)?
        }
        Filling::Exact(q) => {
            let [s0, s1, s2, s3] = &*q;
            nurbs(&algebra::coons(s0, s1, s2, s3).map_err(patch)?)?
        }
        Filling::Pin => pin_face(
            [&side_k.0, &side_a.0, &side_b.0],
            &conic,
            &top_chart,
            &side_t,
            [(&srf_k, k0, k1), (&srf_a, a0, a1), (&srf_b, b0, b1)],
        )?,
    };

    // the rails trimmed to the corner's points
    let unit = Extent1d::new(0.0, 1.0).ok_or(refuse(ConcaveNxNStep::NoRoom))?;
    let ends = |i: usize| -> [(FaceId, Point3); 2] {
        if i == k {
            [(fa_face, fa), (fb_face, fb)]
        } else if i == a {
            [(fa_face, fa), (top, ta)]
        } else {
            [(fb_face, fb), (top, tb)]
        }
    };
    // the pin's fill is tangent to the rounds only to its fields' fit: its ribs are Sampled
    // ([`Owed::MixedCorner`]), at the corner's tolerance
    let sampled = if pin {
        let acc = Accuracy::new(tolerance).ok_or(CornerError::Patch)?;
        Some(Arc::new(Recorded {
            acc,
            basis: Basis::Sampled {
                owed: Owed::MixedCorner,
            },
        }))
    } else {
        None
    };
    let mut ribs = Vec::with_capacity(3);
    for (slot, (i, side, pc)) in [
        (k, &side_k, &pc_k),
        (a, &side_a, &pc_a),
        (b, &side_b, &pc_b),
    ]
    .into_iter()
    .enumerate()
    {
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        let f = face_at(all, x)?;
        let (s, edge, net) = (f.surface.clone(), f.lead(), f.exact.is_none());
        for r in &mut f.rails {
            let p = ends(i)
                .into_iter()
                .find(|(face, _)| *face == r.face)
                .map(|(_, p)| p)
                .ok_or(CornerError::Faces)?;
            trim_to(body, &s, r, x.2, p, res, tol, edge)?;
        }
        let curve = Curve::Nurbs(Arc::new(to_curve(&side.0).map_err(CornerError::Mixed)?));
        // on a net round the side's pcurve is the curve in the net's parameters it is the
        // image of (row `PF1717`)
        let on_blend = if net {
            uv_curve(pc).ok_or(patch(MixedStep::Table))?
        } else {
            pcurve_of(&curve, &s, unit, res).map_err(CornerError::Pcurve)?
        };
        let on_corner = pcurve_of(&curve, &face, unit, res).map_err(CornerError::Pcurve)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib: Rib {
                    curve,
                    over: unit,
                    on_blend,
                    on_face: None,
                    sampled: sampled.clone(),
                    grown: None,
                    stands: None,
                    standoff: None,
                    corner: None,
                },
            };
        }
        ribs.push((slot, on_corner));
    }
    // the contact tb to ta on T
    let curve = Curve::Nurbs(Arc::new(to_curve(&conic).map_err(CornerError::Mixed)?));
    let support = body.face(top).ok_or(CornerError::Faces)?.surface();
    let contact = Contact {
        on_face_stands: None,
        face: top,
        on_corner: pcurve_of(&curve, &face, unit, res).map_err(CornerError::Pcurve)?,
        // on a NURBS T the side is the image of its chart curve, T's own parameters (row
        // `PF1987`): that curve is its pcurve
        on_face: match &top_chart {
            TChart::Own(_) => side_t.chart_curve().ok_or(patch(MixedStep::Table))?,
            TChart::Plane(_) | TChart::Turn(_) => pcurve_of(&curve, support, unit, res)
                .map_err(|e| over_pole(support, &curve, res, e))?,
        },
        curve,
        over: unit,
    };
    Ok(Solved {
        shape: if ring {
            crate::made_corner::CornerShape::RollingBall
        } else {
            crate::made_corner::CornerShape::MixedPatch
        },
        faces: vec![CornerFace {
            vertex: v,
            surface: face,
            ribs,
            like: x_of(&xs, a)?,
            sides: SidesFrom::Rib,
            contacts: vec![contact],
            seams: Vec::new(),
            pole: false,
        }],
        points: vec![
            (fa, vec![fa_face]),
            (fb, vec![fb_face]),
            (ta, vec![top]),
            (tb, vec![top]),
        ],
    })
}

/// A concave N x N corner's sides as its fill takes them ([`corner`]): `K`'s, `A`'s and `B`'s
/// pcurves on their rounds, how `K`'s side leaves its two ends in `K`'s parameters, those
/// sides with their fields, and the side on `T` with its transversal field.
struct Laid {
    pcs: [Vec<[f64; 2]>; 3],
    slopes: [f64; 2],
    sides: [(Crv, Crv, Crv); 3],
    /// How far the exact fill's sides and fields may stand from exact at their ends
    /// ([`algebra::image_errors`]), `K`'s, `A`'s and `B`'s; 0 where none is stated.
    errs: [[[f64; 3]; 2]; 3],
    conic: Crv,
    across: Crv,
}

/// The one fill a concave N x N corner's face is made by, chosen in [`corner`] before the
/// face is.
enum Filling {
    /// The pin's fill ([`pin_face`]).
    Pin,
    /// The fill kinked at `fa` and `fb` beside a chamfered `K` ([`kinked_fill`]).
    Kinked,
    /// The ring saddle torus ([`ring_torus`]).
    Ring(scx_surface::Torus),
    /// The exact G1 Coons patch of these solved sides ([`exact_sides`]).
    Exact(Box<[Side; 4]>),
}

/// The answer of a step of the exact fill's conditions: `None` where they do not fit
/// ([`exact_unmet`]); every other error is passed on, a field that is missing or not a number
/// ([`MixedStep::FieldUndefined`]) and a solve that could not tell
/// ([`MixedStep::ConditionsUndecided`]) among them: neither names a fill.
fn solvable<T>(r: Result<T, CornerError>) -> Result<Option<T>, CornerError> {
    match r {
        Ok(t) => Ok(Some(t)),
        Err(e) if exact_unmet(&e) => Ok(None),
        Err(e) => Err(e),
    }
}

/// The exact G1 fill's conditions do not fit these sides (row `PF2845`): read from finite data,
/// a side's tangent leaves its neighbour's tangent plane by more than the first-order bound (or
/// a net's field would turn further than its certificate allows, [`end_along`]), or the twists
/// at a corner cannot meet theirs in the common tangent plane of the two sides there
/// (`algebra::conditions`). It says that this construction does not apply, not that no smooth
/// patch joins the sides.
const fn exact_unmet(e: &CornerError) -> bool {
    matches!(
        e,
        CornerError::Mixed(MixedError::ConcaveNxN {
            step: ConcaveNxNStep::Patch {
                step: MixedStep::TwistsIncompatible | MixedStep::SideLeavesTangentPlane,
            },
        })
    )
}

/// The corner face by the pin's fill (rows `PT67h`, `PF2845`) of `K`'s, `A`'s and `B`'s sides
/// and the side on `T`, refined and its side rows projected into the sides' tangent planes,
/// as the pin's WR-547 (`PF1119`).
fn pin_face(
    [side_k, side_a, side_b]: [&Crv; 3],
    conic: &Crv,
    top_chart: &TChart,
    side_t: &TSide,
    [(srf_k, k0, k1), (srf_a, a0, a1), (srf_b, b0, b1)]: [(&Srf, [f64; 2], [f64; 2]); 3],
) -> Result<Surface, CornerError> {
    // each side's support and its uv there: the rounds' straight lines, the conic in T's
    // chart
    let round = |srf: &Srf| -> Result<Arc<Surface>, CornerError> {
        Ok(Arc::new(Surface::Nurbs(Arc::new(
            algebra::srf_to_bspline(srf).map_err(patch)?,
        ))))
    };
    let table = patch(MixedStep::Table);
    let on = [
        Some((round(srf_k)?, uv_curve(&[k0, k1]).ok_or(table)?)),
        // T's surface in the side's chart parameters: the plane, or the patch the side
        // was composed with (row `PF2059`)
        Some((
            match top_chart {
                TChart::Plane(p) => Arc::new(Surface::Plane(*p)),
                TChart::Turn(TurnChart { srf, .. }) | TChart::Own(OwnChart { srf, .. }) => {
                    round(srf)?
                }
            },
            side_t.chart_curve().ok_or(table)?,
        )),
        Some((round(srf_b)?, uv_curve(&[b0, b1]).ok_or(table)?)),
        Some((round(srf_a)?, uv_curve(&[a0, a1]).ok_or(table)?)),
    ];
    let srf = pin_fill(
        [side_k, conic, side_b, side_a],
        on.clone(),
        FieldFit::Even(FIELD_PIECES),
        FillBlend::Homogeneous,
    )
    .map_err(patch)?;
    let face = tangent_to_sides(&srf, &on, crate::MixedPatch::Current).map_err(patch)?;
    Ok(Surface::Nurbs(Arc::new(face)))
}

/// The ring saddle torus the corner face is where the four sides lie on one (row `PF2253`):
/// `T` a plane, `K` a cylinder standing square to it, and `A` and `B` rounds of one radius
/// `r` along it whose sections at `fa` and `fb` are meridians of the torus: each a cylinder
/// lying along `T`, or a torus standing on `T` about an axis parallel to `K`'s whose meridian
/// plane through the corner holds `K`'s axis (row `PF2308`: the round of a curved floor edge
/// beside a D-shaped boss or pocket). The side on `T` is the circular arc. The ball of radius
/// `r` that rolls on `T` around `K`'s cylinder sweeps the torus about `K`'s axis whose tube
/// circles through the centres of `A`'s and `B`'s sections at `fa` and `fb` (at one height
/// and one distance from the axis, the major radius, within `tol`): `K`'s side is its circle
/// at `K`'s contact, `A`'s and `B`'s sections are its meridians, and the arc on `T` is its
/// foot circle, tangent to both rails. The pin's one pass builds this torus as its rational
/// patch (commit 88f26488b8: "below `R_fold` the single-pass `ConcaveNByN` already builds the
/// exact saddle torus"; its D-shaped boss and pocket corners lie on the torus within 1e-12,
/// row `PF2308`'s probe); the Coons fill of the same sides is `4.1e-7` off its volume. The
/// torus's seams are put away from the corner: `u` from the side opposite the corner about
/// the axis, `v` from the tube's outer equator, with `z` from `T` toward the tube.
///
/// Decided from the rounds' shapes and the corner's points before any fill is made: each
/// axis square or along within `tol` over the corner's `size` (a cylinder `A` or `B` also
/// square to its radial, a torus one's meridian plane holding `K`'s axis, so their sections
/// are meridians), the radii and the centres' heights and distances within `tol`, each of
/// `A`'s and `B`'s sides one section and `K`'s one circle about the axis (its ends at one
/// height, its slopes in `K`'s parameters 0), the arc on `T` of the circle's weight, and
/// each of `fa`, `fb`, `ta` and `tb` on the torus within `tol`: each side is then a circle
/// of the torus, not only its ends. `None` (the Coons fill) otherwise, or for a tube that
/// would reach the axis.
fn ring_torus(
    top: &scx_surface::Plane,
    [k, a, b]: &[Surface; 3],
    [fa, fb, ta, tb]: [Point3; 4],
    side_t: &TSide,
    k_slopes: [f64; 2],
    tol: f64,
    size: f64,
) -> Option<scx_surface::Torus> {
    let Surface::Cylinder(k) = k else {
        return None;
    };
    // the side on T is the circular arc: one conic with its middle weight below 1
    let [(pts, w)] = side_t.pieces.as_slice() else {
        return None;
    };
    if pts.len() != 3 || w.get(1).is_none_or(|&m| m >= 1.0) {
        return None;
    }
    let n = top.frame().z().as_vec();
    let lean = tol / size;
    let kz = k.frame().z().as_vec();
    if kz.cross(n).length() > lean {
        return None;
    }
    let ko = k.frame().origin();
    // A's or B's section through `p`: its centre, its radius and the normal of its plane
    let (ca, r, ma) = section(a, fa, kz, lean)?;
    let (cb, r_b, mb) = section(b, fb, kz, lean)?;
    if (r_b - r).abs() > tol {
        return None;
    }
    // height along `K`'s axis, and the part normal to it
    let split = |p: Point3| {
        let s = (p - ko).dot(kz);
        (s, p - (ko + kz * s))
    };
    let ((sa, ra), (sb, rb)) = (split(ca), split(cb));
    let (major_a, major_b) = (ra.length(), rb.length());
    if (sa - sb).abs() > tol || (major_a - major_b).abs() > tol {
        return None;
    }
    // each side a circle of the torus: `A`'s and `B`'s sections in meridian planes (each
    // section's plane holding `K`'s axis, square to the radial, and each side one section,
    // its ends in that plane), and `K`'s side one circle of its cylinder about the axis (its
    // ends at one height and the side of constant height in `K`'s parameters)
    let meridian = |m: Vec3, radial: Vec3, from: Point3, to: Point3| {
        m.dot(radial).abs() <= lean * radial.length() && (to - from).dot(m).abs() <= tol
    };
    if !meridian(ma, ra, fa, ta)
        || !meridian(mb, rb, fb, tb)
        || (fa - fb).dot(kz).abs() > tol
        || k_slopes.iter().any(|q| q.abs() > lean)
    {
        return None;
    }
    // the side on `T` the foot circle's arc: its ends' tangents run along the rails, square
    // to the radials, so it is that arc where its middle weight is the cosine of half the
    // angle the radials turn through
    let half = (0.5 * (1.0 + ra.dot(rb) / (major_a * major_b)))
        .max(0.0)
        .sqrt();
    if w.get(1).is_none_or(|&m| (m - half).abs() > lean) {
        return None;
    }
    let major = 0.5 * (major_a + major_b);
    if major <= r + tol {
        return None;
    }
    let origin = ko + kz * (0.5 * (sa + sb));
    // z from T toward the tube; x away from the corner about the axis
    let up = if (ca - top.frame().origin()).dot(n) >= 0.0 {
        n
    } else {
        -n
    };
    let toward = ra / major_a + rb / major_b;
    let frame = scx_num::frame::Frame::new(origin, up, -toward)?;
    let torus = scx_surface::Torus::new(
        frame,
        Length::from_mm(major),
        Length::from_mm(r),
        scx_num::frame::Sense::Forward,
    )
    .ok()?;
    // each corner point on the torus: its distance from the tube's circle is `r`
    let on = |p: Point3| {
        let s = (p - origin).dot(up);
        let out = (p - (origin + up * s)).length();
        (fmath::hypot(out - major, s) - r).abs() <= tol
    };
    [fa, fb, ta, tb].into_iter().all(on).then_some(torus)
}

/// The section through `p` of a round `A` or `B` of a ring corner ([`ring_torus`]): its
/// centre, its radius and the unit normal of its plane. A cylinder lying along `T` (its axis
/// square to `K`'s within `lean`): the plane square to its axis. A torus standing on `T`
/// (its axis along `K`'s within `lean`): its meridian plane through `p`. `None` for any
/// other round, or a point on a torus's axis.
fn section(s: &Surface, p: Point3, kz: Vec3, lean: f64) -> Option<(Point3, f64, Vec3)> {
    match s {
        Surface::Cylinder(c) => {
            let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
            (z.dot(kz).abs() <= lean).then(|| (o + z * (p - o).dot(z), c.radius().mm(), z))
        }
        Surface::Torus(t) => {
            let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
            if z.cross(kz).length() > lean {
                return None;
            }
            let d = p - o;
            let out = (d - z * d.dot(z)).normalized()?.as_vec();
            let m = z.cross(out);
            Some((o + out * t.major().mm(), t.minor().mm(), m))
        }
        _ => None,
    }
}

fn x_of(xs: &[At; 3], i: usize) -> Result<At, CornerError> {
    xs.get(i).copied().ok_or(CornerError::Faces)
}

/// The sides of the exact G1 fill (`PT67g'b2`, module docs), `K`'s, `T`'s, `B`'s and `A`'s,
/// with their ribbons solved: each ribbon meeting the adjacent sides at the corners and the
/// twists agreeing, which are the conditions for the Coons patch of them ([`algebra::coons`])
/// to be G1 along every side.
///
/// # Errors
///
/// [`ConcaveNxNStep::Patch`] with [`MixedStep::SideLeavesTangentPlane`] or
/// [`MixedStep::TwistsIncompatible`] where the conditions do not fit ([`solvable`]); with
/// [`MixedStep::FieldUndefined`] or [`MixedStep::ConditionsUndecided`] where that is not known.
fn exact_sides(laid: &Laid, size: f64) -> Result<[Side; 4], CornerError> {
    let [side_k, side_a, side_b] = &laid.sides;
    let [err_k, err_a, err_b] = laid.errs;
    let mut sides: [Side; 4] = Default::default();
    for (s, (c, dir, err)) in sides.iter_mut().zip([
        (&side_k.0, &side_k.1, err_k),
        (&laid.conic, &laid.across, [[0.0; 3]; 2]),
        (&side_b.0, &side_b.1, err_b),
        (&side_a.0, &side_a.1, err_a),
    ]) {
        s.err = err;
        s.c = c.clone();
        s.dir = dir.clone();
        algebra::side_ends(s).map_err(patch)?;
    }
    // first order: each ribbon's end = the adjacent side's tangent there
    for (s, e, from, at) in [
        (0, 0, 2, 0.0),
        (0, 1, 3, 0.0),
        (1, 0, 2, 1.0),
        (1, 1, 3, 1.0),
        (2, 0, 0, 0.0),
        (2, 1, 1, 0.0),
        (3, 0, 0, 1.0),
        (3, 1, 1, 1.0),
    ] {
        let table = patch(MixedStep::Table);
        let target =
            algebra::crv_deriv_at(&sides.get(from).ok_or(table)?.c, at, 1).map_err(patch)?;
        algebra::first_order(sides.get_mut(s).ok_or(table)?, e, target, size).map_err(patch)?;
    }
    let term = |side: usize, e: usize, sign: f64| TwistTerm { side, e, sign };
    algebra::twists(
        &mut sides,
        &[
            [term(0, 0, 1.0), term(2, 0, -1.0)],
            [term(0, 1, 1.0), term(3, 0, -1.0)],
            [term(1, 0, 1.0), term(2, 1, -1.0)],
            [term(1, 1, 1.0), term(3, 1, -1.0)],
        ],
        size,
        false,
    )
    .map_err(patch)?;
    Ok(sides)
}

/// The fill of a corner whose `K` is a chamfer (row `PF2421`, ruling 12-09 amended): G1 to
/// each side along its whole length, kinked only at `fa` and `fb`, where the inputs kink
/// (the round `A` or `B` is tangent to the shared face there, `K`'s flat strip meets it at
/// its chamfer angle, so no one tangent plane holds both).
///
/// A regular corner has one tangent plane, spanned by its two sides' tangents, and every
/// ribbon's end is the neighbouring side's tangent; so G1 to both `K` and `A` up to `fa`
/// needs each side's tangent there in the other's tangent plane, which only a tangent along
/// the strip's rail meets, and that pinches a face to a cusp. Here the sides leave `fa` and
/// `fb` at zero speed instead (`K`'s side the line between them, `A`'s and `B`'s their
/// sections: the same curves, `side_k`, `side_a` and `side_b` as built by the caller), so
/// the patch has no tangent plane at those two points, and each side's ribbon there and its
/// derivative are 0: the corner's first-order and twist conditions hold for any ribbons that
/// vanish to second order there, with no twist shared between the two sides, as a Gregory
/// corner leaves them unshared (each side's own twist; a Gregory patch's rational twists
/// would need a zero weight at the corner, which a NURBS face cannot hold). The normal
/// fans from `K`'s to `A`'s about the rail line: that fan is the kink.
///
/// - `A`'s and `B`'s ribbons are the pin's sides (`SmMxSide`, [`algebra::ribbon`]) in the
///   round's tangent plane, spanned by the round's `S_v` along the side (`T`, since the
///   side's own derivative vanishes at its start) and `S_u`: 0 with zero derivative at the
///   kinked end, the side on `T`'s tangent at the mate, twists solved with `T`'s.
/// - `T`'s side is the interpolant and its field, as [`exact_sides`] takes it.
/// - `K`'s ribbon is `along` (in `K`'s plane, transversal to the line, toward `T`) times
///   the quartic `16 u^2 (1 - u)^2`, 0 to second order at both ends: `K` is flat, so it is in
///   `K`'s tangent plane everywhere.
///
/// # Errors
///
/// [`ConcaveNxNStep::Patch`] where a ribbon's end or the twists at `ta` and `tb` are not
/// met.
fn kinked_fill(
    side_k: &Crv,
    along: Vec3,
    side_a: &(Crv, Crv, Crv),
    side_b: &(Crv, Crv, Crv),
    conic: &Crv,
    across: &Crv,
    size: f64,
) -> Result<Srf, CornerError> {
    let table = || patch(MixedStep::Table);
    let mut sides: [Side; 4] = Default::default();
    // 0 is K's, given its own ribbon below; 1 T's, 2 B's, 3 A's
    if let Some(s) = sides.get_mut(0) {
        s.c = side_k.clone();
    }
    for (s, (c, dir, t)) in sides.iter_mut().skip(1).zip([
        (conic.clone(), across.clone(), None),
        (side_b.0.clone(), side_b.1.clone(), Some(side_b.2.clone())),
        (side_a.0.clone(), side_a.1.clone(), Some(side_a.2.clone())),
    ]) {
        s.c = c;
        s.dir = dir;
        if let Some(t) = t {
            s.t = t;
            s.has_t = true;
        }
        algebra::side_ends(s).map_err(patch)?;
    }
    // first order: B's and A's kinked ends meet K's zero-speed ends (0), the others as
    // [`exact_sides`]
    for (s, e, from, at) in [
        (1, 0, 2, 1.0),
        (1, 1, 3, 1.0),
        (2, 0, 0, 0.0),
        (2, 1, 1, 0.0),
        (3, 0, 0, 1.0),
        (3, 1, 1, 1.0),
    ] {
        let target =
            algebra::crv_deriv_at(&sides.get(from).ok_or_else(table)?.c, at, 1).map_err(patch)?;
        algebra::first_order(sides.get_mut(s).ok_or_else(table)?, e, target, size)
            .map_err(patch)?;
    }
    // the twists at tb and ta; at fb and fa each ribbon's derivative stays 0
    let term = |side: usize, e: usize, sign: f64| TwistTerm { side, e, sign };
    algebra::twists(
        &mut sides,
        &[
            [term(1, 0, 1.0), term(2, 1, -1.0)],
            [term(1, 1, 1.0), term(3, 1, -1.0)],
        ],
        size,
        false,
    )
    .map_err(patch)?;
    let bump = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![
            algebra::dir(Vec3::splat(0.0)),
            algebra::dir(Vec3::splat(0.0)),
            algebra::dir(along * (16.0 / 6.0)),
            algebra::dir(Vec3::splat(0.0)),
            algebra::dir(Vec3::splat(0.0)),
        ]],
    };
    let [_, s1, s2, s3] = &sides;
    let (r1, r2, r3) = (
        algebra::ribbon(s1).map_err(patch)?,
        algebra::ribbon(s2).map_err(patch)?,
        algebra::ribbon(s3).map_err(patch)?,
    );
    algebra::coons_ribbons([side_k, &s1.c, &s2.c, &s3.c], [&bump, &r1, &r2, &r3]).map_err(patch)
}

/// Pieces of the cubic Hermite fit of a tangent field in the Mixed corners' homogeneous fill
/// ([`FieldFit::Even`] with [`FillBlend::Homogeneous`], scx's own fill of exact rational
/// sides). On `box_diff_cyl` r1.0 the volume moves `1e-6` relative from 4 to 16 pieces while
/// the cost is five times, so four.
pub(crate) const FIELD_PIECES: usize = 4;

/// How [`pin_fill`] fits each side's tangent field by cubic Hermite pieces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FieldFit {
    /// The pin's fit of the pin's fill (row `PF5207`): over the side's knots, halved where a
    /// piece leaves the field by more than the corner's tangency tolerance ([`fit_field`]),
    /// each field's ends then matched to its neighbours' derivatives
    /// ([`match_cross_derivative`]). For non-rational sides, as the pin's.
    PinKnots,
    /// This many even pieces: the fills of exact rational sides, whose knots are the conics'
    /// and not the pin's approximations'.
    Even(usize),
}

/// The pin's `SM_ZONE_TOL_3D`: `corner_blend_4`'s tolerance, times the sides' box, with which
/// `sm_CreateCoonsSrf` checks the fields' ends ([`match_cross_derivative`]).
const ZONE_TOL_3D: f64 = 1.0e-5;

/// The pin's cap on the halvings of one field fit (`MAX_APPROXIMATION_SUBDIVISIONS`).
const MAX_FIELD_SPLITS: usize = 8192;

/// The pin's floor on a fitted span, a share of the field's interval (`min_step` of
/// `field_span_accuracy`): a shorter span passes as it is.
const MIN_STEP: f64 = 1500.0;

/// The cubic Bezier piece of the Hermite data `(p0, d0)` and `(p1, d1)` over a span of
/// length `span` (the pin's `add_to_curve`).
fn hermite_piece((p0, d0): (Vec3, Vec3), (p1, d1): (Vec3, Vec3), span: f64) -> Vec<algebra::V4> {
    let (m0, m1) = (d0 * span, d1 * span);
    vec![
        algebra::dir(p0),
        algebra::dir(p0 + m0 * (1.0 / 3.0)),
        algebra::dir(p1 - m1 * (1.0 / 3.0)),
        algebra::dir(p1),
    ]
}

/// The breaks of a side's field: the union of its own and its opposite side's (the pin's
/// `unique_knots` of the boundary after `make_curves_compatible` joined the pair).
fn knots(side: &Crv, opposite: &Crv) -> Result<Vec<f64>, MixedStep> {
    let (mut a, mut b) = (side.clone(), opposite.clone());
    algebra::common(&mut a, &mut b)?;
    Ok(a.brk)
}

/// The distance from `p` to the nearest point of the cubic `piece` near its parameter
/// `s` (the pin's `local_point_solve` minimising on the Hermite span, from `s` within
/// `[0, 1]`); `None` where the solve does not settle, which the pin reads as a miss.
fn nearest_on(piece: &[algebra::V4], p: Vec3, s: f64) -> Option<f64> {
    let at = |s: f64, k: usize| -> Option<Vec3> {
        let mut b = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![piece.to_vec()],
        };
        for _ in 0..k {
            b = algebra::deriv(&b).ok()?;
        }
        let q = algebra::eval(&b, s).ok()?;
        Some(Vec3::new(q[0], q[1], q[2]))
    };
    let mut s = s;
    for _ in 0..32 {
        let (h, h1, h2) = (at(s, 0)?, at(s, 1)?, at(s, 2)?);
        let g = h - p;
        let (f1, f2) = (g.dot(h1), h1.dot(h1) + g.dot(h2));
        if f2.is_nan() || f2 <= 0.0 {
            return None;
        }
        let next = (s - f1 / f2).clamp(0.0, 1.0);
        let step = (next - s).abs();
        s = next;
        if step <= 1e-12 {
            return Some((at(s, 0)? - p).length());
        }
    }
    None
}

/// The pin's `field_span_accuracy` (`match_parameterization` off): whether the Hermite
/// `piece` over `[t0, t0 + span]` keeps within `tol` of the field at a quarter, a half and
/// three quarters of the span, each read against the piece's nearest point. A span shorter
/// than the floors (`EFF_ZERO` scaled, or `len / MIN_STEP` of the field's interval `len`)
/// passes as it is.
fn span_passes(
    field: &TangentField,
    piece: &[algebra::V4],
    (t0, span): (f64, f64),
    len: f64,
    tol: f64,
) -> Result<bool, MixedStep> {
    let t1 = t0 + span;
    if span < EFF_ZERO * (1.0 + t1.abs()) || span < len / MIN_STEP {
        return Ok(true);
    }
    for i in 1..=3 {
        let s = f64::from(i) / 4.0;
        let (v, _) = field
            .jet(t0 + s * span)
            .map_err(|_| MixedStep::FieldUndefined)?;
        match nearest_on(piece, v, s) {
            Some(d) if d <= tol => {}
            _ => return Ok(false),
        }
    }
    Ok(true)
}

/// The pin's fit of a tangent field (`approximate_tangent_field`, as `tangent_field_curve`
/// calls it in `corner_blend_4`): over each span between two of `breaks` (the side's knots),
/// the cubic Hermite piece of the field's value and derivative at the span's ends
/// ([`TangentField::fit_jet`] at a break, the nonzero-tangent walk), halved at its middle
/// until each piece keeps within `tol` of the field ([`span_passes`]), the pieces joined
/// left to right. `tol` is the pin's: the corner's tangency tolerance in radians, read as a
/// distance between field vectors. Adaptive subdivision by a stated bound, not a retry.
///
/// Not ported: `flush_crv`'s analytic arc for a polygon of pieces on one circle, which makes
/// the field rational, which `sm_CreateCoonsSrf` refuses.
///
/// # Errors
///
/// [`MixedStep::FieldUndefined`] where the field has no normal at a point read;
/// [`MixedStep::Table`] for fewer than two breaks, past the pin's cap on the halvings or
/// where a span has no floating-point middle (the pin's `SubdivisionCap` and
/// `IntervalNotSplittable`).
fn fit_field(field: &TangentField, breaks: &[f64], tol: f64) -> Result<Crv, MixedStep> {
    let &[first, .., last] = breaks else {
        return Err(MixedStep::Table);
    };
    let len = last - first;
    let no_normal = |_| MixedStep::FieldUndefined;
    let mut f = Crv {
        brk: vec![first],
        seg: Vec::new(),
    };
    let mut splits = 0;
    for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        let mut from = (a, field.fit_jet(a, b).map_err(no_normal)?);
        let mut stack = vec![(b, field.fit_jet(b, a).map_err(no_normal)?)];
        while let Some(&(t, jet)) = stack.last() {
            let span = t - from.0;
            let piece = hermite_piece(from.1, jet, span);
            if span_passes(field, &piece, (from.0, span), len, tol)? || span.abs() < EFF_ZERO {
                f.brk.push(t);
                f.seg.push(piece);
                from = (t, jet);
                stack.pop();
                continue;
            }
            if splits >= MAX_FIELD_SPLITS {
                return Err(MixedStep::Table);
            }
            splits += 1;
            let mid = 0.5 * (from.0 + t);
            if mid.is_nan() || mid <= from.0 || mid >= t {
                return Err(MixedStep::Table);
            }
            stack.push((mid, field.jet(mid).map_err(no_normal)?));
        }
    }
    Ok(f)
}

/// The pin's `match_cross_derivative`: where the field `f`'s value at either end misses
/// its neighbour's derivative `cd` there by more than `mtol`, `f` scaled by the linear
/// function of the two magnitude ratios `|cd| / |f|`, read at each control point's
/// Greville abscissa (`N_LinearMultiplyCrv`; ratios within `PTOL` of each other scale by
/// their mean). Returns whether it still misses (the pin's `CornerMismatch` warning).
///
/// # Errors
///
/// [`MixedStep::Table`] where a missing end of the field is zero (no ratio).
fn match_cross_derivative(f: &mut Crv, cd: [Vec3; 2], mtol: f64) -> Result<bool, MixedStep> {
    const PTOL: f64 = 1.0e-12;
    let end = |f: &Crv, t: f64| -> Result<Vec3, MixedStep> {
        let q = algebra::eval(f, t)?;
        Ok(Vec3::new(q[0], q[1], q[2]))
    };
    let [cd0, cd1] = cd;
    let misses = |f: &Crv| -> Result<bool, MixedStep> {
        Ok((end(f, 0.0)? - cd0).length() > mtol || (end(f, 1.0)? - cd1).length() > mtol)
    };
    if !misses(f)? {
        return Ok(false);
    }
    let (v0, v1) = (end(f, 0.0)?.length(), end(f, 1.0)?.length());
    let (s0, s1) = (cd0.length() / v0, cd1.length() / v1);
    if !(s0.is_finite() && s1.is_finite()) {
        return Err(MixedStep::Table);
    }
    let (Some(&t0), Some(&t1)) = (f.brk.first(), f.brk.last()) else {
        return Err(MixedStep::Table);
    };
    let brk = f.brk.clone();
    for (k, seg) in f.seg.iter_mut().enumerate() {
        let (Some(&a), Some(&b)) = (brk.get(k), brk.get(k + 1)) else {
            return Err(MixedStep::Table);
        };
        let deg = seg.len().saturating_sub(1).max(1) as f64;
        for (i, q) in seg.iter_mut().enumerate() {
            let s = if (s0 - s1).abs() < PTOL {
                0.5 * (s0 + s1)
            } else {
                let t = a + (b - a) * (i as f64 / deg);
                s0 + (t - t0) / (t1 - t0) * (s1 - s0)
            };
            *q = [q[0] * s, q[1] * s, q[2] * s, q[3]];
        }
    }
    misses(f)
}

/// The largest dimension of the box of the sides' control points (the pin's boundaries'
/// bounding box in `corner_blend_4`).
fn box_size(sides: &[&Crv; 4]) -> Result<f64, MixedStep> {
    let points = (sides.iter()).flat_map(|c| c.seg.iter().flatten().map(|q| algebra::project(*q)));
    let size = Extent3d::hull(points).map(|b| b.max_length());
    size.filter(|s| s.is_finite()).ok_or(MixedStep::Table)
}

/// How [`pin_fill`] blends its sides and fields.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FillBlend {
    /// The homogeneous sides and ribbons, the mean of the ribbons' twists: the Mixed
    /// corner's fill. Settled by the seam angle, whose truth is 0 (row `PF2385`): the worst
    /// angle between the patch and its sides is 0.112 degrees on the 3x2 corner and the
    /// `pm1_8c` stair and 0.124 on the creased arm, where the pin's Euclidean blend reaches
    /// 0.428 and 0.100; it moves the 3x2 volume toward the pin's and the creased-arm volume
    /// away, and neither has a closed form. (The 3x2 corner has since taken the pin's own
    /// fill, its sides made non-rational and blended [`FillBlend::Euclidean`]ly, row
    /// `PF5127`: the homogeneous fill of its exact rational ribs turned the normal 0.97 rad
    /// near the point side, where the pin's turns as the round does.)
    Homogeneous,
    /// The sides in Euclidean space with the fields' mean twists, as the pin
    /// ([`algebra::coons_euclid`]): exact on rational sides (row `PF2327`).
    Euclidean,
}

/// The pin's corner fill (`corner_blend_4` before WR-547 and WR-613): the bicubically blended
/// Coons patch of the four sides (`v = 0`, `v = 1`, `u = 0`, `u = 1`), each one's cross
/// tangent the pin's tangent field ([`TangentField`], `SmTangentField`: the two adjacent
/// sides' end derivatives blended and projected into the side's support's tangent plane),
/// fitted by its value and exact derivative as cubic Hermite pieces (the derivative at a
/// stored end read just inside it, [`TangentField::fit_jet`]): as
/// the pin's ([`FieldFit::PinKnots`]), over the side's knots, halved to the pin's tolerance
/// ([`fit_field`]), its ends rescaled to the neighbours' derivatives where they miss
/// ([`match_cross_derivative`]);
/// [`FieldFit::Even`] over even pieces. The corners' twists the
/// mean of the two fields' (`sm_CreateCoonsSrf`; Euclidean, each field's ends' derivatives
/// moved to that mean so the patch meets every field: the pin's patch, whose cross
/// derivative misses each field by the Hermite term of half the twists' difference). The pin blends the
/// non-rational sides `corner_blend_4` makes of the given ones in Euclidean space;
/// [`FillBlend::Euclidean`] blends the exact rational sides so ([`algebra::coons_euclid`],
/// row `PF2327`), [`FillBlend::Homogeneous`] the homogeneous ones, which leaves the cross
/// derivative off the field by the weights' twists where a side is rational (a circle
/// `K`'s, 1.2 rad on the block corner of a circle among G2 rounds). `on` holds each side's
/// support and the side's uv on it over `[0, 1]`; a side without one must be a point (a
/// three-sided patch's free side, the pin's degenerate curve that lies on no surface in
/// `corner_blend_4`), its cross tangent the cubic `t0, t0, t1, t1` between the two
/// neighbours' end tangents.
///
/// # Errors
///
/// [`MixedStep::FreeSideNotPoint`] for a side without support that is not a point;
/// [`MixedStep::FieldUndefined`] where a field has no normal; [`MixedStep::Table`].
pub(crate) fn pin_fill(
    sides: [&Crv; 4],
    on: [Option<(Arc<Surface>, Curve2)>; 4],
    fit: FieldFit,
    blend: FillBlend,
) -> Result<Srf, MixedStep> {
    pin_fill_with_fields(sides, on, fit, blend, [None, None, None, None])
}

/// [`pin_fill`] with optional caller-built cross-tangent fields (`[v=0, v=1, u=0, u=1]`), used
/// by smooth (G2/G3) 3x2 corners so the contact cross-tangent decays at the cross round's
/// geometric profile rate into `fv0` and side `v = 0` uses the Coons cubic Hermite blend
/// `H_0(u) = 1 - 3 u^2 + 2 u^3` (eliminating the `cos(pi u) - H_0(u)` S-wave residual).
pub(crate) fn pin_fill_with_fields(
    sides: [&Crv; 4],
    on: [Option<(Arc<Surface>, Curve2)>; 4],
    fit: FieldFit,
    blend: FillBlend,
    mut overrides: [Option<Crv>; 4],
) -> Result<Srf, MixedStep> {
    let [c0, c1, d0, d1] = sides;
    // each side's ends' neighbours: the v sides' fields run from d0's to d1's derivative,
    // the u sides' from c0's to c1's, at the side's own end parameter
    let ends = [(d0, d1, 0.0), (d0, d1, 1.0), (c0, c1, 0.0), (c0, c1, 1.0)];
    let unit_over = Extent1d::new(0.0, 1.0).ok_or(MixedStep::Table)?;
    // each side's opposite, whose knots the pin's compatible pair shares with it
    let opposite = [c1, c0, d1, d0];
    let has_override = overrides.each_ref().map(Option::is_some);
    let mut fields = Vec::with_capacity(4);
    for (idx, (((side, opposite), support), (from, to, at))) in sides
        .into_iter()
        .zip(opposite)
        .zip(on)
        .zip(ends)
        .enumerate()
    {
        if let Some(f) = overrides.get_mut(idx).and_then(Option::take) {
            fields.push(f);
            continue;
        }
        let (t0, t1) = (tangent(from, at)?, tangent(to, at)?);
        let f = if let Some((support, uv)) = support {
            let field =
                TangentField::new(uv, unit_over, support, t0, t1).map_err(|_| MixedStep::Table)?;
            let jet = |t: f64, toward: f64| {
                field
                    .fit_jet(t, toward)
                    .map_err(|_| MixedStep::FieldUndefined)
            };
            match fit {
                // the pin's fit over the boundary's knots (`tangent_field_curve`)
                FieldFit::PinKnots => fit_field(&field, &knots(side, opposite)?, TANGENCY_TOL)?,
                FieldFit::Even(pieces) => {
                    let mut f = Crv::default();
                    for i in 0..=pieces {
                        f.brk.push(i as f64 / pieces as f64);
                    }
                    for w in f.brk.clone().windows(2) {
                        let &[a, b] = w else { continue };
                        let ((pa, da), (pb, db)) = (jet(a, b)?, jet(b, a)?);
                        f.seg.push(hermite_piece((pa, da), (pb, db), b - a));
                    }
                    f
                }
            }
        } else {
            let p = algebra::project(algebra::eval(side, 0.0)?);
            let reach = 1e-9 * (1.0 + p.x.abs().max(p.y.abs()).max(p.z.abs()));
            let point = side
                .seg
                .iter()
                .flatten()
                .all(|&q| q[3] > 0.0 && algebra::project(q).distance(p) <= reach);
            if !point {
                return Err(MixedStep::FreeSideNotPoint);
            }
            Crv {
                brk: vec![0.0, 1.0],
                seg: vec![vec![
                    algebra::dir(t0),
                    algebra::dir(t0),
                    algebra::dir(t1),
                    algebra::dir(t1),
                ]],
            }
        };
        fields.push(f);
    }
    if blend == FillBlend::Homogeneous {
        return homogeneous(sides, &fields);
    }
    // each field's ends checked against its neighbours' derivatives there and rescaled
    // where either misses by more than the pin's tolerance (`sm_CreateCoonsSrf`'s
    // `mTol`, the corner's `SM_ZONE_TOL_3D` times its sides' largest box dimension); the
    // pin's warning where a field still misses has no reader, as the pin's caller reads
    // none
    if fit == FieldFit::PinKnots {
        let mtol = ZONE_TOL_3D * box_size(&sides)?;
        for (idx, (f, (from, to, at))) in fields.iter_mut().zip(ends).enumerate() {
            if has_override.get(idx).copied().unwrap_or(false) {
                continue;
            }
            match_cross_derivative(f, [tangent(from, at)?, tangent(to, at)?], mtol)?;
        }
    }
    // the corners as (side, end) pairs, as `coons_euclid` meets them: (v = 0, u = 0) and so on
    let corners = [
        [(0, 0), (2, 0)],
        [(0, 1), (3, 0)],
        [(1, 0), (2, 1)],
        [(1, 1), (3, 1)],
    ];
    // each field's derivative (its twist) at its ends moved to the mean of the two fields'
    // twists at each corner by the cubic Hermite derivative terms (`[0, d0 / 3, -d1 / 3, 0]`):
    // with both fields' twists the corner's, the mean-twist patch meets each field along its
    // side (measured on the circle among G2 rounds: the patch is the pin's to `5e-6`, row
    // `PF2327`)
    let mut shift = [[Vec3::splat(0.0); 2]; 4];
    for pair in corners {
        let twist = |(i, e): (usize, usize)| -> Result<Vec3, MixedStep> {
            let f = fields.get(i).ok_or(MixedStep::Table)?;
            let d = algebra::crv_deriv_at(f, e as f64, 1)?;
            Ok(Vec3::new(d[0], d[1], d[2]))
        };
        let [a, b] = pair;
        let (ta, tb) = (twist(a)?, twist(b)?);
        let mean = (ta + tb) * 0.5;
        for ((i, e), t) in [(a, ta), (b, tb)] {
            let slot = shift
                .get_mut(i)
                .and_then(|x| x.get_mut(e))
                .ok_or(MixedStep::Table)?;
            *slot = mean - t;
        }
    }
    for (f, [d0, d1]) in fields.iter_mut().zip(shift) {
        let hermite = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                algebra::dir(Vec3::splat(0.0)),
                algebra::dir(d0 * (1.0 / 3.0)),
                algebra::dir(d1 * (-1.0 / 3.0)),
                algebra::dir(Vec3::splat(0.0)),
            ]],
        };
        *f = algebra::sum(f, &hermite, 1.0, 1.0)?;
    }
    let [f0, f1, f2, f3] = fields.as_slice() else {
        return Err(MixedStep::Table);
    };
    algebra::coons_euclid([c0, c1, d0, d1], [f0, f1, f2, f3])
}

/// [`pin_fill`]'s homogeneous blend ([`FillBlend::Homogeneous`]): each ribbon `w F + lambda c`,
/// lambda running between the neighbours' end weight derivatives, its ends the neighbours'
/// homogeneous derivatives, so the patch takes the sides and stays positive; the twists the
/// mean of the two ribbons' ([`algebra::coons_mean`]).
fn homogeneous(sides: [&Crv; 4], fields: &[Crv]) -> Result<Srf, MixedStep> {
    let [c0, c1, d0, d1] = sides;
    let (c0, c1, d0, d1) = (
        weights_c1(c0)?,
        weights_c1(c1)?,
        weights_c1(d0)?,
        weights_c1(d1)?,
    );
    let (c0, c1, d0, d1) = (&c0, &c1, &d0, &d1);
    let sides = [c0, c1, d0, d1];
    let ends = [(d0, d1, 0.0), (d0, d1, 1.0), (c0, c1, 0.0), (c0, c1, 1.0)];
    let mut ribbons = Vec::with_capacity(4);
    for ((side, f), (from, to, at)) in sides.into_iter().zip(fields).zip(ends) {
        let (h0, h1) = (
            algebra::crv_deriv_at(from, at, 1)?,
            algebra::crv_deriv_at(to, at, 1)?,
        );
        let w = algebra::map(side, |q| [q[3], 0.0, 0.0, 0.0]);
        let lambda = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![[h0[3], 0.0, 0.0, 0.0], [h1[3], 0.0, 0.0, 0.0]]],
        };
        let mut r = algebra::sum(
            &algebra::times(&w, f)?,
            &algebra::times(&lambda, side)?,
            1.0,
            1.0,
        )?;
        if let Some(q) = r.seg.first_mut().and_then(|b| b.first_mut()) {
            *q = h0;
        }
        if let Some(q) = r.seg.last_mut().and_then(|b| b.last_mut()) {
            *q = h1;
        }
        ribbons.push(r);
    }
    let [r0, r1, r2, r3] = ribbons.as_slice() else {
        return Err(MixedStep::Table);
    };
    algebra::coons_mean([c0, c1, d0, d1], [r0, r1, r2, r3])
}

/// `c` in a homogeneous form that is C1 across its breaks wherever the curve is (row
/// `PF5935`): the same curve, by the same parameter, times a positive piecewise linear `s(t)`,
/// 1 at both ends, whose slope turns at each break `t_k` by `-s(t_k) J_k / w(t_k)`, `J_k` the
/// jump of the weight's derivative there.
///
/// A rational side in pieces, each normalised on its own (a net round's section in two
/// rational arcs, weight 1 at the join and its derivative there `+-0.61`), is C1 in space
/// but only C0 homogeneously: its homogeneous derivative jumps by `J_k (p, 1)`, along the
/// point. The homogeneous fill mixes that jump with the other sides' homogeneous terms, whose
/// points differ, so inside the patch the jump no longer lies along the point and the face
/// creases across the break (`Flaw::Crease`, a torus less a box with its corner rounded).
/// Times `s`, the jump of the homogeneous derivative is `(s J_k / w + s'(t_k+) - s'(t_k-)) w (p,
/// 1)`, zero by `s`'s turn. `s` is 1 at the ends, so the corners keep their homogeneous points,
/// and changes neither the curve nor its parameter; a side with no jump is returned as it is.
///
/// `s` cancels the weight's jumps only; the spatial part of the homogeneous derivative's jump
/// is `w` times the jump of the spatial derivative, nil only where the curve's speed is
/// continuous at the break (a common tangent direction alone leaves a speed jump), as the net
/// rounds' sections are (two arcs of one circle, one parameter).
///
/// # Errors
///
/// [`MixedStep::Table`] for a curve with a weight not positive at a break, an `s` not finite
/// or not positive at one (a singular solve), or a product whose weight's derivative still
/// jumps at a break past `1e-9` of its scale.
fn weights_c1(c: &Crv) -> Result<Crv, MixedStep> {
    let jumps = weight_jumps(c)?;
    if jumps.iter().all(|&(_, rho, _)| rho == 0.0) {
        return Ok(c.clone());
    }
    let (Some(&t0), Some(&t1)) = (c.brk.first(), c.brk.last()) else {
        return Err(MixedStep::Table);
    };
    // s(t) = 1 + s0 (t - t0) + sum_k j_k (t - t_k)+ with j_k = -s(t_k) rho_k, each value affine
    // in the start slope s0: (a, b) for a + b s0
    let mut turns: Vec<(f64, [f64; 2])> = Vec::with_capacity(jumps.len());
    let at = |t: f64, turns: &[(f64, [f64; 2])]| -> [f64; 2] {
        turns.iter().fold([1.0, t - t0], |[a, b], (tk, [ja, jb])| {
            let past = (t - tk).max(0.0);
            [a + ja * past, b + jb * past]
        })
    };
    for &(t, rho, _) in jumps.iter().filter(|j| j.1 != 0.0) {
        let [a, b] = at(t, &turns);
        turns.push((t, [-a * rho, -b * rho]));
    }
    // s(t1) = 1
    let [a, b] = at(t1, &turns);
    let s0 = (1.0 - a) / b;
    if !s0.is_finite() {
        return Err(MixedStep::Table);
    }
    let value = |t: f64| {
        let [a, b] = at(t, &turns);
        a + b * s0
    };
    let mut s = Crv {
        brk: c.brk.clone(),
        seg: Vec::with_capacity(c.seg.len()),
    };
    // s at the two ends exactly 1, so the adjacent sides' homogeneous corners agree
    let value = |t: f64| if t == t0 || t == t1 { 1.0 } else { value(t) };
    for w in c.brk.windows(2) {
        let &[lo, hi] = w else {
            return Err(MixedStep::Table);
        };
        let (slo, shi) = (value(lo), value(hi));
        if !(slo.is_finite() && shi.is_finite() && slo > 0.0 && shi > 0.0) {
            return Err(MixedStep::Table);
        }
        s.seg.push(vec![[slo, 0.0, 0.0, 0.0], [shi, 0.0, 0.0, 0.0]]);
    }
    let r = algebra::times(&s, c)?;
    // the residual: every break's weight derivative continuous to 1e-9 of its scale
    for (_, rho, scale) in weight_jumps(&r)? {
        if !(rho.is_finite() && scale.is_finite()) || rho.abs() > 1e-9 * scale {
            return Err(MixedStep::Table);
        }
    }
    Ok(r)
}

/// Each interior break `t_k` of `c` with the jump of the weight's derivative there over the
/// weight, `rho_k`, and that ratio's scale, `(|w'(t_k-)| + |w'(t_k+)|) / w(t_k)` plus one over
/// the shorter adjacent span ([`weights_c1`]).
///
/// # Errors
///
/// [`MixedStep::Table`] for a weight not positive (or not finite) at a break.
fn weight_jumps(c: &Crv) -> Result<Vec<(f64, f64, f64)>, MixedStep> {
    let d = algebra::deriv(c)?;
    let mut jumps = Vec::new();
    for k in 1..c.seg.len() {
        let (Some(&t), Some(&lo), Some(&hi), Some(left), Some(right), Some(at)) = (
            c.brk.get(k),
            c.brk.get(k - 1),
            c.brk.get(k + 1),
            d.seg.get(k - 1).and_then(|b| b.last()),
            d.seg.get(k).and_then(|b| b.first()),
            c.seg.get(k).and_then(|b| b.first()),
        ) else {
            return Err(MixedStep::Table);
        };
        if !(at[3] > 0.0 && at[3].is_finite()) {
            return Err(MixedStep::Table);
        }
        let rho = (right[3] - left[3]) / at[3];
        let scale = (left[3].abs() + right[3].abs()) / at[3] + 1.0 / (t - lo).min(hi - t);
        jumps.push((t, rho, scale));
    }
    Ok(jumps)
}

/// The Euclidean derivative of a rational curve or surface at the homogeneous point `h`
/// given its homogeneous derivative `dh`.
fn euclid(h: algebra::V4, dh: algebra::V4) -> Vec3 {
    let p = algebra::project(h);
    Vec3::new(
        (dh[0] - p.x * dh[3]) / h[3],
        (dh[1] - p.y * dh[3]) / h[3],
        (dh[2] - p.z * dh[3]) / h[3],
    )
}

/// The Euclidean tangent of `c` at `t`.
fn tangent(c: &Crv, t: f64) -> Result<Vec3, MixedStep> {
    Ok(euclid(
        algebra::eval(c, t)?,
        algebra::crv_deriv_at(c, t, 1)?,
    ))
}

/// The angle (radians) within which a net round `f`'s `S_u` at `uv` of its patch `srf` is
/// certified to lie along its definition's, the round's own (row `PF2843`), from the net's
/// certified bound `b`; `field` is the patch's homogeneous `S_u` there. `None` where no
/// certificate gives one: a face that is not a blend's net, a net not certified, past its
/// section's feet, coarsened, or not cubic along `u` (a walled net's quintic rows are fitted
/// to a position bound only).
///
/// On a cubic net (the Hermite net, and the revolution net, each a cubic Bézier piece per
/// span) the certificate of a span of width `h` (`super::net`'s step 5) holds the stored
/// homogeneous points `X`, weights `W` within `dX`, `dW` of the exact ones, the Hermite
/// remainder included, with `b = (dX + R dW) / w~`, `R` the exact control points' reach about
/// the span's centre over the whole span and `w~` the least stored weight. Their derivatives
/// in `u` are then within `6 dX / h` and `6 dW / h`: the stored-to-Hermite part is a cubic in
/// Bernstein form, `3 / h` times differences of control gaps, `6 / h` their largest; the
/// Hermite remainder's derivative is at most `sqrt(3) / 9 h^3 |q_4|`, `16 sqrt(3) / 9` (`< 6`)
/// times its `h^4 / 16 |q_4|` over `h`. The field modulo the point, `X' - N W'` (the
/// Euclidean `S_u` times `W`, what [`end_along`] turns), differs from the exact one by
/// `(eX' - N_c eW') - (N - N_c) W'`, so by at most `6 (dX + R dW) / h + b |W'| = b (6 w~ / h +
/// |W'|)`, and `w~ <= W` at any point of the span (a convex combination of its weights). The
/// angle is the arcsine of that over the field's length. The exact `S_u` at a foot is the
/// rail's tangent, in `T`'s tangent plane, so the net's leaves that plane, and an exact
/// rail's tangent, by no more.
fn held(
    f: &BlendFace,
    srf: &Srf,
    uv: [f64; 2],
    field: algebra::V4,
) -> Result<Option<f64>, MixedStep> {
    let Surface::Procedural(p) = &f.surface else {
        return Ok(None);
    };
    let (Definition::Blend(net), Some(NetProof::Certified { bound })) = (p.definition(), f.proof)
    else {
        return Ok(None);
    };
    if net.across().is_some() || net.base().removed() != 0.0 || srf.du != 3 || !bound.is_finite() {
        return Ok(None);
    }
    let Some(h) = srf
        .ub
        .iter()
        .zip(srf.ub.iter().skip(1))
        .find(|&(&lo, &hi)| lo <= uv[0] && uv[0] <= hi)
        .map(|(lo, hi)| hi - lo)
        .filter(|&h| h > 0.0)
    else {
        return Err(MixedStep::Table);
    };
    let at = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![[uv[0], uv[1], 0.0, 1.0]; 2]],
    };
    let q = algebra::eval(&algebra::compose(srf, &at)?, 0.0)?;
    let k = field[3] / q[3];
    let own = Vec3::new(
        field[0] - k * q[0],
        field[1] - k * q[1],
        field[2] - k * q[2],
    );
    Ok(Some(turn_within(bound, h, q[3], field[3], own.length())))
}

/// The angle [`held`] gives: `asin(b (6 W / h + |W'|) / |D|)`, a quarter turn where that is
/// not below 1 (or not finite: no bound).
fn turn_within(b: f64, h: f64, w: f64, dw: f64, own: f64) -> f64 {
    let s = b * (6.0 * w.abs() / h + dw.abs()) / own;
    if s < 1.0 {
        fmath::asin(s)
    } else {
        core::f64::consts::FRAC_PI_2
    }
}

/// The transversal field `dir` of the side `c` (both over `[0, 1]`) with its value at end `e`
/// turned onto `along`, the tangent there of the neighbouring side (row `PF2738`). Taken
/// modulo `c` (a ribbon `alpha c + beta c' + gamma D` sees `D` only so), the field's direction
/// there `D - (D_w / c_w) c` keeps its length and sense and is turned onto `along`; the change
/// `delta` is added as `delta h(u)` with `h` the cubic `3u^2 - 2u^3` from that end (`1 - h` at
/// `u = 0`): 0 with zero derivative at the other end, zero derivative at this one, so the
/// field's other end and both ends' derivatives (the twists' `D'`) are as they were. Along
/// the side the field moves by at most `|delta|`, the angle it is turned through.
///
/// # Errors
///
/// [`MixedStep::FieldUndefined`] where there is no tangent or no field there (modulo `c`, to
/// the rounding of its terms), or one that is not finite;
/// [`MixedStep::SideLeavesTangentPlane`] where the field there is square to `along`: it does
/// not lie near the neighbour's tangent at all; and where it would be turned
/// through more than `cap` radians (row `PF2843`, the angle [`held`] certifies), the net's
/// field not along the neighbour's tangent to its own accuracy; [`MixedStep::Table`] for a
/// field not over `[0, 1]`.
fn end_along(c: &Crv, dir: &Crv, e: usize, along: Vec3, cap: f64) -> Result<Crv, MixedStep> {
    if dir.brk.first() != Some(&0.0) || dir.brk.last() != Some(&1.0) {
        return Err(MixedStep::Table);
    }
    let t = e as f64;
    let (p, d) = (algebra::eval(c, t)?, algebra::eval(dir, t)?);
    let k = d[3] / p[3];
    let own = Vec3::new(d[0] - k * p[0], d[1] - k * p[1], d[2] - k * p[2]);
    let along = unit(along).ok_or(MixedStep::FieldUndefined)?;
    let s = own.dot(along);
    let size = |q: algebra::V4| Vec3::new(q[0], q[1], q[2]).length();
    // `d - k p`'s rounding, three operations on terms of these sizes
    let rounding = 3.0 * f64::EPSILON * (size(d) + k.abs() * size(p));
    if !s.is_finite() || own.length().is_nan() || own.length() <= rounding {
        return Err(MixedStep::FieldUndefined);
    }
    if s == 0.0 {
        return Err(MixedStep::SideLeavesTangentPlane);
    }
    // the angle turned through, `atan2(|D x a|, |D . a|)` (sense kept)
    let turn = fmath::atan2(own.cross(along).length(), s.abs());
    if turn.is_nan() || cap.is_nan() {
        return Err(MixedStep::FieldUndefined);
    }
    if turn > cap {
        return Err(MixedStep::SideLeavesTangentPlane);
    }
    let delta = algebra::dir(along * (own.length() * s.signum()) - own);
    let zero = algebra::dir(Vec3::splat(0.0));
    let step = if e == 0 {
        vec![delta, delta, zero, zero]
    } else {
        vec![zero, zero, delta, delta]
    };
    algebra::sum(
        dir,
        &Crv {
            brk: vec![0.0, 1.0],
            seg: vec![step],
        },
        1.0,
        1.0,
    )
}

/// The polynomial uv curve over `[0, 1]` with Bezier control points `pts` (`None` for fewer
/// than two).
fn uv_curve(pts: &[[f64; 2]]) -> Option<Curve2> {
    let p = pts.len().checked_sub(1).filter(|&p| p > 0)?;
    let knots: Vec<f64> = std::iter::repeat_n(0.0, p + 1)
        .chain(std::iter::repeat_n(1.0, p + 1))
        .collect();
    let knots = KnotVector::new(p, knots).ok()?;
    NurbsCurve::new(knots, pts.to_vec(), None)
        .ok()
        .map(|c| Curve2::Nurbs(Arc::new(c)))
}

/// The crossing of two rails on their shared face nearest `vp`, inside both runs (the pin's
/// `CalcRailIntRail`, the `RailXRail` vertex): a line with a line or a circle in closed form;
/// a NURBS rail (a net round's, row `PF1717`) with the other by [`Curve::meetings`] over both
/// runs within `tol`. `None` where they do not cross there.
pub(super) fn crossing(
    a: &(Curve, Extent1d),
    b: &(Curve, Extent1d),
    vp: Point3,
    tol: f64,
) -> Option<Point3> {
    let near = |p: &Point3, q: &Point3| p.distance(vp).total_cmp(&q.distance(vp));
    let hits = match (&a.0, &b.0) {
        (Curve::Line(_) | Curve::Circle(_), Curve::Line(l)) => {
            on_line(&a.0, l.origin(), unit(l.direction())?, tol)
        }
        (Curve::Line(l), Curve::Circle(_)) => on_line(&b.0, l.origin(), unit(l.direction())?, tol),
        // the meetings are asked over both runs: each is inside them
        _ => {
            let met =
                a.0.meetings(a.1, &b.0, b.1, tol, &mut Budget::unlimited(), &Stop::new())
                    .ok()?;
            return met
                .meets
                .iter()
                .filter_map(|m| match m {
                    Meeting::Point { t, .. } => Some(a.0.point(t[0])),
                    Meeting::Overlap { .. } => None,
                })
                .min_by(near);
        }
    };
    hits.into_iter()
        .filter(|&p| inside(a, p, tol) && inside(b, p, tol))
        .min_by(near)
}

/// The pin's rail-rail interpolation on a plane ([`crate::open_end::interpolant`]) from
/// `start` leaving along `ds` to `end` arriving along `de`, as Bezier control points and
/// weights (end weights 1); `None` where the pin's refuses.
fn interpolant(start: Point2, end: Point2, ds: Vec2, de: Vec2) -> Option<(Vec<Point2>, Vec<f64>)> {
    match crate::open_end::interpolant(start, end, ds, de)? {
        Interpolant::Line => Some((vec![start, end], vec![1.0, 1.0])),
        Interpolant::Bezier { points, weights } => {
            let w = weights.unwrap_or_else(|| vec![1.0; points.len()]);
            Some((points, w))
        }
    }
}

/// The Bezier control points of the numerator of the derivative of the rational Bezier
/// curve with points `p` and weights `w`: the hodograph where every weight is 1, and for a
/// conic with end weights 1 and middle weight `m` the quadratic `2m (P1 - P0)`, `P2 - P0`,
/// `2m (P2 - P1)` (`(P' w - P w')`, whose cubic terms cancel). `None` for another rational
/// curve.
fn tangent_numerator(p: &[Point3], w: &[f64]) -> Option<Vec<Vec3>> {
    if w.iter().all(|&x| x == 1.0) {
        let d = p.len().checked_sub(1)? as f64;
        return Some(
            p.iter()
                .zip(p.iter().skip(1))
                .map(|(&a, &b)| (b - a) * d)
                .collect(),
        );
    }
    let (&[p0, p1, p2], &[1.0, m, 1.0]) = (p, w) else {
        return None;
    };
    Some(vec![(p1 - p0) * (2.0 * m), p2 - p0, (p2 - p1) * (2.0 * m)])
}

/// The mate of `from` on the round's other rail `rail`, the pin's `calc_mate_geom` (the
/// other contact of the ball's section through `from`, `tsect_pnt().uv_pos` of the other
/// rail), and the rail's direction there: a cylinder round's section is its plane square to
/// its axis, met by a straight rail along the axis; a torus round's is its meridian through
/// `from`, met by a rail that is a circle about the torus's axis (row `PF1664`). Closed form.
/// `None` for another round or rail, or a rail square to the section's normal.
fn section_mate(round: &Surface, rail: &Curve, from: Point3, tol: f64) -> Option<(Point3, Vec3)> {
    match (round, rail) {
        (Surface::Cylinder(cyl), Curve::Line(line)) => {
            let (o, z) = (cyl.frame().origin(), cyl.frame().z().as_vec());
            let (q, d) = (line.origin(), line.direction());
            let dz = d.dot(z);
            if dz.is_nan() || dz.abs() <= 1e-9 * d.length() {
                return None;
            }
            Some((q + d * ((from - o).dot(z) - (q - o).dot(z)) / dz, d))
        }
        (Surface::Torus(tor), Curve::Circle(c)) => {
            let (o, z) = (tor.frame().origin(), tor.frame().z().as_vec());
            let (co, cz) = (c.frame().origin(), c.frame().z().as_vec());
            // the rail about the torus's axis: its normal the axis, its centre on it
            let off = co - o;
            if 1.0 - cz.dot(z).abs() > 1e-9 || (off - z * off.dot(z)).length() > tol {
                return None;
            }
            let d = from - o;
            let radial = unit(d - z * d.dot(z))?;
            Some((co + radial * c.radius().mm(), z.cross(radial)))
        }
        _ => None,
    }
}

/// The mate on `T` of `from` on a net round `f` (row `PF1717`), the pin's `calc_mate_geom`
/// (the other contact of the ball's section through `from`, `tsect_pnt().uv_pos`): the
/// round's rails are by the spine parameter, so the section through `from` (on the rail on
/// face `from.0`) meets the rail on `top` at the same parameter; the rail's direction there.
/// `None` where `from` is not within `tol` of its rail's run, or the parameter is outside
/// the rail on `top`'s run by more than `tol` at its end.
fn net_mate(
    f: &BlendFace,
    from: (FaceId, Point3),
    top: FaceId,
    tol: f64,
) -> Option<(Point3, Vec3)> {
    let on = f.rails.iter().find(|r| r.face == from.0)?;
    let t = rail_param(on, from.1, tol)?;
    let r = f.rails.iter().find(|r| r.face == top)?;
    let p = r.curve.point(t);
    let ends = [r.over.min(), r.over.max()];
    if !(r.over.contains_value(t, 0.0) || ends.iter().any(|&e| r.curve.point(e).distance(p) <= tol))
    {
        return None;
    }
    let d = r.curve.jet::<1>(t, Approach::Above).d[0];
    Some((p, d))
}

/// The spine parameter of `p` on the rail `r` (its curve inverted over its run, which may be
/// a NURBS curve: [`Curve::invert_within`]); `None` where `p` is farther than `tol` from it.
fn rail_param(r: &FaceRail, p: Point3, tol: f64) -> Option<f64> {
    let foot = r
        .curve
        .invert_within(p, Some(&r.over), &mut Budget::unlimited(), &Stop::new())
        .ok()?;
    let foot = foot.foot();
    (foot.distance <= tol).then_some(foot.at)
}

/// Where a net round's side for the corner ends ([`net_patch`]).
#[derive(Clone, Copy)]
pub(crate) enum NetEnd {
    /// At this point of the rail on this face, its rail parameter found by inversion.
    At(FaceId, Point3),
    /// At the mate of the side's start on the rail on this face: that rail's point at the
    /// start's own rail parameter (a section's two ends, [`net_mate`]), not inverted again,
    /// so both ends hold the one station to the bit and the side is the net's section
    /// there. The point is the mate's, which an analytic round reads.
    Mate(FaceId, Point3),
}

impl NetEnd {
    const fn point(self) -> Point3 {
        match self {
            Self::At(_, p) | Self::Mate(_, p) => p,
        }
    }
}

/// A net round's patch for the corner's sides (row `PF1717`): its net (a blend face's
/// placed net, or a NURBS face) over the knot spans that hold the ends `from` and `to` in `u`
/// (the spine parameter), whole in `v` (the section), with each end's `uv` (its rail's
/// parameter on the rail's pcurve, the line `v = const`: `from`'s and an [`NetEnd::At`] end's
/// by inversion, a [`NetEnd::Mate`] end's `from`'s own). `None` where an end is on no rail of
/// `f`, or the net is not a clamped one.
///
/// A mate's parameter is not found by inverting its point again (PF2388): that lands within
/// rounding of the start's, but where it is not the same to the bit the side is no longer a
/// constant-`u` line ([`in_params`]), and its image and the corner face built from it differ
/// (`a_concave_nxn_corner_with_a_rail_leaving_past_it_on_a_cylinder_is_the_rolled_ball`: one
/// corner face of four mirror images had area 4.84454438 for the others' 4.84400619).
pub(crate) fn net_patch(
    f: &BlendFace,
    from: (FaceId, Point3),
    to: NetEnd,
    tol: f64,
) -> Option<(Srf, [f64; 2], [f64; 2])> {
    let net: &NurbsSurface<3> = match &f.surface {
        Surface::Procedural(p) => p.net(),
        Surface::Nurbs(n) => n,
        _ => return None,
    };
    let at = |face: FaceId, t: f64| -> Option<[f64; 2]> {
        let r = f.rails.iter().find(|r| r.face == face)?;
        let q = r.on_blend.point(t);
        Some([q.x, q.y])
    };
    let param = |(face, p): (FaceId, Point3)| -> Option<f64> {
        rail_param(f.rails.iter().find(|r| r.face == face)?, p, tol)
    };
    let t0 = param(from)?;
    let p0 = at(from.0, t0)?;
    let p1 = match to {
        NetEnd::At(face, p) => at(face, param((face, p))?)?,
        NetEnd::Mate(face, _) => at(face, t0)?,
    };
    let (lo, hi) = (p0[0].min(p1[0]), p0[0].max(p1[0]));
    let knots: Vec<f64> = net
        .knot_vector(ParamAxis::U)
        .breakpoints()
        .map(|(k, _)| k)
        .collect();
    let a = knots
        .iter()
        .copied()
        .filter(|&k| k <= lo)
        .fold(f64::NAN, f64::max);
    let b = knots
        .iter()
        .copied()
        .filter(|&k| k >= hi && k > a)
        .fold(f64::NAN, f64::min);
    let d = net.domain();
    let window = Extent2d::from_intervals(Extent1d::new(a, b)?, d.y_interval());
    let piece = net.restrict(&window).ok()?;
    let srf = algebra::srf_from_nurbs(&piece).ok()?;
    Some((srf, p0, p1))
}

/// `T`'s chart, where the side on `T` is built: a plane's frame, a surface of revolution's
/// local chart ([`TurnChart`], row `PF1664`), or a NURBS surface's own parameters
/// ([`OwnChart`], row `PF1987`).
enum TChart {
    Plane(scx_surface::Plane),
    Turn(TurnChart),
    Own(OwnChart),
}

impl TChart {
    /// The chart point of `p` on `T`; `None` for an [`OwnChart`] point it was not built at.
    fn chart(&self, p: Point3) -> Option<Point2> {
        match self {
            Self::Plane(pl) => {
                let d = p - pl.frame().origin();
                Some(Point2::new(d.dot(*pl.frame().x()), d.dot(*pl.frame().y())))
            }
            Self::Turn(c) => Some(c.chart(p)),
            Self::Own(c) => c.chart(p),
        }
    }

    /// The chart direction of the tangent `d` of `T` at `at`; `None` where an
    /// [`OwnChart`]'s partials there are not read or are parallel.
    fn flat(&self, at: Point3, d: Vec3) -> Option<Vec2> {
        match self {
            Self::Plane(pl) => Some(Vec2::new(d.dot(*pl.frame().x()), d.dot(*pl.frame().y()))),
            Self::Turn(c) => Some(c.flat(at, d)),
            Self::Own(c) => c.flat(at, d),
        }
    }
}

/// A NURBS `T`'s own parameters as its chart (row `PF1987`): the pin's route in
/// `calc_rail_rail_interpolation_with_solvers` on a face that is not a plane, both ends
/// `Mate` vertices, where the side is interpolated in the face's `(u, v)` from the mates'
/// parameters along the rails' directions there. The pin then lifts that curve by a fit,
/// reparametrises it by arc length and drops it back onto the face; here it is composed
/// with the surface's Bezier patches exactly ([`side_on`]), so it lies on `T` (the same
/// curve, up to the pin's fit). Built at the points it charts (the mates and `V`), each
/// `T`'s certified foot within `tol`. `metric` weighs the transversal field's two terms by
/// the partials' lengths at `V` ([`side_on`]): a NURBS surface's parameters may be far from
/// square (a wall's profile parameter over 11 mm, its height over 12), and the field taken
/// with the bare chart normal then grows a hundredfold along the side, which folds the
/// corner patch.
struct OwnChart {
    surface: Surface,
    srf: Srf,
    at: Vec<(Point3, Point2)>,
    metric: [f64; 2],
    /// A procedural `T`'s window ([`OwnChart::procedural`]): the box of `T`'s parameters
    /// its image is read over.
    window: Option<Extent2d>,
}

/// The aim of a procedural `T`'s image over a corner's window ([`OwnChart::procedural`]),
/// times the corner's size `1 + max |x|`: the patch's first-order conditions hold its partials
/// to `1e-9` of the size, which an image a thousand times nearer keeps; far inside any
/// resolution's tolerance.
const T_FIT_AIM: f64 = 1e-12;

impl OwnChart {
    /// The chart of the NURBS surface `t` at `pts`. `None` for another surface, a surface
    /// whose patches are not read ([`algebra::srf_from_nurbs`]), or a point whose foot on `t`
    /// is not found within `tol`.
    fn new(t: &Surface, pts: &[Point3], tol: f64) -> Option<Self> {
        let Surface::Nurbs(n) = t else {
            return None;
        };
        let srf = algebra::srf_from_nurbs(n).ok()?;
        let mut at = Vec::with_capacity(pts.len());
        for &p in pts {
            let foot = t
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .ok()?
                .into_foot();
            if foot.distance.is_nan() || foot.distance > tol {
                return None;
            }
            at.push((p, foot.at));
        }
        let &(_, last) = at.last()?;
        let j = t.jet::<1>(last, [Approach::Above; 2]);
        let (lu, lv) = (j.get(1, 0)?.length(), j.get(0, 1)?.length());
        let metric = [lv / lu, lu / lv];
        metric
            .iter()
            .all(|m| m.is_finite() && *m > 0.0)
            .then_some(Self {
                surface: t.clone(),
                srf,
                at,
                metric,
                window: None,
            })
    }

    /// A procedural `T`'s chart (row `PF2045`): its own parameters, as [`OwnChart::new`]'s,
    /// read through its definition's NURBS image at the same uv over a window about `pts`
    /// ([`scx_surface::Procedural::fit_over`]: the exact image where there is one, else a fit
    /// certified within [`T_FIT_AIM`] of the points' size). The window is the box of the
    /// points' parameters on `T` (each foot within `tol`), widened by its own extent each way
    /// within `T`'s net's box; the side, the interpolant between two of them, is checked to
    /// stay in it ([`OwnChart::holds`]). The side's pcurve is exact on `T` and its curve, the
    /// image's along it, within the fit's bound of `T`. `None` where a foot is not found or
    /// `T` has no such image (a fit stopping past its aim).
    fn procedural(t: &Surface, pts: &[Point3], tol: f64) -> Option<Self> {
        let Surface::Procedural(q) = t else {
            return None;
        };
        let mut uv = Vec::with_capacity(pts.len());
        for &p in pts {
            let foot = t
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .ok()?
                .into_foot();
            if foot.distance.is_nan() || foot.distance > tol {
                return None;
            }
            uv.push(foot.at);
        }
        let have = q.net().domain();
        let widened = |lo: f64, hi: f64, have: Extent1d| {
            let pad = hi - lo;
            Extent1d::new((lo - pad).max(have.min()), (hi + pad).min(have.max()))
        };
        let (u0, u1) = uv
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                (a.min(p.x), b.max(p.x))
            });
        let (v0, v1) = uv
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                (a.min(p.y), b.max(p.y))
            });
        let window = Extent2d::from_intervals(
            widened(u0, u1, have.x_interval())?,
            widened(v0, v1, have.y_interval())?,
        );
        let size = 1.0
            + pts
                .iter()
                .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
                .fold(0.0, f64::max);
        let (image, _bound) = q.fit_over(&window, T_FIT_AIM * size).ok()?;
        let mut chart = Self::new(&Surface::Nurbs(Arc::new(image)), pts, tol)?;
        chart.window = Some(window);
        Some(chart)
    }

    /// Whether `side` lies in the window a procedural `T`'s image is read over (its control
    /// points do: the weights are positive), always for a NURBS `T`.
    fn holds(&self, side: &TSide) -> bool {
        let Some(w) = self.window else {
            return true;
        };
        side.pieces.iter().flat_map(|(p, _)| p).all(|q| {
            w.x_interval().contains_value(q.x, 0.0) && w.y_interval().contains_value(q.y, 0.0)
        })
    }

    /// The parameters of `p`, one of the points the chart was built at.
    fn chart(&self, p: Point3) -> Option<Point2> {
        self.at.iter().find(|(q, _)| *q == p).map(|&(_, uv)| uv)
    }

    /// `d` in `T`'s parameters at `at` (the pin's rail uv derivative, by direction): the
    /// least-squares `(a, b)` with `a S_u + b S_v` nearest `d` ([`crate::open_end::dropped`]).
    fn flat(&self, at: Point3, d: Vec3) -> Option<Vec2> {
        crate::open_end::dropped(&self.surface, self.chart(at)?, d)
    }
}

/// A meridian of a surface of revolution `T` in its `(radius, height)` half-plane, as the
/// chart's `v` reads it (row `PF1664`).
#[derive(Debug, Clone, Copy)]
enum Meridian {
    /// A line, `(rho0 + v cr, zeta0 + v cz)` with `(cr, cz)` a unit vector, `v` its arc
    /// length: a cylinder (`cr = 0`, `cz = 1`, `rho0` its radius, `zeta0 = 0`, so `v` is
    /// the height) or a cone (`(cr, cz)` its half-angle's sine and cosine).
    Line {
        rho0: f64,
        zeta0: f64,
        cr: f64,
        cz: f64,
    },
    /// A circle of radius `a` about `(rc, zc)`, at angle `phi` the point
    /// `(rc + a cos phi, zc + a sin phi)`: a sphere (`rc = 0`) or a torus (`rc` its major
    /// radius, `a` its minor). `v` runs the rational arc over an angle window about `mid`
    /// (`tan((phi - mid) / 2) = tan(h / 2) (2 v / l)`, `l = 4 a tan(h / 2)`), scaled to arc
    /// length at its middle, as `u` is about the axis.
    Arc {
        rc: f64,
        zc: f64,
        a: f64,
        mid: f64,
        tan_half: f64,
        len: f64,
    },
}

impl Meridian {
    /// `v` of the meridian point `(rho, zeta)`.
    fn v(&self, rho: f64, zeta: f64) -> f64 {
        match *self {
            Self::Line {
                rho0,
                zeta0,
                cr,
                cz,
            } => (rho - rho0) * cr + (zeta - zeta0) * cz,
            Self::Arc {
                rc,
                zc,
                mid,
                tan_half,
                len,
                ..
            } => {
                0.5 * len
                    * fmath::tan(0.5 * (carried(fmath::atan2(zeta - zc, rho - rc), mid) - mid))
                    / tan_half
            }
        }
    }

    /// The radius at the meridian point `(rho, zeta)` as the meridian gives it, and the unit
    /// tangent there along `v` as `(radial, axial)` parts with `|S_v|`, the rate of arc
    /// length in `v`.
    fn at(&self, rho: f64, zeta: f64) -> (f64, f64, f64, f64) {
        match *self {
            Self::Line { rho0, cr, cz, .. } => (rho0 + self.v(rho, zeta) * cr, cr, cz, 1.0),
            Self::Arc {
                rc,
                zc,
                a,
                mid,
                tan_half,
                len,
            } => {
                let phi = carried(fmath::atan2(zeta - zc, rho - rc), mid);
                let w = fmath::tan(0.5 * (phi - mid));
                let rate = a * 4.0 * tan_half / (len * (1.0 + w * w));
                (
                    rc + a * fmath::cos(phi),
                    -fmath::sin(phi),
                    fmath::cos(phi),
                    rate,
                )
            }
        }
    }
}

/// `angle` carried by whole turns to within a half turn of `near`.
fn carried(angle: f64, near: f64) -> f64 {
    let turn = 2.0 * core::f64::consts::PI;
    angle + turn * ((near - angle) / turn).round()
}

/// A curved `T`'s local chart (row `PF1664`): `T` a surface of revolution (a cylinder, cone,
/// sphere or torus), one exact rational Bezier patch, `u` the rational quarter-or-less arc
/// about the axis over an angle window holding the corner's points, `v` along the meridian
/// ([`Meridian`]: a line's arc length, or a circle's rational arc over its own window). `u`
/// is scaled to arc length at the window's middle (the arc over `[-l/2, l/2]` about the
/// middle angle `m`, half sweep `h`, has `tan((angle - m) / 2) = tan(h / 2) (2 u / l)`,
/// `l = 4 rho tan(h / 2)`, `rho` the radius at the middle of the `v` window), so the chart
/// is an isometry at its middle and the plane's construction is its limit as the radii
/// grow. The pin builds the side in the face's NURB parameters (its revolve's) and lifts it
/// by a fit; here the side in this chart is composed with the patch exactly, so it lies on
/// `T` (a different, equally tangent curve: only the corner face's interior differs). The
/// patch is the revolve of the meridian's rational Bezier by the arc's, so it is exact for
/// each kind.
struct TurnChart {
    o: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    meridian: Meridian,
    mid: f64,
    tan_half: f64,
    len: f64,
    srf: Srf,
}

impl TurnChart {
    /// The chart of `T`, a cylinder, cone, sphere or torus, over the angles and meridian
    /// places of `pts`, each window padded by half its width (the angles also by `0.05`, as
    /// [`round_patch`]'s torus; a line meridian by the radius at its middle). `None` for
    /// another surface, where an angle window reaches a quarter turn, or where a line
    /// meridian's window reaches the axis.
    fn new(t: &Surface, pts: &[Point3]) -> Option<Self> {
        let turn = 2.0 * core::f64::consts::PI;
        let (f, line) = match t {
            Surface::Cylinder(c) => (c.frame(), Some((c.radius().mm(), 0.0, 0.0, 1.0))),
            Surface::Cone(c) => {
                let a = c.half_angle();
                (
                    c.frame(),
                    Some((c.radius().mm(), 0.0, fmath::sin(a), fmath::cos(a))),
                )
            }
            Surface::Sphere(s) => (s.frame(), None),
            Surface::Torus(s) => (s.frame(), None),
            _ => return None,
        };
        let (o, x, y, z) = (f.origin(), f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
        let first = *pts.first()?;
        let angle = |p: Point3| {
            let d = p - o;
            fmath::atan2(d.dot(y), d.dot(x))
        };
        let a_first = angle(first);
        let polar = |p: Point3| {
            let d = p - o;
            let zeta = d.dot(z);
            ((d - z * zeta).length(), zeta)
        };
        let window = |vals: &mut dyn Iterator<Item = f64>| {
            vals.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| {
                (a.min(v), b.max(v))
            })
        };
        let (a0, a1) = window(&mut pts.iter().map(|&p| carried(angle(p), a_first)));
        let pad = 0.5 * (a1 - a0) + 0.05;
        let (p0, p1) = (a0 - pad, a1 + pad);
        let half = 0.5 * (p1 - p0);
        if !(half > 0.0 && half < 0.25 * turn) {
            return None;
        }
        let mid = 0.5 * (p0 + p1);
        let tan_half = fmath::tan(0.5 * half);
        let ch = fmath::cos(half);
        // the meridian, its window and its rational Bezier (points (rho, zeta), weights)
        let (meridian, vb, cols, rho_mid) = if let Some((rho0, zeta0, cr, cz)) = line {
            let m = Meridian::Line {
                rho0,
                zeta0,
                cr,
                cz,
            };
            let (v0, v1) = window(&mut pts.iter().map(|&p| {
                let (rho, zeta) = polar(p);
                m.v(rho, zeta)
            }));
            let rho_at = |v: f64| rho0 + v * cr;
            let rho_mid = rho_at(0.5 * (v0 + v1));
            let vpad = 0.5 * (v1 - v0) + rho_mid;
            let (v0, v1) = (v0 - vpad, v1 + vpad);
            if !(rho_at(v0) > 0.0 && rho_at(v1) > 0.0) {
                return None;
            }
            let col = |v: f64| (rho_at(v), zeta0 + v * cz, 1.0);
            (m, vec![v0, v1], vec![col(v0), col(v1)], rho_mid)
        } else {
            let (rc, a) = match t {
                Surface::Torus(s) => (s.major().mm(), s.minor().mm()),
                Surface::Sphere(s) => (0.0, s.radius().mm()),
                _ => return None,
            };
            let phi = |p: Point3| {
                let (rho, zeta) = polar(p);
                fmath::atan2(zeta, rho - rc)
            };
            let phi_first = phi(first);
            let (f0, f1) = window(&mut pts.iter().map(|&p| carried(phi(p), phi_first)));
            let fpad = 0.5 * (f1 - f0) + 0.05;
            let (f0, f1) = (f0 - fpad, f1 + fpad);
            let fhalf = 0.5 * (f1 - f0);
            if !(fhalf > 0.0 && fhalf < 0.25 * turn) {
                return None;
            }
            let fmid = 0.5 * (f0 + f1);
            let ftan = fmath::tan(0.5 * fhalf);
            let flen = 4.0 * a * ftan;
            let fch = fmath::cos(fhalf);
            let col = |p: f64, s: f64| (rc + a * fmath::cos(p) / s, a * fmath::sin(p) / s, s);
            (
                Meridian::Arc {
                    rc,
                    zc: 0.0,
                    a,
                    mid: fmid,
                    tan_half: ftan,
                    len: flen,
                },
                vec![-0.5 * flen, 0.5 * flen],
                vec![col(f0, 1.0), col(fmid, fch), col(f1, 1.0)],
                rc + a * fmath::cos(fmid),
            )
        };
        let len = 4.0 * rho_mid * tan_half;
        let dir = |ang: f64| x * fmath::cos(ang) + y * fmath::sin(ang);
        let mut p = Vec::with_capacity(3 * cols.len());
        for (ang, scale) in [(p0, 1.0), (mid, ch), (p1, 1.0)] {
            for &(rho, zeta, w) in &cols {
                p.push(algebra::point(
                    o + dir(ang) * (rho / scale) + z * zeta,
                    scale * w,
                ));
            }
        }
        let srf = Srf {
            du: 2,
            dv: cols.len() - 1,
            ub: vec![-0.5 * len, 0.5 * len],
            vb,
            p: vec![p],
        };
        (len > 0.0 && len.is_finite()).then_some(Self {
            o,
            x,
            y,
            z,
            meridian,
            mid,
            tan_half,
            len,
            srf,
        })
    }

    /// `p`'s angle about the axis carried to the window, `tan((angle - m) / 2)`, and its
    /// meridian point `(rho, zeta)`.
    fn polar(&self, p: Point3) -> (f64, f64, f64, f64) {
        let d = p - self.o;
        let a = carried(fmath::atan2(d.dot(self.y), d.dot(self.x)), self.mid);
        let zeta = d.dot(self.z);
        (
            a,
            fmath::tan(0.5 * (a - self.mid)),
            (d - self.z * zeta).length(),
            zeta,
        )
    }

    fn chart(&self, p: Point3) -> Point2 {
        let (_, w, rho, zeta) = self.polar(p);
        Point2::new(
            0.5 * self.len * w / self.tan_half,
            self.meridian.v(rho, zeta),
        )
    }

    /// The chart direction of `d` at `at`: `S_u` is the parallel's tangent times
    /// `rho d(angle)/du`, `d(angle)/du = 4 tan(h / 2) / (l (1 + w^2))`, `S_v` the meridian's
    /// tangent times its rate ([`Meridian::at`]); the two are square.
    fn flat(&self, at: Point3, d: Vec3) -> Vec2 {
        let (a, w, rho, zeta) = self.polar(at);
        let (c, s) = (fmath::cos(a), fmath::sin(a));
        let along = self.y * c - self.x * s;
        let (r, radial, axial, rate_v) = self.meridian.at(rho, zeta);
        let rate = r * 4.0 * self.tan_half / (self.len * (1.0 + w * w));
        let sv = (self.x * c + self.y * s) * radial + self.z * axial;
        Vec2::new(d.dot(along) / rate, d.dot(sv) / rate_v)
    }
}

/// The side on `T` and its transversal field in `T`: the chart side `side` composed with
/// the patch `srf` (exact; a [`TurnChart`]'s or an [`OwnChart`]'s, one implementation), end
/// weights 1, and the patch's homogeneous partials along it combined by the side's chart
/// normal, `cu S_u (-v') + cv S_v u'` (`u'`, `v'` the numerator
/// of the chart side's derivative): in `T`'s tangent span in R^4 and across the side
/// (square to it where the chart is an isometry; the patch's first-order solve takes any
/// transversal field of even size). `[cu, cv]` is `[1, 1]` on a [`TurnChart`], isometric at
/// its middle; an [`OwnChart`]'s `metric`, the chart rescaled to square at `V`.
fn side_on(srf: &Srf, side: &TSide, [cu, cv]: [f64; 2]) -> Result<(Crv, Crv), MixedStep> {
    let pc = Crv {
        brk: side.brk.clone(),
        seg: side
            .pieces
            .iter()
            .map(|(p, w)| {
                p.iter()
                    .zip(w)
                    .map(|(q, &wi)| [q.x * wi, q.y * wi, 0.0, wi])
                    .collect()
            })
            .collect(),
    };
    let c = algebra::unit_weights(&algebra::compose(srf, &pc)?)?;
    let su = algebra::srf_transpose(&algebra::srf_deriv_v(&algebra::srf_transpose(srf)?)?)?;
    let sv = algebra::srf_deriv_v(srf)?;
    let (a, b) = (algebra::compose(&su, &pc)?, algebra::compose(&sv, &pc)?);
    let (mut nu, mut nv) = (
        Crv {
            brk: side.brk.clone(),
            seg: Vec::new(),
        },
        Crv {
            brk: side.brk.clone(),
            seg: Vec::new(),
        },
    );
    for (p, w) in &side.pieces {
        let p: Vec<Point3> = p.iter().map(|q| Point3::new(q.x, q.y, 0.0)).collect();
        let d = tangent_numerator(&p, w).ok_or(MixedStep::Table)?;
        nu.seg
            .push(d.iter().map(|d| [cv * d.x, 0.0, 0.0, 0.0]).collect());
        nv.seg
            .push(d.iter().map(|d| [-(cu * d.y), 0.0, 0.0, 0.0]).collect());
    }
    let across = algebra::sum(
        &algebra::times(&nv, &a)?,
        &algebra::times(&nu, &b)?,
        1.0,
        1.0,
    )?;
    Ok((c, across))
}

/// The side on `T` in `T`'s chart: rational Bezier pieces over `brk` (end weights 1).
#[derive(Debug, Clone, PartialEq)]
struct TSide {
    brk: Vec<f64>,
    pieces: Vec<(Vec<Point2>, Vec<f64>)>,
}

impl TSide {
    /// The side lifted onto `T` as an algebra curve.
    fn crv(&self, lift: &dyn Fn(Point2) -> Point3) -> Crv {
        Crv {
            brk: self.brk.clone(),
            seg: self
                .pieces
                .iter()
                .map(|(p, w)| {
                    p.iter()
                        .zip(w)
                        .map(|(&q, &wi)| algebra::point(lift(q), wi))
                        .collect()
                })
                .collect(),
        }
    }

    /// `n` crossed with the numerator of the side's derivative, piece by piece (each piece's
    /// derivative in its own parameter: the pieces are of one length, so the field is
    /// continuous where the curve is C1).
    fn across(&self, lift: &dyn Fn(Point2) -> Point3, n: Vec3) -> Option<Crv> {
        let mut seg = Vec::with_capacity(self.pieces.len());
        for (p, w) in &self.pieces {
            let p: Vec<Point3> = p.iter().map(|&q| lift(q)).collect();
            let d = tangent_numerator(&p, w)?;
            seg.push(d.into_iter().map(|d| algebra::dir(n.cross(d))).collect());
        }
        Some(Crv {
            brk: self.brk.clone(),
            seg,
        })
    }

    /// The side as one uv curve over `[0, 1]` (its pieces joined, interior knots of full
    /// multiplicity).
    fn chart_curve(&self) -> Option<Curve2> {
        let p = self
            .pieces
            .first()?
            .0
            .len()
            .checked_sub(1)
            .filter(|&p| p > 0)?;
        let mut knots: Vec<f64> = vec![0.0; p + 1];
        for &b in self.brk.get(1..self.brk.len().checked_sub(1)?)? {
            knots.extend(std::iter::repeat_n(b, p));
        }
        knots.extend(std::iter::repeat_n(1.0, p + 1));
        let knots = KnotVector::new(p, knots).ok()?;
        let (mut pts, mut ws) = (Vec::new(), Vec::new());
        for (i, (q, w)) in self.pieces.iter().enumerate() {
            let skip = usize::from(i != 0);
            pts.extend(q.iter().skip(skip).map(|q| [q.x, q.y]));
            ws.extend(w.iter().skip(skip).copied());
        }
        let rational = ws.iter().any(|&x| x != 1.0);
        NurbsCurve::new(knots, pts, rational.then_some(ws))
            .ok()
            .map(|c| Curve2::Nurbs(Arc::new(c)))
    }

    /// The point, first and second derivative of the side at `t` in piece `i`'s parameter,
    /// read off `curve`, the side's [`TSide::chart_curve`], by scx-curve's evaluator (piece
    /// `i` covers `brk[i]..brk[i + 1]` of it; an interior break is read from piece `i`'s
    /// side). `None` where the piece is not one of the side's.
    fn jet(&self, curve: &Curve2, i: usize, t: f64) -> Option<(Point2, Vec2, Vec2)> {
        let (&b0, &b1) = (self.brk.get(i)?, self.brk.get(i + 1)?);
        let len = b1 - b0;
        let side = if t >= 1.0 && i + 2 < self.brk.len() {
            Approach::Below
        } else {
            Approach::Above
        };
        let j = curve.jet::<2>(b0 + len * t, side);
        let [d1, d2] = j.d;
        Some((j.point, d1 * len, d2 * (len * len)))
    }

    /// The pin's `test_rail_rail_interpolation_curve`: `vertex` dropped onto the side (its
    /// nearest point), true where it lies opposite the curvature there (on the convex side).
    /// A side without curvature at the foot (the line) is not convex (the pin's unitize of a
    /// zero curvature refuses there). Work: 64 candidate points a piece, then a golden-section
    /// search about the nearest (the side is one smooth curve; a candidate-point search, not
    /// a retry). `None` where the side does not evaluate.
    fn vertex_on_convex_side(&self, vertex: Point2) -> Option<bool> {
        const CANDIDATES: usize = 64;
        let curve = self.chart_curve()?;
        let dist =
            |i: usize, t: f64| -> Option<f64> { Some(self.jet(&curve, i, t)?.0.distance(vertex)) };
        let mut best = (f64::INFINITY, 0, 0.0);
        for i in 0..self.pieces.len() {
            for j in 0..=CANDIDATES {
                let t = j as f64 / CANDIDATES as f64;
                let d = dist(i, t)?;
                if d < best.0 {
                    best = (d, i, t);
                }
            }
        }
        let (_, i, t) = best;
        let step = 1.0 / CANDIDATES as f64;
        let (mut lo, mut hi) = ((t - step).max(0.0), (t + step).min(1.0));
        let g = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..80 {
            let (m1, m2) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if dist(i, m1)? <= dist(i, m2)? {
                hi = m2;
            } else {
                lo = m1;
            }
        }
        let (p, d1, d2) = self.jet(&curve, i, 0.5 * (lo + hi))?;
        let tt = d1.dot(d1);
        if tt.is_nan() || tt == 0.0 {
            return None;
        }
        let kappa = d2 - d1 * (d2.dot(d1) / tt);
        let along = (vertex - p).dot(kappa);
        Some(along < 0.0)
    }
}

/// Where the line through `p` along `d` meets the line through `q` along `e` in the chart;
/// `None` where they are parallel.
fn meeting(p: Point2, d: Vec2, q: Point2, e: Vec2) -> Option<Point2> {
    let cross = d.x * e.y - d.y * e.x;
    let w = q - p;
    let t = (w.x * e.y - w.y * e.x) / cross;
    let x = p + d * t;
    (cross != 0.0 && x.x.is_finite() && x.y.is_finite()).then_some(x)
}

/// The pin's bulge factor for the WR-300 replacement (`create_cubic_rail_rail_interpolant`'s
/// `0.3`, its caller's constant).
const WR300_BULGE: f64 = 0.3;

/// The WR-300 replacement of the side (the pin's `create_cubic_rail_rail_interpolant`): the
/// cubic B-spline over knots `0 0 0 0 .5 1 1 1 1` with control points `s`, `s + l1 ds`, `x`,
/// `e + l2 de`, `e`, where `ds` and `de` are the rails' unit directions into their ends at `s`
/// and `e`, `x` their crossing, and `l = 0.3 |x - s| / |cos|` of the angle between the rail
/// and `x - s`. It starts and ends on the rails' ends tangent to them. The pin builds it of
/// degree 2 with the same points and knots, which misses the start vertex and `x`
/// (docs/12 `wr300-cubic-degree-two`); this is the cubic it names, with unit tangents where
/// the pin's are the uv curve's raw derivative. Returned as its two Bezier pieces. `None`
/// where a rail runs square to its line to `x` or `x` is at an end.
fn wr300_cubic(s: Point2, ds: Vec2, e: Point2, de: Vec2, x: Point2) -> Option<TSide> {
    let arm = |o: Point2, d: Vec2| -> Option<Point2> {
        let to = x - o;
        let (lt, ld) = (to.length(), d.length());
        let cos = to.dot(d) / (lt * ld);
        let len = (WR300_BULGE * lt / cos).abs();
        let q = o + d * (len / ld);
        (len.is_finite() && lt > 0.0 && q.x.is_finite() && q.y.is_finite()).then_some(q)
    };
    let (p1, p3) = (arm(s, ds)?, arm(e, de)?);
    // Boehm's insertion of the knot 0.5 twice: the two Bezier pieces
    let mid = |a: Point2, b: Point2| a + (b - a) * 0.5;
    let (q2, q3) = (mid(p1, x), mid(x, p3));
    let m = mid(q2, q3);
    Some(TSide {
        brk: vec![0.0, 0.5, 1.0],
        pieces: vec![
            (vec![s, p1, q2, m], vec![1.0; 4]),
            (vec![m, q3, p3, e], vec![1.0; 4]),
        ],
    })
}

/// The surface's point, unit normal, first derivatives and normal curvatures along u and v
/// at `(u, v)`, read off two iso lines toward the patch's middle.
fn local(srf: &Srf, [u, v]: [f64; 2]) -> Result<[Vec3; 4], MixedStep> {
    let (Some(&ua), Some(&ub), Some(&va), Some(&vb)) =
        (srf.ub.first(), srf.ub.last(), srf.vb.first(), srf.vb.last())
    else {
        return Err(MixedStep::Table);
    };
    let step = |x: f64, a: f64, b: f64| {
        if x < 0.5 * (a + b) {
            0.25 * (b - a)
        } else {
            -0.25 * (b - a)
        }
    };
    let (hu, hv) = (step(u, ua, ub), step(v, va, vb));
    let derivs = |to: [f64; 2], h: f64| -> Result<[[f64; 4]; 3], MixedStep> {
        let pc = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![[u, v, 0.0, 1.0], [to[0], to[1], 0.0, 1.0]]],
        };
        let c = algebra::compose(srf, &pc)?;
        Ok([
            algebra::crv_deriv_at(&c, 0.0, 0)?,
            algebra::mul(algebra::crv_deriv_at(&c, 0.0, 1)?, 1.0 / h),
            algebra::mul(algebra::crv_deriv_at(&c, 0.0, 2)?, 1.0 / (h * h)),
        ])
    };
    let [h, hu1, huu] = derivs([u + hu, v], hu)?;
    let [_, hv1, hvv] = derivs([u, v + hv], hv)?;
    let xyz = |q: [f64; 4]| Vec3::new(q[0], q[1], q[2]);
    let w = h[3];
    let p = xyz(h) * (1.0 / w);
    let pu = (xyz(hu1) - p * hu1[3]) * (1.0 / w);
    let pv = (xyz(hv1) - p * hv1[3]) * (1.0 / w);
    let n = unit(pu.cross(pv)).ok_or(MixedStep::Table)?;
    let ku = n.dot((xyz(huu) - p * huu[3]) * (1.0 / w)) / pu.dot(pu);
    let kv = n.dot((xyz(hvv) - p * hvv[3]) * (1.0 / w)) / pv.dot(pv);
    Ok([n, pu, pv, Vec3::new(ku, kv, 0.0)])
}

/// A chamfer's flat strip along a line (row `PF2421`) as one bilinear patch: `u` the
/// distance along the line (the plane frame's `x`, the chord class's edge direction), `v`
/// from the line through `from` (`v = 0`) to the parallel through `to` (`v = 1`), with the
/// points' parameters. `None` where `from` and `to` lie on one line along `x`.
fn chamfer_patch(
    pl: &scx_surface::Plane,
    from: Point3,
    to: Point3,
) -> Option<(Srf, [f64; 2], [f64; 2])> {
    let (o, x) = (pl.frame().origin(), pl.frame().x().as_vec());
    let h = |p: Point3| (p - o).dot(x);
    let (hf, ht) = (h(from), h(to));
    let across = (to - x * ht) - (from - x * hf);
    let width = across.length();
    if width.is_nan() || width <= 0.0 {
        return None;
    }
    let (lo, hi) = (hf.min(ht), hf.max(ht));
    let pad = 0.5 * (hi - lo) + across.length();
    let (h0, h1) = (lo - pad, hi + pad);
    let mut p = Vec::with_capacity(4);
    for hh in [h0, h1] {
        p.push(algebra::point(from + x * (hh - hf), 1.0));
        p.push(algebra::point(to + x * (hh - ht), 1.0));
    }
    Some((
        Srf {
            du: 1,
            dv: 1,
            ub: vec![h0, h1],
            vb: vec![0.0, 1.0],
            p: vec![p],
        },
        [hf, 0.0],
        [ht, 1.0],
    ))
}

/// The slope `du/dv` at which a side of `K`'s patch leaves `(u, v)` so the twists agree there
/// with the neighbour's side, its section (the v line at `nb`, a principal direction of a
/// cylinder round): the second fundamental forms must agree on the two sides' directions,
/// `II_K(t, f) = II_N(f, t)`, with `II_K` diagonal in `K`'s u and v (a torus's principal
/// directions) and `II_N(f, .) = kappa_N f.(.)`.
fn slope(k: &Srf, at: [f64; 2], nb: &Srf, nb_at: [f64; 2]) -> Result<f64, MixedStep> {
    let [n, pu, pv, kk] = local(k, at)?;
    let [m, _, f, kn] = local(nb, nb_at)?;
    let (k2, k1) = (kk.x, kk.y);
    let kf = if m.dot(n) < 0.0 { -kn.y } else { kn.y };
    let (e1, e2, f1) = (
        unit(pv).ok_or(MixedStep::Table)?,
        unit(pu).ok_or(MixedStep::Table)?,
        unit(f).ok_or(MixedStep::Table)?,
    );
    let (a, b) = (e1.dot(f1), e2.dot(f1));
    let den = b * (k2 - kf);
    let q = if den.abs() <= 1e-12 * (k1.abs() + k2.abs() + kf.abs()) {
        0.0
    } else {
        a * (kf - k1) / den
    };
    Ok(q * pv.length() / pu.length())
}

fn unit(d: Vec3) -> Option<Vec3> {
    d.normalized().map(UnitVec3::as_vec)
}

/// The polynomial curve over `[0, 1]` in a patch's parameters with Bezier control points `pts`.
fn param_crv(pts: &[[f64; 2]]) -> Crv {
    Crv {
        brk: vec![0.0, 1.0],
        seg: vec![pts.iter().map(|&[u, v]| [u, v, 0.0, 1.0]).collect()],
    }
}

/// The image in `srf` of the polynomial curve in its parameters with Bezier control points
/// `pts` over `[0, 1]`: the side (end weights 1), the patch's `S_u` along it (the transversal
/// field) and its `S_v` along it.
fn image_of(srf: &Srf, pts: &[[f64; 2]]) -> Result<(Crv, Crv, Crv), MixedStep> {
    let pc = param_crv(pts);
    let c = algebra::unit_weights(&algebra::compose(srf, &pc)?)?;
    let su = algebra::srf_transpose(&algebra::srf_deriv_v(&algebra::srf_transpose(srf)?)?)?;
    let sv = algebra::srf_deriv_v(srf)?;
    Ok((c, algebra::compose(&su, &pc)?, algebra::compose(&sv, &pc)?))
}

/// The slope `du/dv` of the line from `p0` to `p1` in a round's parameters, its ends on the
/// round's two rails: a net's `v` runs over its own range, and falls from one rail to the other
/// where the side starts on the later one.
fn line_slope(p0: [f64; 2], p1: [f64; 2]) -> f64 {
    (p1[0] - p0[0]) / (p1[1] - p0[1])
}

/// The Bezier control points of [`image`]'s curve in the patch's parameters: the line from
/// `p0` to `p1` where `u` is constant and there are no slopes, else `v` linear and `u` the
/// cubic leaving its ends at `slopes`. It is the side's pcurve on a net round (row `PF1717`):
/// the side is the patch composed with it, and [`algebra::unit_weights`] only scales its
/// homogeneous points.
fn in_params(p0: [f64; 2], p1: [f64; 2], slopes: [f64; 2]) -> Vec<[f64; 2]> {
    let (u0, u1) = (p0[0], p1[0]);
    let dv = p1[1] - p0[1];
    if u0.to_bits() == u1.to_bits() && slopes == [0.0, 0.0] {
        vec![p0, p1]
    } else {
        let v = |t: f64| p0[1] + dv * t;
        vec![
            [u0, v(0.0)],
            [u0 + slopes[0] * dv / 3.0, v(1.0 / 3.0)],
            [u1 - slopes[1] * dv / 3.0, v(2.0 / 3.0)],
            [u1, v(1.0)],
        ]
    }
}

impl scx_brep::Located for ConcaveNxNStep {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotThree { vertex } => vertex.loci(),
            Self::Crossing { edge } | Self::Mate { edge } => edge.loci(),
            Self::Faces
            | Self::Roles
            | Self::NoRoom
            | Self::NotRing
            | Self::TFit
            | Self::Patch { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A corner held to the ring torus (row `PF6656`) has no other face: refused by name where its
    /// sides do not lie on one, and that refusal is not one the pin's fill is made after.
    #[test]
    fn a_corner_held_to_the_ring_has_no_other_fill() {
        assert!(RingAsked::Only.holds(true).is_ok() && RingAsked::Any.holds(false).is_ok());
        assert!(RingAsked::Any.fills() && !RingAsked::Only.fills());
        let refused = RingAsked::Only.holds(false).err();
        assert!(matches!(
            refused,
            Some(CornerError::Mixed(MixedError::ConcaveNxN {
                step: ConcaveNxNStep::NotRing
            }))
        ));
        assert!(refused.is_some_and(|e| !exact_unmet(&e)));
    }

    /// The unit circle about `z` from angle 0 in `n` quarters, each its own rational quadratic
    /// (weights 1, `sqrt 2 / 2`, 1) over `[k, k + 1]`: C1 in space, the weight's derivative
    /// jumping `-4 (1 - sqrt 2 / 2)` at each join (row `PF5935`).
    fn quarters(n: usize) -> Crv {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let at = |k: usize| [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][k % 4];
        let mut q = Crv::default();
        for k in 0..n {
            let ((x0, y0), (x2, y2)) = (at(k), at(k + 1));
            q.brk.push(k as f64);
            q.seg.push(vec![
                [x0, y0, 0.0, 1.0],
                [c * (x0 + x2), c * (y0 + y2), 0.0, c],
                [x2, y2, 0.0, 1.0],
            ]);
        }
        q.brk.push(n as f64);
        q
    }

    /// The four components of `c`'s homogeneous derivative either side of each break.
    fn sides_of_breaks(c: &Crv) -> Vec<(algebra::V4, algebra::V4)> {
        let d = algebra::deriv(c).unwrap();
        (1..c.seg.len())
            .map(|k| (*d.seg[k - 1].last().unwrap(), d.seg[k][0]))
            .collect()
    }

    #[test]
    fn a_side_of_arcs_normalised_apart_is_made_c1_homogeneously_as_the_same_curve() {
        for n in [2, 3] {
            let q = quarters(n);
            // the input jumps in its weight's derivative, along the point
            for (l, r) in sides_of_breaks(&q) {
                assert!(
                    (r[3] - l[3] + 4.0 * (1.0 - core::f64::consts::FRAC_1_SQRT_2)).abs() < 1e-12
                );
            }
            let c1 = weights_c1(&q).unwrap();
            // all four one-sided components agree at every break
            for (l, r) in sides_of_breaks(&c1) {
                for i in 0..4 {
                    assert!((l[i] - r[i]).abs() < 1e-12, "{n}: {l:?} {r:?}");
                }
            }
            // the same curve by the same parameter, the ends' homogeneous points exactly kept
            for j in 0..=40 {
                let t = n as f64 * f64::from(j) / 40.0;
                let (a, b) = (
                    algebra::project(algebra::eval(&q, t).unwrap()),
                    algebra::project(algebra::eval(&c1, t).unwrap()),
                );
                assert!((a - b).length() < 1e-14, "{n} {t}: {a:?} {b:?}");
            }
            for t in [0.0, n as f64] {
                assert_eq!(
                    algebra::eval(&c1, t).unwrap(),
                    algebra::eval(&q, t).unwrap()
                );
            }
        }
    }

    #[test]
    fn a_side_with_no_weight_jump_is_kept_as_it_is() {
        // a polynomial side in two pieces (weights 1), C1 at the join: returned unchanged
        let line = Crv {
            brk: vec![0.0, 1.0, 2.0],
            seg: vec![
                vec![
                    [0.0, 0.0, 0.0, 1.0],
                    [1.0, 0.5, 0.0, 1.0],
                    [2.0, 0.0, 0.0, 1.0],
                ],
                vec![
                    [2.0, 0.0, 0.0, 1.0],
                    [3.0, -0.5, 0.0, 1.0],
                    [4.0, 0.0, 0.0, 1.0],
                ],
            ],
        };
        assert_eq!(weights_c1(&line).unwrap(), line);
    }

    /// A field along the quarter of the unit cylinder about `z` from `u = 0` to `u = pi / 2`
    /// (over `[0, 1]`), from `(0, 1, 1)` to `(-1, 0, 1)`, each tangent to the cylinder at its
    /// end: the blend leaves the tangent plane between them, so the projected field bends.
    fn quarter_field() -> TangentField {
        let frame = scx_num::frame::Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let cyl =
            scx_surface::Cylinder::new(frame, Length::from_mm(1.0), scx_num::frame::Sense::Forward)
                .unwrap();
        let uv = Curve2::Line(
            scx_curve::Line2::new(
                Point2::new(0.0, 0.0),
                Vec2::new(core::f64::consts::FRAC_PI_2, 0.0),
            )
            .unwrap(),
        );
        TangentField::new(
            uv,
            Extent1d::new(0.0, 1.0).unwrap(),
            Surface::Cylinder(cyl),
            Vec3::new(0.0, 1.0, 1.0),
            Vec3::new(-1.0, 0.0, 1.0),
        )
        .unwrap()
    }

    fn v3(q: algebra::V4) -> Vec3 {
        Vec3::new(q[0], q[1], q[2])
    }

    /// The pin's field fit (`approximate_tangent_field`, row PF5207) keeps the side's knots:
    /// at the pin's tolerance (the corner's 10 degrees, read as a distance between vectors of
    /// length 1 to 1.4) each knot span's one Hermite piece passes, so the breaks are the knots
    /// themselves (the pin's field has no more pieces than its boundary). At `1e-4` the spans
    /// are halved, every knot kept, and the fit then follows the field to its order: a cubic
    /// Hermite piece of a field this smooth over spans of `0.3 / 4` misses by `h^4 / 384`
    /// times its fourth derivative (about `(pi / 2)^4` times its size, under 10), `2e-6`;
    /// read against the same parameter (not the nearest point, as the test reads it) it stays
    /// within `1e-3`.
    #[test]
    fn the_pin_s_field_fit_keeps_the_side_s_knots_and_halves_to_its_tolerance() {
        let field = quarter_field();
        let f = fit_field(&field, &[0.0, 0.3, 1.0], TANGENCY_TOL).unwrap();
        assert_eq!(f.brk, vec![0.0, 0.3, 1.0]);
        let f = fit_field(&field, &[0.0, 0.3, 1.0], 1e-4).unwrap();
        assert!(f.brk.len() > 3, "{:?}", f.brk);
        assert!(f.brk.contains(&0.3), "{:?}", f.brk);
        let mut worst: f64 = 0.0;
        for k in 0..=400 {
            let t = f64::from(k) / 400.0;
            let (want, _) = field.jet(t).unwrap();
            let got = v3(algebra::eval(&f, t).unwrap());
            worst = worst.max((got - want).length());
        }
        assert!(worst <= 1e-3, "{worst:e}");
    }

    /// The pin's `match_cross_derivative`: a field whose ends miss its neighbours' derivatives
    /// is scaled by the linear function of the two ratios, so its ends become theirs (both
    /// along the field's own ends here); a field that meets them is left as it is.
    #[test]
    fn a_field_missing_its_neighbours_derivatives_is_rescaled_to_them() {
        let field = quarter_field();
        let f = fit_field(&field, &[0.0, 1.0], TANGENCY_TOL).unwrap();
        let (a, b) = (
            v3(algebra::eval(&f, 0.0).unwrap()),
            v3(algebra::eval(&f, 1.0).unwrap()),
        );
        let mut same = f.clone();
        assert!(!match_cross_derivative(&mut same, [a, b], 1e-9).unwrap());
        assert_eq!(same, f);
        let mut scaled = f.clone();
        assert!(!match_cross_derivative(&mut scaled, [a * 2.0, b * 3.0], 1e-9).unwrap());
        let (a2, b2) = (
            v3(algebra::eval(&scaled, 0.0).unwrap()),
            v3(algebra::eval(&scaled, 1.0).unwrap()),
        );
        assert!((a2 - a * 2.0).length() <= 1e-12 && (b2 - b * 3.0).length() <= 1e-12);
        // every control point by the ratio `2 + t` at its Greville abscissa `t`, a third of
        // the way along its piece per point
        for (k, (p, q)) in f.seg.iter().zip(&scaled.seg).enumerate() {
            let (a, b) = (f.brk[k], f.brk[k + 1]);
            for (i, w) in [0.0, 1.0, 2.0, 3.0].into_iter().enumerate() {
                let t = a + (b - a) * w / 3.0;
                assert!(
                    (v3(q[i]) - v3(p[i]) * (2.0 + t)).length() <= 1e-12,
                    "{k} {i}"
                );
            }
        }
    }

    /// [`net_round_over`] `v` 0 and 1.
    fn net_round(o0: Point3, o1: Point3, d: Vec3) -> BlendFace {
        net_round_over(o0, o1, d, [0.0, 1.0])
    }

    /// A net round over a bilinear net whose rails are the lines from `o0` and `o1` along a
    /// skew direction, each by the spine parameter `t` in `[-5, 5]` (`u = t`, `v` `v0` and
    /// `v1`).
    fn net_round_over(o0: Point3, o1: Point3, d: Vec3, [v0, v1]: [f64; 2]) -> BlendFace {
        let u = KnotVector::new(1, vec![-5.0, -5.0, 5.0, 5.0]).unwrap();
        let v = KnotVector::new(1, vec![v0, v0, v1, v1]).unwrap();
        let mut points = Vec::new();
        for t in [-5.0, 5.0] {
            for o in [o0, o1] {
                let p = o + d * t;
                points.push([p.x, p.y, p.z]);
            }
        }
        let net = scx_nurbs_surface::Net::new(2, 2, points).unwrap();
        let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        let rail = |face: u32, o: Point3, v: f64| FaceRail {
            face: FaceId::from_raw(face),
            curve: Curve::Line(scx_curve::Line::new(o, d).unwrap()),
            over: Extent1d::new(-5.0, 5.0).unwrap(),
            on_blend: Curve2::Line(
                scx_curve::Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0)).unwrap(),
            ),
            on_support: Curve2::Line(
                scx_curve::Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
            ),
            closed_form: true,
            bound: None,
            pole: false,
        };
        let end = FaceEnd::Corner {
            vertex: VertexId::from_raw(0),
        };
        BlendFace {
            edges: EdgeId::from_raw(0).into(),
            surface,
            exact: None,
            ball: None,
            proof: None,
            sampled: None,
            rails: [rail(0, o0, v0), rail(1, o1, v1)],
            ends: [end.clone(), end],
            turned: [None, None],
            ends_owed: crate::geom::EndSlots::default(),
            meet: [[None; 2]; 2],
            against: false,
            surface_group: [None; 2],
            moved: 0.0,
            joints: Vec::new(),
            pieces: Vec::new(),
            later: Vec::new(),
        }
    }

    /// The pin's fill beside a net `K` keeps the line between its ends on `K` whatever range the
    /// net's `v` runs over and whichever rail the side starts on: four flat supports, `K`'s side
    /// crossing its strip at a slant.
    #[test]
    fn the_pins_fill_keeps_its_side_on_a_net_whichever_way_v_runs() {
        let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let face = FaceId::from_raw;
        let (fb, fa, tb, ta) = (p(0.0, 1.0), p(4.0, 0.0), p(0.0, 5.0), p(4.0, 5.0));
        let section = |from: Point3, to: Point3, d: Vec3| {
            let f = net_round(from, to, d);
            net_patch(&f, (face(0), from), NetEnd::Mate(face(1), to), 1e-9).unwrap()
        };
        let a = section(fa, ta, Vec3::X);
        let b = section(fb, tb, -Vec3::X);
        let side = |(srf, p0, p1): &(Srf, [f64; 2], [f64; 2])| {
            image_of(srf, &in_params(*p0, *p1, [0.0, 0.0])).unwrap().0
        };
        let (side_a, side_b) = (side(&a), side(&b));
        let side_t = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![algebra::point(tb, 1.0), algebra::point(ta, 1.0)]],
        };
        // a side's support and its line there
        let on = |srf: &Srf, p0: [f64; 2], p1: [f64; 2]| {
            let s = Surface::Nurbs(Arc::new(algebra::srf_to_bspline(srf).unwrap()));
            Some((Arc::new(s), uv_curve(&[p0, p1]).unwrap()))
        };
        let top = Surface::Plane(scx_surface::Plane::new(scx_num::frame::Frame::WORLD));
        let on_top = Some((
            Arc::new(top),
            uv_curve(&[[tb.x, tb.y], [ta.x, ta.y]]).unwrap(),
        ));
        for over in [[0.0, 1.0], [-1.0, 0.0], [0.0, 2.0], [3.0, 3.5]] {
            // the net's first rail on `fb`'s face, then on `fa`'s
            for falls in [false, true] {
                let (o0, o1) = if falls { (fa, fb) } else { (fb, fa) };
                let f = net_round_over(p(o0.x, 0.0), p(o1.x, 0.0), Vec3::Y, over);
                let (on_b, on_a) = (face(u32::from(falls)), face(u32::from(!falls)));
                let (srf, k0, k1) = net_patch(&f, (on_b, fb), NetEnd::At(on_a, fa), 1e-9).unwrap();
                assert_eq!(k1[1] < k0[1], falls);
                let along = line_slope(k0, k1);
                let side_k = image_of(&srf, &in_params(k0, k1, [along, along]))
                    .unwrap()
                    .0;
                let fill = pin_fill(
                    [&side_k, &side_t, &side_b, &side_a],
                    [
                        on(&srf, k0, k1),
                        on_top.clone(),
                        on(&b.0, b.1, b.2),
                        on(&a.0, a.1, a.2),
                    ],
                    FieldFit::Even(FIELD_PIECES),
                    FillBlend::Homogeneous,
                )
                .unwrap();
                let fill = Surface::Nurbs(Arc::new(algebra::srf_to_bspline(&fill).unwrap()));
                for i in 0..=16 {
                    let u = f64::from(i) / 16.0;
                    let q = fill.point(Point2::new(u, 0.0));
                    // off the line from `fb` to `fa`
                    let off = (q - fb).cross(fa - fb).length() / (fa - fb).length();
                    assert!(off <= 1e-12, "v over {over:?}, falls {falls}, {u}: {off}");
                }
            }
        }
    }

    /// Row `PF2388`: a section side from a rail point to its mate on the other rail
    /// ([`net_mate`]) ends at the start's own station, to the bit, so the side is the net's
    /// `u` line ([`in_params`]) wherever the mate's point would invert a rounding away.
    #[test]
    fn a_net_sections_mate_holds_its_starts_station_to_the_bit() {
        let d = Vec3::new(0.3, -0.7, 0.648_074_069_840_786);
        let f = net_round(Point3::new(1.1, 2.3, -0.7), Point3::new(-0.4, 3.9, 1.3), d);
        let mut inverted_apart = 0;
        for i in 0..64 {
            let t = -4.9 + 9.8 * f64::from(i) / 63.0;
            let from = (FaceId::from_raw(0), f.rails[0].curve.point(t));
            let (_, mate_dir) = net_mate(&f, from, FaceId::from_raw(1), 1e-9).unwrap();
            let mate = f.rails[1].curve.point(t);
            assert!(
                (mate_dir.normalized().unwrap().as_vec() - d.normalized().unwrap().as_vec())
                    .length()
                    < 1e-12
            );
            let (_, p0, p1) =
                net_patch(&f, from, NetEnd::Mate(FaceId::from_raw(1), mate), 1e-9).unwrap();
            assert_eq!(p0[0].to_bits(), p1[0].to_bits(), "t {t}: {p0:?} {p1:?}");
            assert_eq!((p0[1], p1[1]), (0.0, 1.0));
            assert_eq!(in_params(p0, p1, [0.0, 0.0]).len(), 2, "t {t}");
            let (_, q0, q1) =
                net_patch(&f, from, NetEnd::At(FaceId::from_raw(1), mate), 1e-9).unwrap();
            assert!((q1[0] - q0[0]).abs() <= 1e-12, "t {t}");
            if q0[0].to_bits() != q1[0].to_bits() {
                inverted_apart += 1;
            }
        }
        // the mates' own inversions land a rounding off their starts' stations for some `t`
        // (28 of the 64): the case the side must not read
        assert!(
            inverted_apart > 0,
            "no mate inverted a rounding apart: the test reads nothing"
        );
    }

    fn frame_at(o: Point3) -> scx_num::frame::Frame {
        scx_num::frame::Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
    }

    /// Row `PF1664`: a torus round's mate is the point of its circle rail on the meridian
    /// through `from` (the ball's section), leaving along the circle.
    #[test]
    fn a_torus_rounds_mate_is_on_its_meridian() {
        let sense = scx_num::frame::Sense::Forward;
        let tor = scx_surface::Torus::new(
            frame_at(Point3::new(-15.0, 0.0, 0.0)),
            Length::from_mm(19.5),
            Length::from_mm(0.5),
            sense,
        )
        .unwrap();
        let rail = scx_curve::Circle::new(
            frame_at(Point3::new(-15.0, 0.0, -0.5)),
            Length::from_mm(20.0),
            sense,
        )
        .unwrap();
        // a point on the round's other rail (the circle of radius 19.5 at z = 0)
        let a = 0.07_f64;
        let from = Point3::new(-15.0 + 19.5 * fmath::cos(a), 19.5 * fmath::sin(a), 0.0);
        let (p, d) = section_mate(&Surface::Torus(tor), &Curve::Circle(rail), from, 1e-9).unwrap();
        let want = Point3::new(-15.0 + 20.0 * fmath::cos(a), 20.0 * fmath::sin(a), -0.5);
        assert!(p.distance(want) < 1e-12, "{p:?}");
        assert!(d.dot(Vec3::new(fmath::cos(a), fmath::sin(a), 0.0)).abs() < 1e-12);
        assert!(d.z.abs() < 1e-12 && (d.length() - 1.0).abs() < 1e-12);
        // a circle off the torus's axis is not its rail
        let off = scx_curve::Circle::new(
            frame_at(Point3::new(-14.0, 0.0, -0.5)),
            Length::from_mm(20.0),
            sense,
        )
        .unwrap();
        assert!(section_mate(&Surface::Torus(tor), &Curve::Circle(off), from, 1e-9).is_none());
    }

    /// A surface of revolution about `frame_at(o)`'s z axis for the chart tests: the surface,
    /// its meridian point and derivative `(rho, zeta, rho', zeta')` at `m`, and its signed
    /// distance and unit normal (as `(radial, axial)` parts) at a meridian point `(rho, zeta)`.
    type Turned = (Surface, Meridian3, Gap);
    type Meridian3 = Box<dyn Fn(f64) -> [f64; 4]>;
    type Gap = Box<dyn Fn(f64, f64) -> (f64, f64, f64)>;

    fn turned(o: Point3) -> Vec<(&'static str, Turned, [f64; 2])> {
        let sense = scx_num::frame::Sense::Forward;
        let f = frame_at(o);
        let mm = Length::from_mm;
        let alpha = 0.3_f64;
        let (sa, ca) = (fmath::sin(alpha), fmath::cos(alpha));
        let circle = |rc: f64, a: f64| -> (Meridian3, Gap) {
            (
                Box::new(move |m: f64| {
                    let (c, s) = (fmath::cos(m), fmath::sin(m));
                    [rc + a * c, a * s, -a * s, a * c]
                }),
                Box::new(move |rho: f64, zeta: f64| {
                    let h = fmath::hypot(rho - rc, zeta);
                    (h - a, (rho - rc) / h, zeta / h)
                }),
            )
        };
        let (sm, sg) = circle(0.0, 8.0);
        let (tm, tg) = circle(12.0, 4.0);
        vec![
            (
                "cylinder",
                (
                    Surface::Cylinder(scx_surface::Cylinder::new(f, mm(8.0), sense).unwrap()),
                    Box::new(|m: f64| [8.0, m, 0.0, 1.0]),
                    Box::new(|rho: f64, _| (rho - 8.0, 1.0, 0.0)),
                ),
                [1.0, -0.5],
            ),
            (
                "cone",
                (
                    Surface::Cone(scx_surface::Cone::new(f, mm(8.0), alpha, sense).unwrap()),
                    Box::new(move |m: f64| [8.0 + m * sa, m * ca, sa, ca]),
                    Box::new(move |rho: f64, zeta: f64| ((rho - 8.0) * ca - zeta * sa, ca, -sa)),
                ),
                [1.0, -0.5],
            ),
            (
                "sphere",
                (
                    Surface::Sphere(scx_surface::Sphere::new(f, mm(8.0), sense).unwrap()),
                    sm,
                    sg,
                ),
                [0.12, -0.06],
            ),
            (
                "torus",
                (
                    Surface::Torus(scx_surface::Torus::new(f, mm(12.0), mm(4.0), sense).unwrap()),
                    tm,
                    tg,
                ),
                [0.25, -0.12],
            ),
        ]
    }

    /// Row `PF1664`: the chart of each surface of revolution (cylinder, cone, sphere, torus)
    /// maps its points back to themselves through the patch, its differential (`flat`) reads
    /// the patch's partials as the unit steps, it is an isometry at the window's middle, and
    /// a chart side composed with the patch lies on the surface with its field in the
    /// surface's tangent plane, across the side.
    #[test]
    fn a_side_in_a_turned_faces_chart_lies_on_it() {
        let o = Point3::new(-3.0, 0.0, 0.0);
        for (name, (srf, meridian, gap), [m1, m2]) in turned(o) {
            let radial = |a: f64| Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
            let z = Vec3::new(0.0, 0.0, 1.0);
            let on = |a: f64, m: f64| {
                let [rho, zeta, _, _] = meridian(m);
                o + radial(a) * rho + z * zeta
            };
            let (ta, tb) = (on(0.06, m1), on(0.19, m2));
            let c = TurnChart::new(&srf, &[ta, tb]).unwrap();
            let pc = |q: Point2| Crv {
                brk: vec![0.0, 1.0],
                seg: vec![vec![[q.x, q.y, 0.0, 1.0]]],
            };
            for p in [ta, tb] {
                let back = algebra::project(
                    algebra::eval(&algebra::compose(&c.srf, &pc(c.chart(p))).unwrap(), 0.0)
                        .unwrap(),
                );
                assert!(back.distance(p) < 1e-12, "{name}: {back:?} {p:?}");
            }
            // the chart's differential reads the patch's partials as unit steps, and at the
            // window's middle the partials are square unit vectors
            let vmid = 0.5 * (c.srf.vb[0] + c.srf.vb[1]);
            for uv in [
                [0.0, vmid],
                [c.chart(ta).x, c.chart(ta).y],
                [c.chart(tb).x, vmid],
            ] {
                let [_, pu, pv, _] = local(&c.srf, uv).unwrap();
                let p = algebra::project(
                    algebra::eval(
                        &algebra::compose(&c.srf, &pc(Point2::new(uv[0], uv[1]))).unwrap(),
                        0.0,
                    )
                    .unwrap(),
                );
                let (fu, fv) = (c.flat(p, pu), c.flat(p, pv));
                assert!(
                    (fu.x - 1.0).abs() < 1e-9 && fu.y.abs() < 1e-9,
                    "{name} {uv:?}: {fu:?}"
                );
                assert!(
                    fv.x.abs() < 1e-9 && (fv.y - 1.0).abs() < 1e-9,
                    "{name} {uv:?}: {fv:?}"
                );
                if uv[0] == 0.0 && uv[1] == vmid {
                    assert!((pu.length() - 1.0).abs() < 1e-12, "{name}: {pu:?}");
                    assert!((pv.length() - 1.0).abs() < 1e-12, "{name}: {pv:?}");
                    assert!(pu.dot(pv).abs() < 1e-12, "{name}");
                }
            }
            // the conic from tb along the parallel to ta along the meridian
            let [_, _, dr, dz] = meridian(m1);
            let along = |a: f64| Vec3::new(-fmath::sin(a), fmath::cos(a), 0.0);
            let (bez, w) = interpolant(
                c.chart(tb),
                c.chart(ta),
                c.flat(tb, along(0.19) * -1.0),
                c.flat(ta, radial(0.06) * dr + z * dz),
            )
            .unwrap();
            let side = TSide {
                brk: vec![0.0, 1.0],
                pieces: vec![(bez, w)],
            };
            let (crv, across) = side_on(&c.srf, &side, [1.0, 1.0]).unwrap();
            let d = algebra::deriv(&crv).unwrap();
            for i in 0..=16 {
                let t = f64::from(i) / 16.0;
                let h = algebra::eval(&crv, t).unwrap();
                let p = algebra::project(h);
                let q = p - o;
                let (rho, zeta) = (fmath::hypot(q.x, q.y), q.z);
                let (g, nr, nz) = gap(rho, zeta);
                assert!(g.abs() < 1e-12, "{name} {t}: {p:?} off by {g}");
                let n = Vec3::new(q.x / rho, q.y / rho, 0.0) * nr + z * nz;
                let x = |q: [f64; 4]| Vec3::new(q[0], q[1], q[2]);
                let dh = algebra::eval(&d, t).unwrap();
                let pv = Vec3::new(p.x, p.y, p.z);
                let tan = (x(dh) - pv * dh[3]) * (1.0 / h[3]);
                let a = algebra::eval(&across, t).unwrap();
                let field = x(a) - pv * a[3];
                assert!(
                    field.dot(n).abs() < 1e-9 * field.length(),
                    "{name} {t}: off the tangent plane"
                );
                // transversal: square where the chart is an isometry, near it across the window
                let sin = field.cross(tan).length() / (field.length() * tan.length());
                assert!(sin > 0.99, "{name} {t}: {sin}");
            }
        }
    }

    /// Row `PF1664`: a chart is refused for a surface that is not turned about an axis, and
    /// for a cone whose window would reach its apex.
    #[test]
    fn a_turned_chart_refuses_a_plane_and_a_cone_window_past_its_apex() {
        let f = frame_at(Point3::new(0.0, 0.0, 0.0));
        let plane = Surface::Plane(scx_surface::Plane::new(f));
        assert!(TurnChart::new(&plane, &[Point3::new(1.0, 0.0, 0.0)]).is_none());
        let cone =
            scx_surface::Cone::new(f, Length::from_mm(1.0), 1.2, scx_num::frame::Sense::Forward)
                .unwrap();
        let (s, c) = (fmath::sin(1.2_f64), fmath::cos(1.2_f64));
        // two points on the cone 0.5 apart along a ruling near the apex (radius 1 - 0.5 s)
        let at = |m: f64| Point3::new(1.0 + m * s, 0.0, m * c);
        assert!(TurnChart::new(&Surface::Cone(cone), &[at(-0.5), at(0.0)]).is_none());
    }

    fn p3(q: Point2) -> Point3 {
        Point3::new(q.x, q.y, 0.0)
    }

    /// The side as an algebra curve, and its unit tangent at `t` read off the curve itself.
    fn side(pts: &[Point2], w: &[f64]) -> (Crv, Vec<Point3>) {
        let p: Vec<Point3> = pts.iter().map(|&q| p3(q)).collect();
        let c = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![
                p.iter()
                    .zip(w)
                    .map(|(&q, &x)| algebra::point(q, x))
                    .collect(),
            ],
        };
        (c, p)
    }

    fn tangent(c: &Crv, t: f64) -> Vec3 {
        let h = 1e-6;
        let a = algebra::project(algebra::eval(c, t - h).unwrap());
        let b = algebra::project(algebra::eval(c, t + h).unwrap());
        let d = b - a;
        d * (1.0 / d.length())
    }

    /// The pin's `interpolate_endpts_and_tangents` cases on `T`: rails at the same distance
    /// from their tangent lines' meeting give the circular arc (middle weight the cosine of
    /// the half turn), unequal ones the parabola, a meeting behind an end the cubic Hermite,
    /// and the numerator of the derivative is along the curve's tangent in every case.
    #[test]
    fn the_side_on_t_is_the_pins_interpolant_and_its_field_is_square_to_it() {
        let (s, e) = (Point2::new(0.0, -2.0), Point2::new(2.0, 0.0));
        // arc: meeting at the origin, 2 from both ends
        let (pts, w) = interpolant(s, e, Vec2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap();
        assert_eq!(pts.len(), 3);
        assert!((w[1] - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-15);
        let (c, p) = side(&pts, &w);
        let mid = algebra::project(algebra::eval(&c, 0.5).unwrap());
        // a quarter circle about (2, -2) of radius 2
        assert!((mid.distance(Point3::new(2.0, -2.0, 0.0)) - 2.0).abs() < 1e-12);
        let num = tangent_numerator(&p, &w).unwrap();
        let n = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![num.iter().map(|&d| algebra::dir(d)).collect()],
        };
        for t in [0.1, 0.3, 0.5, 0.7, 0.9] {
            let d = algebra::eval(&n, t).unwrap();
            let d = Vec3::new(d[0], d[1], d[2]);
            assert!(
                d.cross(tangent(&c, t)).length() < 1e-6 * d.length(),
                "t {t}"
            );
        }
        // parabola: meeting at (0, 1), 3 from s and 2 from e
        let e2 = Point2::new(2.0, 1.0);
        let (pts, w) = interpolant(s, e2, Vec2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap();
        assert_eq!((pts.len(), w.as_slice()), (3, [1.0, 1.0, 1.0].as_slice()));
        // Hermite: the meeting lies behind the start
        let (pts, w) = interpolant(s, e, Vec2::new(0.0, -1.0), Vec2::new(1.0, 0.0)).unwrap();
        assert_eq!(pts.len(), 4);
        let (c, p) = side(&pts, &w);
        let num = tangent_numerator(&p, &w).unwrap();
        assert_eq!(num.len(), 3);
        let d0 = Vec3::new(num[0].x, num[0].y, 0.0);
        assert!(d0.cross(tangent(&c, 1e-5)).length() < 1e-4 * d0.length());
        // parallel rails: no interpolant
        assert!(interpolant(s, e, Vec2::new(0.0, 1.0), Vec2::new(0.0, 1.0)).is_none());
    }

    /// Row `PF2738`: a net round's side whose field at its mate is off the neighbouring side's
    /// tangent by `2e-8` rad (a cubic wall's top round, the net's `S_u` against its exact
    /// rail) fails the first-order condition by more than its bound; the field turned onto
    /// that tangent ([`end_along`]) meets it to rounding, keeps its length and sense there,
    /// and leaves the other end and both ends' derivatives as they were.
    #[test]
    fn a_net_sides_field_is_turned_onto_its_neighbours_tangent_at_the_mate() {
        // a rational side (end weights 1) and a rational field with weight terms
        let c = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                algebra::point(Point3::new(5.0, 1.0, 0.3), 1.0),
                algebra::point(Point3::new(5.3, 1.5, 0.0), 0.8),
                algebra::point(Point3::new(5.5, 2.0, -0.5), 1.0),
            ]],
        };
        let field = |d1: Vec3| Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                [-0.05, 0.98, 0.0, 0.01],
                [-0.06, 0.99, 0.1, -0.02],
                [-0.07, 1.0, 0.05, 0.03],
                [d1.x, d1.y, d1.z, 0.02],
            ]],
        };
        let at1 = algebra::eval(&c, 1.0).unwrap();
        // the field's direction at u = 1 modulo the side, and the neighbour's tangent
        // 2e-8 rad from it about the side's own tangent there
        let d1 = Vec3::new(-0.078, 0.996, 0.0);
        let own = |f: &Crv, t: f64| {
            let (p, d) = (algebra::eval(&c, t).unwrap(), algebra::eval(f, t).unwrap());
            let k = d[3] / p[3];
            Vec3::new(d[0] - k * p[0], d[1] - k * p[1], d[2] - k * p[2])
        };
        let e = own(&field(d1), 1.0);
        let axis = super::tangent(&c, 1.0).unwrap();
        let turn = unit(axis.cross(e)).unwrap();
        let along = unit(e).unwrap() + turn * 2e-8;
        let size = 8.48;
        // the neighbour's homogeneous derivative: along its tangent, with a weight term
        let target = algebra::add(algebra::dir(along * 2.7), algebra::mul(at1, 0.3));
        let first = |f: &Crv| {
            let mut s = Side {
                c: c.clone(),
                dir: f.clone(),
                ..Side::default()
            };
            algebra::side_ends(&mut s).unwrap();
            algebra::first_order(&mut s, 1, target, size)
        };
        assert!(
            first(&field(d1)).is_err(),
            "the net's field is off by more than the bound"
        );
        let turned = end_along(&c, &field(d1), 1, along, 1e-7).unwrap();
        first(&turned).unwrap();
        let got = own(&turned, 1.0);
        assert!(got.cross(unit(along).unwrap()).length() <= 1e-15 * got.length());
        assert!((got.length() - e.length()).abs() <= 1e-15 * e.length());
        assert!(got.dot(e) > 0.0);
        // the other end and both ends' derivatives as they were
        let before = field(d1);
        let near = |a: algebra::V4, b: algebra::V4| {
            a.iter().zip(b.iter()).all(|(x, y)| (x - y).abs() <= 1e-15)
        };
        assert!(near(
            algebra::eval(&turned, 0.0).unwrap(),
            algebra::eval(&before, 0.0).unwrap()
        ));
        for t in [0.0, 1.0] {
            assert!(near(
                algebra::crv_deriv_at(&turned, t, 1).unwrap(),
                algebra::crv_deriv_at(&before, t, 1).unwrap()
            ));
        }
        // a field with nothing there modulo the side is no field, and is not turned
        let mut flat = field(d1);
        if let Some(q) = flat.seg.first_mut().and_then(|s| s.last_mut()) {
            *q = algebra::mul(at1, 0.02);
        }
        assert_eq!(
            end_along(&c, &flat, 1, along, core::f64::consts::FRAC_PI_2).err(),
            Some(MixedStep::FieldUndefined)
        );
    }

    /// Row `PF6158`: only finite data that do not fit the exact fill's conditions name the
    /// pin's fill (`solvable` gives `None`), and only where it is proved. A field or a tangent that is no number, or a
    /// missing one, is an error passed on, from either step that reads it.
    #[test]
    fn an_invalid_field_never_names_the_pins_fill() {
        let line = |a: [f64; 3], b: [f64; 3]| Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![[a[0], a[1], a[2], 1.0], [b[0], b[1], b[2], 1.0]]],
        };
        let field = |d: Vec3| algebra::constant(algebra::dir(d));
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        // the unit square: K from (0, 0) to (1, 0), the side on T from (0, 1) to (1, 1), B and
        // A up its left and right; each field across its side, `across` the one on T
        let laid = |across: Vec3| {
            let side = |a, b, d| (line(a, b), field(d), field(d));
            Laid {
                pcs: Default::default(),
                slopes: [0.0; 2],
                errs: [[[0.0; 3]; 2]; 3],
                sides: [
                    side([0.0; 3], [1.0, 0.0, 0.0], y),
                    side([1.0, 0.0, 0.0], [1.0, 1.0, 0.0], x),
                    side([0.0; 3], [0.0, 1.0, 0.0], x),
                ],
                conic: line([0.0, 1.0, 0.0], [1.0, 1.0, 0.0]),
                across: field(across),
            }
        };
        let exact = |across: Vec3| solvable(exact_sides(&laid(across), 1.0)).map(|q| q.is_some());
        let undefined = patch(MixedStep::FieldUndefined);
        assert_eq!(exact(y), Ok(true));
        // finite, square to the plane the sides lie in: does not fit
        assert_eq!(exact(Vec3::new(0.0, 0.0, 1.0)), Ok(false));
        // finite and across the side, but so short that the solver drops it: a ribbon would fit
        // with 1e8 of it, and no fill is named
        assert_eq!(
            exact(Vec3::new(0.0, 1e-8, 0.0)),
            Err(patch(MixedStep::ConditionsUndecided))
        );
        assert_eq!(exact(Vec3::new(0.0, f64::NAN, 0.0)), Err(undefined));
        assert_eq!(exact(Vec3::new(0.0, f64::INFINITY, 0.0)), Err(undefined));
        // the same of the turn onto the neighbour's tangent
        let c = line([0.0; 3], [1.0, 0.0, 0.0]);
        let turned = |d: Vec3, along: Vec3, cap: f64| {
            solvable(end_along(&c, &field(d), 1, along, cap).map_err(patch)).map(|q| q.is_some())
        };
        let lean = Vec3::new(0.1, 1.0, 0.0);
        assert_eq!(turned(lean, y, 0.2), Ok(true));
        assert_eq!(turned(lean, y, 0.01), Ok(false));
        assert_eq!(turned(x, y, 2.0), Ok(false));
        for (d, along, cap) in [
            (Vec3::new(0.0, f64::NAN, 0.0), y, 0.2),
            (Vec3::splat(0.0), y, 0.2),
            (lean, Vec3::splat(0.0), 0.2),
            (lean, Vec3::splat(f64::NAN), 0.2),
            (lean, y, f64::NAN),
        ] {
            assert_eq!(turned(d, along, cap), Err(undefined), "{d:?} {along:?}");
        }
    }

    /// Row `PF2843`: the turn is capped. The same field, 2e-8 rad off its neighbour's tangent,
    /// is turned under a cap of 3e-8 rad and refused under 1e-8; a net round with no
    /// certificate ([`held`]: a NURBS face, no `NetProof`) gives no cap, so its field is not
    /// turned; and the cap is the arcsine of `b (6 W / h + |W'|) / |D|`, at the cubic wall's
    /// top round of `PF2738` (`b` 1.38e-9 over a span of 0.1095, `W` 1, `W'` 0, `|D|` 0.9996:
    /// 7.6e-8 rad, against the 1.2e-9 it turns there).
    #[test]
    fn a_net_sides_field_is_turned_only_within_its_certified_angle() {
        let c = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                algebra::point(Point3::new(5.0, 1.0, 0.3), 1.0),
                algebra::point(Point3::new(5.5, 2.0, -0.5), 1.0),
            ]],
        };
        let field = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![[-0.05, 0.98, 0.0, 0.0], [-0.078, 0.996, 0.0, 0.0]]],
        };
        let e = Vec3::new(-0.078, 0.996, 0.0);
        let axis = super::tangent(&c, 1.0).unwrap();
        let along = unit(e).unwrap() + unit(axis.cross(e)).unwrap() * 2e-8;
        assert!(end_along(&c, &field, 1, along, 3e-8).is_ok());
        assert_eq!(
            end_along(&c, &field, 1, along, 1e-8).err(),
            Some(MixedStep::SideLeavesTangentPlane)
        );
        // a NURBS round face carries no certificate: no cap, the field is kept
        let d = Vec3::new(0.3, -0.2, 1.0);
        let f = net_round(Point3::new(1.1, 2.3, -0.7), Point3::new(-0.4, 3.9, 1.3), d);
        let Surface::Nurbs(n) = &f.surface else {
            panic!("a NURBS face")
        };
        let srf = algebra::srf_from_nurbs(n).unwrap();
        assert_eq!(held(&f, &srf, [0.0, 0.0], algebra::dir(d)), Ok(None));
        let cap = turn_within(1.383_936_599_125_555_4e-9, 0.1095, 1.0, 0.0, 0.999_641_8);
        assert!((cap - 7.586e-8).abs() < 1e-11, "{cap:e}");
        assert!(cap > 1.231e-9);
        // a bound past the field's length holds no angle: a quarter turn
        assert_eq!(
            turn_within(1.0, 0.1, 1.0, 0.0, 1.0),
            core::f64::consts::FRAC_PI_2
        );
    }

    #[test]
    fn the_uv_side_is_rational_only_for_the_arc() {
        let pts = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
        ];
        let one = |w: &[f64]| TSide {
            brk: vec![0.0, 1.0],
            pieces: vec![(pts.to_vec(), w.to_vec())],
        };
        let Some(Curve2::Nurbs(c)) = one(&[1.0, 0.5, 1.0]).chart_curve() else {
            panic!("a curve");
        };
        assert_eq!(c.weights(), Some([1.0, 0.5, 1.0].as_slice()));
        let Some(Curve2::Nurbs(c)) = one(&[1.0; 3]).chart_curve() else {
            panic!("a curve");
        };
        assert_eq!(c.weights(), None);
        assert!(one(&[1.0; 3]).jet(&Curve2::Nurbs(c), 1, 0.5).is_none());
        assert!(tangent_numerator(&[Point3::ORIGIN; 4], &[1.0, 2.0, 1.0, 1.0]).is_none());
    }

    /// WR-300: the corner vertex beyond the parabola (on its convex side, between it and the
    /// rails' crossing) triggers the replacement, one on the concave side does not; the cubic
    /// starts and ends on the rails' ends, leaves and arrives along them, and is C2 at its
    /// knot.
    #[test]
    fn wr300_runs_only_with_the_vertex_on_the_convex_side_and_its_cubic_meets_the_rails() {
        // rails: from s = (3, -1) toward V along -x, from e = (-1, 3) toward V along -y;
        // their crossing x = (-1, -1)
        let (s, e) = (Point2::new(3.0, -1.0), Point2::new(-1.0, 3.0));
        let (ds, de) = (Vec2::new(-1.0, 0.0), Vec2::new(0.0, -1.0));
        let (pts, w) = interpolant(s, e, ds, -de).unwrap();
        let side = TSide {
            brk: vec![0.0, 1.0],
            pieces: vec![(pts, w)],
        };
        // the arc's middle is (-1 + 4 (1 - 1/sqrt 2), ...) = (0.17, 0.17): the origin lies
        // between it and the crossing
        assert_eq!(
            side.vertex_on_convex_side(Point2::new(0.0, 0.0)),
            Some(true)
        );
        assert_eq!(
            side.vertex_on_convex_side(Point2::new(0.5, 0.5)),
            Some(false)
        );
        let x = meeting(s, ds, e, de).unwrap();
        assert!(x.distance(Point2::new(-1.0, -1.0)) < 1e-15);
        let c = wr300_cubic(s, ds, e, de, x).unwrap();
        let cc = c.chart_curve().unwrap();
        let (p0, d0, _) = c.jet(&cc, 0, 0.0).unwrap();
        let (p1, d1, _) = c.jet(&cc, 1, 1.0).unwrap();
        assert!(p0.distance(s) < 1e-15 && p1.distance(e) < 1e-15);
        assert!((d0.x * ds.y - d0.y * ds.x).abs() < 1e-12 && d0.dot(ds) > 0.0);
        assert!((d1.x * de.y - d1.y * de.x).abs() < 1e-12 && d1.dot(de) < 0.0);
        // C2 at the knot (each piece's parameter is half the curve's)
        let ((a, da, dda), (b, db, ddb)) =
            (c.jet(&cc, 0, 1.0).unwrap(), c.jet(&cc, 1, 0.0).unwrap());
        assert!(a.distance(b) < 1e-15 && (da - db).length() < 1e-12);
        assert!((dda - ddb).length() < 1e-12);
        // the first arm is 0.3 of the way to the crossing
        let (q, _) = c.pieces.first().unwrap();
        assert!(q[1].distance(Point2::new(1.8, -1.0)) < 1e-15);
        assert!(c.chart_curve().is_some());
    }

    /// The side's jet is scx-curve's (row `PF1633`): on the arc side (a quarter circle of
    /// radius 2 about `(2, -2)`) every point is on the circle, the first derivative square to
    /// the radius and the curvature `1/2` toward the centre; on two pieces each piece's
    /// derivatives are in its own parameter.
    #[test]
    fn the_sides_jet_is_scx_curves_in_each_pieces_parameter() {
        let (s, e) = (Point2::new(0.0, -2.0), Point2::new(2.0, 0.0));
        let (pts, w) = interpolant(s, e, Vec2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap();
        let arc = TSide {
            brk: vec![0.0, 1.0],
            pieces: vec![(pts, w)],
        };
        let cc = arc.chart_curve().unwrap();
        let o = Point2::new(2.0, -2.0);
        for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let (p, d1, d2) = arc.jet(&cc, 0, t).unwrap();
            assert!((p.distance(o) - 2.0).abs() < 1e-14, "t {t}");
            assert!((p - o).dot(d1).abs() < 1e-13 * d1.length(), "t {t}");
            let k = (d1.x * d2.y - d1.y * d2.x) / (d1.length() * d1.dot(d1));
            assert!((k.abs() - 0.5).abs() < 1e-12, "t {t}: {k}");
            assert!((o - p).dot(d2 - d1 * (d2.dot(d1) / d1.dot(d1))) > 0.0);
        }
        // two pieces of one line over [0, 0.25, 1]: the derivative is the piece's chord
        let line = TSide {
            brk: vec![0.0, 0.25, 1.0],
            pieces: vec![
                (
                    vec![Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)],
                    vec![1.0; 2],
                ),
                (
                    vec![Point2::new(1.0, 0.0), Point2::new(4.0, 0.0)],
                    vec![1.0; 2],
                ),
            ],
        };
        let cl = line.chart_curve().unwrap();
        let (p, d1, d2) = line.jet(&cl, 1, 0.5).unwrap();
        assert!(p.distance(Point2::new(2.5, 0.0)) < 1e-15);
        assert!((d1 - Vec2::new(3.0, 0.0)).length() < 1e-14 && d2.length() < 1e-14);
        let (p, d1, _) = line.jet(&cl, 0, 1.0).unwrap();
        assert!(p.distance(Point2::new(1.0, 0.0)) < 1e-15);
        assert!((d1 - Vec2::new(1.0, 0.0)).length() < 1e-14);
    }
}
