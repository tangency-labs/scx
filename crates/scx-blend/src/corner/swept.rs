// Written for solidcorex. Apache-2.0.
//! The swept turn (row `PT8b`; the pin's `blend_corner::swept`, its BL15 turn option): two
//! constant rounds of one radius that turn at a sharp straight side edge, square to both
//! rounded edges on a plane, end on their own sections through the side edge, and the
//! corner's face is the end section revolved about that edge, an exact torus G1 to both
//! rounds and to their shared face.
//!
//! **Where.** [`classify`] is the pin's `classify_swept`, its refusals in its order
//! ([`SweptRefusal`]): one closed round, a vertex of other than three edges, rounds that
//! share no face, rounds of both convexities, rounds that are not ball rounds of one radius,
//! a side edge of the rounds' own convexity (no radius passes it: the edge must be rounded
//! first, at least at the rounds' radius), a tangent side edge, and a side edge that is not a
//! line square (within the tolerance over the radius) to both rounded edges on a plane
//! shared face. The ball can circle the side edge only where its own side of the faces there
//! is the wide one: a concave round's ball lies in the air and a convex round's in the
//! material, so the turn passes where the side edge and the rounds differ in convexity (a
//! boss base's concave rounds about its convex upright edge) and is refused where they agree
//! (a pocket rim's concave rounds at its concave corner edge).
//!
//! **The torus.** Each round's ball at its section through the side edge is centred at
//! `C_i`, the foot of the vertex on the round's axis (the section square to the edge holds
//! the side edge, which is square to it). With `O` the common foot of the `C_i` on the side
//! edge and `R = |C_i - O|`, the ball turning about the edge sweeps the torus
//! `O + (R + r cos v)(cos u X + sin u Y) + r sin v Z`. Square to a plane shared face, the
//! side edge is that face's normal and each wall holds it, so `O` is the side edge's point
//! `r` off the shared face, where both rounds' rails on the walls end, and `R = r`: a horn
//! torus whose pole is that point (the pin's horn case, which its square cases always take).
//! The face is bounded by the two end sections (meridians from the pole to the shared face),
//! the arc on the shared face about the side edge, and the pole, a collapsed edge.
//!
//! **Deviations.** The pin's tangency test reads the walls' normals against its corner's
//! angle; here the knife-edge rule (`chain::decide_sides`, [`crate::chain`]'s rounding) reads
//! the side edge's convexity from wall 1's outward normal against round 2's edge, and calls
//! it tangent where that does not show. The torus is built where each round is a cylinder (a
//! line between planes) or a torus (an arc on the shared plane against a cylinder wall about
//! its own axis, a D boss's base: blend-corners3 slice 1), whose section through the vertex
//! is the meridian half-plane there, or a net round (a support stored as a net, an ellipse's
//! or a spline's extrusion). There the ball touches the wall at the pole itself: the side
//! edge is a line of the wall square to the shared plane, so the ball standing `r` off the
//! wall's normal at the pole is `r` off both supports whatever the wall does elsewhere, and
//! its section holds both contacts ([`net_section`]). Its rails are trimmed at their feet of
//! those contacts and its end section's pcurve is fitted on its net. So a net wall sweeps as
//! the plane or the cylinder beside it does (row `PF7014`: a turn between a net's round and a
//! plane's was mitred under the default, the blend's other corners swept), and so do two net
//! rounds under the default. A net wall's normal is read at the pole only where the side edge
//! reaches it ([`reaches`]). The shared face may be a net where the torus's arc is proved to
//! lie on it with the net's normal along the side edge all the way
//! ([`crate::setback::flat_on`]); the net is not read as a plane, so nothing changes with
//! geometry promotion off. An analytic round of any other wall is refused as not square, where
//! the pin's test asks only for the square side edge and its build then fails where the feet
//! miss: here the route is decided before the build.

use core::fmt;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, UseGeom};
use scx_curve::{Curve, Curve2, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Surface, pcurve_of};

use super::{
    At, Contact, CornerError, CornerFace, SidesFrom, arc, axis, ball_round, bend_of, end_on,
    ends_at, face_at, plane_round, size_of, trim_rail,
};
use crate::flat::Halt;
use crate::setback::flat_on::{self, FlatMiss, FlatOn};
use crate::{BlendAsk, BlendFace, Corner, Plan};

/// Why a swept turn is not built at a turn of two rounds (the pin's `TurnRefusal`, its
/// texts).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SweptRefusal {
    /// One closed round meets itself at the turn: there is no second round.
    OneRound,
    /// The vertex has other than three edges.
    NotThreeEdges,
    /// The two rounds share no face, or the side edge does not part their other faces.
    NoSharedFace,
    /// A round that adds material meets one that takes it off.
    MixedConvexity,
    /// The rounds are not ball rounds of one constant radius.
    NotEqualConstant,
    /// The side edge has the rounds' own convexity: no ball of any radius passes it. The
    /// edge must be rounded first, at a radius of at least `radius`; `edge` is the first
    /// round's edge (the pin's fit edge).
    NoRoom {
        /// The first round's edge.
        edge: EdgeId,
        /// The side edge between the rounds.
        side: EdgeId,
        /// Whether the side edge is concave.
        concave: bool,
        /// The rounds' radius.
        radius: Length,
    },
    /// The side edge's faces meet tangentially at the vertex.
    TangentSide,
    /// The side edge is not a line square to both rounded edges, the shared face is not a
    /// plane (or a net flat along the torus's arc), or a round is neither a cylinder, a torus
    /// about its arc's axis nor a net round whose side edge is at least the radius long.
    NotSquare,
    /// The turn is so near straight that the torus's arc on the shared face, `arc` (the
    /// radius times the turn's sine), is within the section tolerance: its two meridians are
    /// one rib and there is no face between them (row `PF505`). The mitre there stands from
    /// the ball's corner by the radius times the turn's cube over 12, far within it.
    NearStraight {
        /// The torus's arc across the turn.
        arc: Length,
    },
    /// A round's edge is no longer than the radius (within the tolerance) and its far end is
    /// another corner of the blend: that corner's trim may reach the swept section, so the
    /// turn is not swept (the pin's Auto mitres the notched loop,
    /// `s3267-round-notched-top-loop-auto-turn`; a notch side exactly the radius long, row
    /// `PF2130`, where the trim meets the section on it).
    ShortRound {
        /// The short round's edge.
        edge: EdgeId,
        /// The distance between its ends.
        length: Length,
    },
}

impl SweptRefusal {
    /// This refusal with each edge it names read by `to`.
    pub(crate) fn edges_as(&mut self, to: &dyn Fn(EdgeId) -> EdgeId) {
        if let Self::NoRoom { edge, .. } | Self::ShortRound { edge, .. } = self {
            *edge = to(*edge);
        }
        if let Self::NoRoom { side, .. } = self {
            *side = to(*side);
        }
    }
}

impl SweptRefusal {
    /// What kind of failure: [`SweptRefusal::NoRoom`] refuses the asks (their size is not
    /// the cause, the sharp edge is), the rest are not built yet.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoRoom { .. } => ErrorKind::Refused,
            _ => ErrorKind::Unsupported,
        }
    }
}

impl fmt::Display for SweptRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OneRound => write!(
                f,
                "a swept turn is built between two rounds (not yet where one closed round \
                 meets itself)"
            ),
            Self::NotThreeEdges => write!(
                f,
                "a swept turn is built where three edges meet (not yet at a corner of four)"
            ),
            Self::NoSharedFace => {
                write!(f, "a swept turn is built where the two rounds share a face")
            }
            Self::MixedConvexity => write!(
                f,
                "a swept turn is built between rounds of one convexity (not yet between a \
                 round that adds material and one that takes it off)"
            ),
            Self::NotEqualConstant => write!(
                f,
                "a swept turn is built between constant rounds of one radius (not yet between \
                 unequal or variable rounds)"
            ),
            Self::NoRoom {
                concave, radius, ..
            } => write!(
                f,
                "a swept turn cannot pass the sharp {} corner edge between the rounds; round \
                 that edge at a radius of at least {} first",
                if *concave { "concave" } else { "convex" },
                radius.mm()
            ),
            Self::TangentSide => write!(
                f,
                "a swept turn is built at a sharp side edge (not at a tangent seam)"
            ),
            Self::NotSquare => write!(
                f,
                "a swept turn is built where the side edge is straight and square to both \
                 rounded edges on a plane (not yet at a curved or drafted side edge)"
            ),
            Self::NearStraight { arc } => write!(
                f,
                "a swept turn is built where its torus spans more than the section tolerance \
                 across the turn (here {}: the turn is too near straight)",
                arc.mm()
            ),
            Self::ShortRound { length, .. } => write!(
                f,
                "a swept turn is built where each round runs further than its radius to the next \
                 corner (here {} long)",
                length.mm()
            ),
        }
    }
}

/// The unit normal of `face` out of the material at the end of `side` on vertex `v`, read
/// from `side`'s pcurve on the face.
fn outward_at(body: &Brep, side: EdgeId, face: FaceId, v: scx_brep::VertexId) -> Option<Vec3> {
    let edge = body.edge(side)?;
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return None;
    };
    let (t, approach) = if edge.start().id() == v {
        (interval.min(), Approach::Above)
    } else {
        (interval.max(), Approach::Below)
    };
    let u = edge.uses().find(|u| u.face().id() == face)?;
    let UseGeom::Pcurve { curve, .. } = u.geom() else {
        return None;
    };
    let f = u.face();
    let n = Vec3::from(f.surface().normal(curve.point(t), [approach; 2])?);
    Some(if f.shell(FaceSide::Front).region().is_solid() {
        -n
    } else {
        n
    })
}

/// Why [`turn`] gives no swept turn.
enum Unturned {
    /// The swept turn is not built there.
    Refused(SweptRefusal),
    /// The budget ran out or the call was stopped.
    Halted(Halt),
}

impl From<SweptRefusal> for Unturned {
    fn from(why: SweptRefusal) -> Self {
        Self::Refused(why)
    }
}

impl From<Halt> for Unturned {
    fn from(h: Halt) -> Self {
        Self::Halted(h)
    }
}

/// Whether the normal of `face` may be read `up` from an end of its straight edge `side`: a
/// plane's or a cylinder's is the same all along the line, any other surface's is read only
/// where the edge runs that far.
fn reaches(body: &Brep, side: EdgeId, face: FaceId, up: f64) -> bool {
    let same = body
        .face(face)
        .is_some_and(|f| matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)));
    same || body
        .edge(side)
        .is_some_and(|e| (e.end().point() - e.start().point()).length() >= up)
}

/// The unit normal of `face` out of the material on the straight edge `side`, `up` from its
/// end `v`, read from `side`'s pcurve on the face. `None` where the edge is shorter, unless
/// the normal is the same all along it ([`reaches`]).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn outward_up(
    body: &Brep,
    side: EdgeId,
    face: FaceId,
    v: scx_brep::VertexId,
    up: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, Halt> {
    if !reaches(body, side, face, up) {
        return Ok(None);
    }
    let Some(edge) = body.edge(side) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let (from, to) = if edge.start().id() == v {
        (edge.start().point(), edge.end().point())
    } else {
        (edge.end().point(), edge.start().point())
    };
    let Some(way) = (to - from).normalized() else {
        return Ok(None);
    };
    let want = from + way.as_vec() * up;
    let inversion = match curve.invert_within(want, Some(interval), budget, stop) {
        Ok(x) => x,
        Err(scx_curve::CurveError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
        Err(scx_curve::CurveError::Stopped) => return Err(Halt::Stopped),
        Err(_) => return Ok(None),
    };
    let at = curve.foot_within(interval, want, inversion).at;
    let approach = if at < interval.max() {
        Approach::Above
    } else {
        Approach::Below
    };
    let read = || {
        let u = edge.uses().find(|u| u.face().id() == face)?;
        let UseGeom::Pcurve { curve, .. } = u.geom() else {
            return None;
        };
        let f = u.face();
        let n = Vec3::from(f.surface().normal(curve.point(at), [approach; 2])?);
        Some(if f.shell(FaceSide::Front).region().is_solid() {
            -n
        } else {
            n
        })
    };
    Ok(read())
}

/// Whether the pin's swept turn builds `corner`, a turn of two rounds of `plan` (planned
/// from `asks` on `body`): `Ok` where it does, else why not, in the pin's order.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn classify(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<(), SweptRefusal>, Halt> {
    match passes(body, plan, asks, corner, budget, stop) {
        Ok(()) => Ok(Ok(())),
        Err(Unturned::Refused(why)) => Ok(Err(why)),
        Err(Unturned::Halted(h)) => Err(h),
    }
}

/// [`classify`], its two kinds of answer in one.
fn passes(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), Unturned> {
    let (common, normal, radius) = turn(body, plan, asks, corner, budget, stop)?;
    let v = corner.vertex();
    let tol = body.resolution().approx().mm();
    for &e in corner.blended() {
        if let Some(length) = short_round(body, plan, asks, e, v, radius.mm() + tol) {
            return Err(Unturned::Refused(SweptRefusal::ShortRound {
                edge: e,
                length: Length::from_mm(length),
            }));
        }
        // the far corner's mitre on the shared face reaching back past this turn's section
        // (a notch's side edge 0.0564 long ending on a pin's rim, whose round's rail on the
        // top runs 0.06 back along it at r 0.05: PF3030)
        if let Some(o) = mitred_with(body, plan, asks, e, v, (common, normal), budget, stop)?
            && let Some(length) = mitred_past(body, plan, asks, (e, o), v, (common, normal))
        {
            return Err(Unturned::Refused(SweptRefusal::ShortRound {
                edge: e,
                length: Length::from_mm(length),
            }));
        }
    }
    Ok(())
}

/// [`classify`] up to its rounds' far ends: the turn's own refusals, in the pin's order, and
/// where it passes them its shared face, its unit normal at the
/// vertex, and the radius.
fn turn(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceId, Vec3, Length), Unturned> {
    let v = corner.vertex();
    let &[e1, e2] = corner.blended() else {
        return Err(SweptRefusal::OneRound.into());
    };
    if e1 == e2 {
        return Err(SweptRefusal::OneRound.into());
    }
    let &[side] = corner.others() else {
        return Err(SweptRefusal::NotThreeEdges.into());
    };
    // the shared face, and each round's other face, the side edge's two
    let (f1, f2) = (body.edge_faces(e1), body.edge_faces(e2));
    let common = f1.iter().copied().find(|f| f2.contains(f));
    let other = |fs: &[FaceId], c: FaceId| match fs {
        [a, b] if *a == c => Some(*b),
        [a, b] if *b == c => Some(*a),
        _ => None,
    };
    let walls = common.and_then(|c| Some((c, other(&f1, c)?, other(&f2, c)?)));
    let fs = body.edge_faces(side);
    let Some((common, w1, w2)) =
        walls.filter(|(_, w1, w2)| w1 != w2 && fs.contains(w1) && fs.contains(w2))
    else {
        return Err(SweptRefusal::NoSharedFace.into());
    };
    let bend = bend_of(plan, e1);
    if bend.is_none() || bend != bend_of(plan, e2) {
        return Err(SweptRefusal::MixedConvexity.into());
    }
    // what the exact torus needs, before the side edge's refusal names a size
    let tol = body.resolution().approx().mm();
    let radius = match (size_of(plan, asks, e1), size_of(plan, asks, e2)) {
        (Some(a), Some(b))
            if ball_round(plan, asks, e1)
                && ball_round(plan, asks, e2)
                && (a.mm() - b.mm()).abs() <= tol =>
        {
            a
        }
        _ => return Err(SweptRefusal::NotEqualConstant.into()),
    };
    // the side edge's convexity: wall 1 against round 2's edge leaving the vertex (the
    // knife-edge rule), tangent where that does not show
    let (Some(n1), Some(n2), Some(t2)) = (
        outward_at(body, side, w1, v),
        outward_at(body, side, w2, v),
        crate::runout::leaving(body, e2, v),
    ) else {
        return Err(SweptRefusal::NotSquare.into());
    };
    let into = n1.dot(t2);
    let concave = bend == Some(crate::Bend::Concave);
    if into.abs() >= crate::chain::ROUNDING {
        let side_concave = into > 0.0;
        if side_concave == concave {
            return Err(Unturned::Refused(SweptRefusal::NoRoom {
                edge: e1,
                side,
                concave: side_concave,
                radius,
            }));
        }
    } else if n1.dot(n2) > 0.0 {
        return Err(SweptRefusal::TangentSide.into());
    }
    // square: the side edge a line, square to both rounded edges within tol / r, on a plane
    let sin_tol = tol / radius.mm();
    let line = body
        .edge(side)
        .and_then(|x| match x.shape() {
            EdgeShape::Curve { curve, interval } => crate::flat::line_of(curve, *interval, tol),
            EdgeShape::Collapsed => None,
        })
        .map(|(_, d)| d)
        .ok_or(SweptRefusal::NotSquare)?;
    let t1 = crate::runout::leaving(body, e1, v);
    let square =
        t1.is_some_and(|t1| line.dot(t1).abs() <= sin_tol && line.dot(t2).abs() <= sin_tol);
    if !square {
        return Err(SweptRefusal::NotSquare.into());
    }
    let floor = body
        .face(common)
        .ok_or(SweptRefusal::NoSharedFace)?
        .surface();
    let normal = match floor {
        Surface::Plane(p) => p.frame().z().as_vec(),
        Surface::Nurbs(_) => outward_at(body, e1, common, v).ok_or(SweptRefusal::NotSquare)?,
        _ => return Err(SweptRefusal::NotSquare.into()),
    };
    // a net round of any wall touches it at the pole, where the side edge reaches it
    for (e, wall) in [(e1, w1), (e2, w2)] {
        let swept = if crate::turn::is_net(plan, e) {
            reaches(body, side, wall, radius.mm())
        } else {
            swept_round(body, e, common, normal, radius.mm(), budget, stop)?
        };
        if !swept {
            return Err(SweptRefusal::NotSquare.into());
        }
    }
    // the torus's arc across the turn, its two meridians' distance on the shared face: within
    // the section tolerance they are one rib, and the build would fail only after the whole
    // blend (row PF505)
    let arc = t1.map_or(0.0, |t1| radius.mm() * t1.cross(t2).length());
    if arc <= body.resolution().xsect().mm() {
        return Err(Unturned::Refused(SweptRefusal::NearStraight {
            arc: Length::from_mm(arc),
        }));
    }
    // a net floor holds the ball all along the torus's arc, proved
    if matches!(floor, Surface::Nurbs(_)) {
        let out = if concave { radius.mm() } else { -radius.mm() };
        let mut feet = [Point3::ORIGIN; 2];
        let at = body.vertex(v).ok_or(SweptRefusal::NotThreeEdges)?.point();
        for (foot, wall) in feet.iter_mut().zip([w1, w2]) {
            let n = outward_up(body, side, wall, v, radius.mm(), budget, stop)?
                .ok_or(SweptRefusal::NotSquare)?;
            *foot = at + n * out;
        }
        let [p, q] = feet;
        let held = match super::arc(at, line, radius.mm(), p, q) {
            Ok((curve, over)) => arc_on_net(
                floor,
                (&curve, over),
                (line, radius.mm()),
                body.resolution(),
                budget,
                stop,
            )?,
            Err(_) => None,
        };
        if held.is_none() {
            return Err(SweptRefusal::NotSquare.into());
        }
    }
    Ok((common, normal, radius))
}

/// The swept torus's arc on the net `floor`, `curve` over `over`, the circle of radius `r` about
/// the side edge's unit direction `axis` between the rails' feet: its pcurve, proved to hold it
/// and to have the net's normal along `axis` all along ([`flat_on::flat_along`]), so that the
/// turning ball touches the floor along that very track, whatever the net does elsewhere.
/// `None` where that is not proved.
///
/// The route is read by it from the walls' normals, and the turn is built with the pcurve it
/// gives of the arc between the rails' own ends. The pcurve is the fit always, never a control
/// row's closed form: a row within the tolerance of the arc may have another normal there.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
// perf: on a net floor the arc is fitted and its normal proved at each reading of the corner's
// route, and again for the arc that is built
fn arc_on_net(
    floor: &Surface,
    (curve, over): (&Curve, Extent1d),
    (axis, r): (Vec3, f64),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FlatOn>, Halt> {
    let Some(ahead) = (curve.point(over.max()) - curve.point(over.min())).normalized() else {
        return Ok(None);
    };
    // a normal off by a slip moves the ball's foot by the radius times it at least
    let size = r * over.length().max(1.0);
    halted(flat_on::flat_along(
        floor,
        (curve, over),
        (axis, ahead.as_vec(), size),
        res,
        budget,
        stop,
    ))
}

/// A flat proof's answer, `None` where it does not hold.
fn halted<T>(held: Result<T, FlatMiss>) -> Result<Option<T>, Halt> {
    match held {
        Ok(x) => Ok(Some(x)),
        Err(FlatMiss::Exhausted(x)) => Err(Halt::Exhausted(x)),
        Err(FlatMiss::Stopped) => Err(Halt::Stopped),
        Err(_) => Ok(None),
    }
}

/// Whether the corner of `plan` at `v` is a swept turn ([`turn`] and [`short_round`] pass
/// it), read without its own far ends' mitres (which would read this corner again).
fn sweeps(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: scx_brep::VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let Some(corner) = plan.corners().iter().find(|c| c.vertex() == v) else {
        return Ok(false);
    };
    let tol = body.resolution().approx().mm();
    match turn(body, plan, asks, corner, budget, stop) {
        Ok((_, _, radius)) => Ok(corner
            .blended()
            .iter()
            .all(|&e| short_round(body, plan, asks, e, v, radius.mm() + tol).is_none())),
        Err(Unturned::Refused(_)) => Ok(false),
        Err(Unturned::Halted(h)) => Err(h),
    }
}

/// The one other round on `common` (its unit normal `n`) at the far end of `e` from `v`, where
/// the two are mitred there and [`mitred_past`] can read it: of `e`'s bend, its section the
/// same all along ([`swept_round`]), and that corner no swept turn itself ([`sweeps`]).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
#[allow(clippy::too_many_arguments)]
fn mitred_with(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    e: EdgeId,
    v: scx_brep::VertexId,
    (common, n): (FaceId, Vec3),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, Halt> {
    let Some([s, t]) = body.edge(e).map(scx_brep::Edge::ends) else {
        return Ok(None);
    };
    let far = if s == v { t } else { s };
    let Some(end) = body.vertex(far) else {
        return Ok(None);
    };
    let mut others = end
        .edges()
        .map(scx_brep::Edge::id)
        .filter_map(|o| Some((o, size_of(plan, asks, o)?)))
        .filter(|(o, _)| *o != e);
    let (Some((o, r)), None) = (others.next(), others.next()) else {
        return Ok(None);
    };
    let read = body.edge_faces(o).contains(&common)
        && bend_of(plan, o) == bend_of(plan, e)
        && swept_round(body, o, common, n, r.mm(), budget, stop)?
        && !sweeps(body, plan, asks, far, budget, stop)?;
    Ok(read.then_some(o))
}

/// The distance between the ends of round `e` from `v` where the mitre at its far end
/// crosses its rail on the plane `common` at or before the swept turn's section through `v`
/// (within `tol`): that mitre's trim then runs past the turn's section (the pin's Auto falling
/// back to the mitre for "a round shorter than its radius between a swept turn and a mitre",
/// decided here up front). [`short_round`]'s radius bound holds for a square line beside it;
/// this reads the crossing where the far end has one other round `o` ([`mitred_with`]) on `common`, both rounds
/// of one bend, `o` one a swept turn's section cuts ([`swept_round`]: a line between planes,
/// a circle against a cylinder about its axis, or any curve against a wall extruded along the
/// plane's normal, an ellipse's or a spline's), so the angle between its faces, and with it
/// its rail's width `w = r tan(beta / 2)` in from its edge (`beta` the angle between the
/// faces' outward normals), is the same all along it. The mitre is the crossing of the two
/// rails, and `o`'s rail bounds its band on `common`, the points within `w` of `o`'s edge: so
/// the crossing lies at or before the section exactly where `e`'s rail there, moved `tol` on
/// toward the far end, is at most `w` from `o`'s edge toward its face, or beyond the edge
/// (signed, review N1). Its foot on `o`'s piece gives the line read against: the edge there,
/// past the far end the edge's tangent line there (the mitre runs `o`'s round on past its
/// end, review F1: an obtuse far corner with a wider far round), past the other end the
/// end itself, unsigned. `e`'s rail must run toward that line, and rails parallel within
/// `tol` over the edge's length (a split edge running on past the far end) are not read,
/// as main's line-line closed form was guarded. `e` is any round the
/// turn takes (a line, an arc, a net curve): its rail point at the section is its edge's
/// point at `v` moved its own width square to it in the plane (PF3352). `None` where the far
/// end is no such mitre (a swept turn there, [`sweeps`], ends on its own section; two other
/// rounds there are a ball), or the crossing is past the section.
fn mitred_past(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    (e, o): (EdgeId, EdgeId),
    v: scx_brep::VertexId,
    (common, n): (FaceId, Vec3),
) -> Option<f64> {
    let tol = body.resolution().approx().mm();
    let [s, t] = body.edge(e)?.ends();
    let far = if s == v { t } else { s };
    let (a, z) = (body.vertex(v)?.point(), body.vertex(far)?.point());
    let length = (z - a).length();
    let concave = bend_of(plan, e)? == crate::Bend::Concave;
    // a round's rail on `common` at end `at` of its edge: the unit direction into the face
    // square to the edge, and the rail's distance from the edge
    let rail = |x: EdgeId, at: scx_brep::VertexId| -> Option<(Vec3, f64)> {
        let r = size_of(plan, asks, x)?.mm();
        let wall = body.edge_faces(x).into_iter().find(|f| *f != common)?;
        let (nc, nw) = (
            outward_at(body, x, common, at)?,
            outward_at(body, x, wall, at)?,
        );
        // the face runs from a convex edge against its wall's outward normal, and from a
        // concave one with it
        let flat = nw - n * n.dot(nw);
        let into = (if concave { flat } else { -flat }).normalized()?.as_vec();
        let width = r * nc.cross(nw).length() / (1.0 + nc.dot(nw));
        width.is_finite().then_some((into, width))
    };
    // `e`'s rail at the section through `v`, `tol` on toward the far end
    let (me, we) = rail(e, v)?;
    let toward = crate::runout::leaving(body, e, v)?;
    let p = a + me * we + toward * tol;
    let (mo, wo) = rail(o, far)?;
    let EdgeShape::Curve { curve, interval } = body.edge(o)?.shape() else {
        return None;
    };
    // the foot on `o`'s piece: in closed form for the analytic kinds, a certified search
    // over a spline's Bezier pieces (it ends on its own gap, so no budget caps it here; a
    // spline whose weights are not all positive is not read, as main)
    // perf: one inversion of `o`'s curve per swept-classified round whose far end is a mitre
    let Ok(inversion) =
        curve.invert_within(p, Some(interval), &mut Budget::unlimited(), &Stop::new())
    else {
        return None;
    };
    let foot = curve.foot_within(interval, p, inversion);
    // `o`'s parameter at the far end, and the side of `o`'s edge its face lies on at `at`:
    // square to its tangent in the plane, toward `mo` at the far end
    let at_far = if body.edge(o)?.start().id() == far {
        interval.min()
    } else {
        interval.max()
    };
    let square = |at: f64| -> Option<Vec3> {
        let side = if at < interval.max() {
            Approach::Above
        } else {
            Approach::Below
        };
        let t = Vec3::from(curve.tangent_dir(at, side)?);
        n.cross(t).normalized().map(scx_num::math::UnitVec3::as_vec)
    };
    // `mo` is square to the edge in the plane, so this is +-1: only its sign is read
    let flip = square(at_far)?.dot(mo);
    if !(flip != 0.0) {
        return None;
    }
    // the line `o`'s rail is read against near `p`, a point on `o`'s edge and the unit
    // direction square to it toward its face: at an inside foot the edge there; past the
    // far end the mitre's extension of `o`'s round, its edge's tangent line there; past the
    // other end (the round running on away from the mitre) none
    let (q, m) = match inversion {
        Inversion::Inside(_) => (foot.point, square(foot.at)? * flip.signum()),
        // an elliptic edge's other nearest point, on the edge where its ellipse's is not
        Inversion::Outside(_) if interval.min() < foot.at && foot.at < interval.max() => {
            (foot.point, square(foot.at)? * flip.signum())
        }
        Inversion::Outside(_) if foot.at == at_far => (z, mo),
        Inversion::Outside(_) => return (foot.distance <= wo).then_some(length),
    };
    // `e`'s rail runs toward `o`'s edge across that line's band (`k < 0`); it is read to
    // within `tol`, so rails parallel within the tolerance over the edge's length (a split
    // edge running on past the far end) have no crossing the reading decides. The crossing
    // is at or before the section where `p`'s signed offset from `o`'s edge toward its face
    // is at most `wo`: beyond `o`'s edge (offset below zero) it has already crossed
    let k = toward.dot(m);
    if !(-k * length > tol) {
        return None;
    }
    ((p - q).dot(m) <= wo).then_some(length)
}

/// Whether `point`, known to within `bound`, is proved out of the reach of the swept turn at
/// `corner` whose rounds have radius `radius` (row `PF2594`): farther than the radius from
/// its side edge's line, plus `bound` and the body's approximation tolerance.
///
/// **Proof.** The swept face is a horn torus about the side edge with `R = r`, its patch
/// running from the pole (on the side edge, distance 0) to its contact with the shared face
/// (the ball's centre's foot, distance `R = r`), so every point of it, its rails among them,
/// lies within `r` of that line: `r (1 + cos v)` over the patch's `v`, a quarter turn from
/// the pole. A net round's ball at its section is the same horn ball ([`net_section`]), its
/// end section fitted to within the approximation tolerance. So no crossing of the swept
/// turn's rails or face lies farther out; the squared distances are compared in outward
/// rounded intervals. `false` where the comparison does not decide, or the side edge is not
/// stored as a line: a NURBS line's origin is carried back to parameter 0 and rounded there
/// ([`Curve::as_line`]), off the edge by an amount no term here holds.
pub(crate) fn out_of_reach(
    body: &Brep,
    corner: &Corner,
    radius: Length,
    point: Point3,
    bound: f64,
) -> bool {
    let &[side] = corner.others() else {
        return false;
    };
    let within = body.resolution().approx();
    body.edge(side)
        .is_some_and(|e| past_reach(e.shape(), radius, within, point, bound))
}

/// [`out_of_reach`] of the side edge `side`, `within` the body's approximation tolerance.
fn past_reach(side: &EdgeShape, radius: Length, within: Length, point: Point3, bound: f64) -> bool {
    use scx_num::interval::Ivl;
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        ..
    } = side
    else {
        return false;
    };
    let (o, d) = (line.origin(), line.direction());
    let at = |p: f64, q: f64| Ivl::from(p) - Ivl::from(q);
    let [wx, wy, wz] = [at(point.x, o.x), at(point.y, o.y), at(point.z, o.z)];
    let d = [d.x, d.y, d.z].map(Ivl::from);
    let [dx, dy, dz] = d;
    let cross = [wy * dz - wz * dy, wz * dx - wx * dz, wx * dy - wy * dx];
    let sq = |v: [Ivl; 3]| v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    let reach = Ivl::from(radius.mm()) + Ivl::from(bound) + Ivl::from(within.mm());
    // |w x d|^2 > reach^2 |d|^2: the point's distance from the line is past the reach
    (sq(cross) - reach * reach * sq(d)).is_positive()
}

/// The distance between the ends of round edge `e` from `v`, where it is under `least`
/// (the radius plus the tolerance: a round exactly its radius long is short, row `PF2130`)
/// and the far end is a corner of the blend (another asked edge meets it there): that
/// corner's trim reaches back along the rail by up to the radius, past this turn's section.
fn short_round(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    e: EdgeId,
    v: scx_brep::VertexId,
    least: f64,
) -> Option<f64> {
    let [s, t] = body.edge(e)?.ends();
    let far = if s == v { t } else { s };
    let (a, z) = (body.vertex(v)?, body.vertex(far)?);
    let length = (z.point() - a.point()).length();
    let corner = z
        .edges()
        .any(|o| o.id() != e && size_of(plan, asks, o.id()).is_some());
    (length < least && corner).then_some(length)
}

/// The rail ends of face end `x` after its trim, by face.
type Ends = [(FaceId, Point3); 2];

/// The ball of round face `f` at its section through `vertex`, toward its end `k`: its
/// centre, the unit normal of the section's plane pointing past that end, its radius, and
/// for a torus round its axis (a point, the unit direction) and the unit direction from the
/// axis toward the vertex, square to it. A cylinder's section is square to its axis through
/// the vertex's foot on it; a torus's is the meridian half-plane through the vertex, its
/// centre on the spine circle there and its normal the spine's tangent.
#[allow(clippy::type_complexity)]
fn section(
    f: &BlendFace,
    k: usize,
    vertex: Point3,
) -> Result<(Point3, Vec3, f64, Option<(Point3, Vec3, Vec3)>), CornerError> {
    let Some(scx_surface::blend::ExactRound::Torus(t)) = &f.exact else {
        let (c, u) = axis(f, k)?;
        let o = c.frame().origin();
        // the ball at the section through the vertex: the vertex's foot on the axis
        return Ok((o + u * u.dot(vertex - o), u, c.radius().mm(), None));
    };
    let bad = CornerError::NotCylinder { edge: f.lead() };
    let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
    let w = vertex - o;
    let out = (w - z * z.dot(w)).normalized().ok_or(bad)?.as_vec();
    let centre = o + out * t.major().mm();
    // the spine's tangent there, pointing the way the rail runs past its end `k`
    let rail = &f.rails[0];
    let (end, mid) = (
        rail.curve.point(if k == 0 {
            rail.over.min()
        } else {
            rail.over.max()
        }),
        rail.curve.point(rail.over.mid()),
    );
    let u = z.cross(out);
    let way = u.dot(end - mid);
    if !(way.abs() > 0.0) {
        return Err(bad);
    }
    Ok((
        centre,
        if way > 0.0 { u } else { -u },
        t.minor().mm(),
        Some((o, z, out)),
    ))
}

/// Whether the round of `e`, a line, has one section all along beside net faces: each face at
/// it is a plane, or a net whose normal is proved to stay within the tolerance over the radius
/// `r` of what it is at the edge's start, along the edge's own pcurve there
/// ([`flat_on::held_normal`]). Nothing is said of the net away from the edge.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn one_section(
    body: &Brep,
    edge: &scx_brep::Edge<'_>,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let tol = body.resolution().approx().mm();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    let Some(ahead) = crate::flat::line_of(curve, *interval, tol)
        .and_then(|_| (curve.point(interval.max()) - curve.point(interval.min())).normalized())
    else {
        return Ok(false);
    };
    for u in edge.uses() {
        let surface = u.face().surface();
        match surface {
            Surface::Plane(_) => continue,
            Surface::Nurbs(_) => {}
            _ => return Ok(false),
        }
        let UseGeom::Pcurve {
            curve: pc,
            interval: on,
        } = u.geom()
        else {
            return Ok(false);
        };
        let straight;
        let pc = match pc {
            Curve2::Nurbs(c) => c.as_ref(),
            Curve2::Line(_) => {
                let ends = [on.min(), on.max()];
                let made = KnotVector::new(1, vec![ends[0], ends[0], ends[1], ends[1]])
                    .ok()
                    .and_then(|k| {
                        NurbsCurve::new(k, ends.map(|t| pc.point(t).to_array()).to_vec(), None).ok()
                    });
                let Some(made) = made else {
                    return Ok(false);
                };
                straight = made;
                &straight
            }
            _ => return Ok(false),
        };
        let Some(n) = outward_at(body, edge.id(), u.face().id(), edge.start().id()) else {
            return Ok(false);
        };
        let held = flat_on::held_normal(surface, pc, (n, ahead.as_vec(), tol / r), budget, stop);
        if halted(held)?.is_none() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the round of `e`, of radius `r`, beside the face `common` (its unit normal `n`) has
/// one section all along: a line between two planes (a cylinder, [`plane_round`], or nets
/// whose normals hold along it, [`one_section`]), a circle against a cylinder about the
/// circle's own axis (a torus about that axis), or a round against a wall extruded along `n`
/// ([`extruded_along`]: an ellipse's or a spline's extrusion, a net round).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn swept_round(
    body: &Brep,
    e: EdgeId,
    common: FaceId,
    n: Vec3,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    if plane_round(body, e) {
        return Ok(true);
    }
    let Some(edge) = body.edge(e) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(false);
    };
    if let Some(wall) = edge
        .fins()
        .map(|f| f.face)
        .find(|f| *f != common)
        .and_then(|f| body.face(f))
        && !matches!(wall.surface(), Surface::Plane(_) | Surface::Cylinder(_))
        && extruded_along(wall.surface(), n, body.resolution().zone().mm())
    {
        return Ok(true);
    }
    if one_section(body, &edge, r, budget, stop)? {
        return Ok(true);
    }
    let Curve::Circle(c) = curve else {
        return Ok(false);
    };
    let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
    let tol = body.resolution().zone().mm();
    let mut fins = edge.fins().map(|f| f.face);
    let (Some(f0), Some(f1), None) = (fins.next(), fins.next(), fins.next()) else {
        return Ok(false);
    };
    let wall = if f0 == common {
        f1
    } else if f1 == common {
        f0
    } else {
        return Ok(false);
    };
    let on_plane = n.cross(z).length() <= tol / c.radius().mm();
    let coaxial = body.face(wall).is_some_and(|f| match f.surface() {
        Surface::Cylinder(cy) => {
            let (a, d) = (cy.frame().origin(), cy.frame().z().as_vec());
            d.cross(z).length() <= tol / c.radius().mm() && (o - a).cross(d).length() <= tol
        }
        _ => false,
    });
    Ok(on_plane && coaxial)
}

/// Whether `surface` is an extrusion along the unit `d`, its rulings parallel to `d` within
/// `tol` over each ruling's length: a procedural extrusion along `d`, or a NURBS net of
/// degree 1 and two rows across (scx's extrude of a NURBS generator) whose rows are one
/// vector along `d` apart, pair by pair with equal weights (the pin's
/// `IsNurbSurfaceSurfOfExtrusion`, as `scx_ssi`'s extrusion section reads it). Read on the
/// stored control points, so certified: the net lies in their hull.
fn extruded_along(surface: &Surface, d: Vec3, tol: f64) -> bool {
    match surface {
        Surface::Procedural(p) => match p.definition() {
            scx_surface::Definition::Extrusion(x) => x
                .along()
                .normalized()
                .is_some_and(|a| a.as_vec().cross(d).length() <= tol / x.along().length()),
            _ => false,
        },
        Surface::Nurbs(n) => {
            use scx_nurbs_surface::ParamAxis;
            let pts = n.points();
            let swapped = if n.degree(ParamAxis::V) == 1 && pts.ncols() == 2 {
                false
            } else if n.degree(ParamAxis::U) == 1 && pts.nrows() == 2 {
                true
            } else {
                return false;
            };
            let count = if swapped { pts.ncols() } else { pts.nrows() };
            let at = |i: usize, k: usize| if swapped { (k, i) } else { (i, k) };
            (0..count).all(|i| {
                let ((a0, a1), (b0, b1)) = (at(i, 0), at(i, 1));
                let (Some(a), Some(b)) = (pts.get(a0, a1), pts.get(b0, b1)) else {
                    return false;
                };
                let same_weight = n.weights().is_none_or(|w| w.get(a0, a1) == w.get(b0, b1));
                let rung = Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
                same_weight && rung.length() > tol && rung.cross(d).length() <= tol
            })
        }
        _ => false,
    }
}

/// The ball of net round face `f` at its section through `v` (at `vertex`), toward its end
/// `k`, its wall holding the line `side` square to the plane face `common`: its wall's
/// contact is the pole, the side edge's point `r` off the plane, and its plane's the vertex
/// moved `r` along the wall's normal at the pole, so the centre is the vertex moved `r` along
/// both normals, toward the side each rail lies on. The wall's normal is read at the pole,
/// not at the vertex: a wall that is no extrusion turns along the side edge. Gives the
/// centre, the section plane's unit normal pointing past end `k`, the radius, and the two
/// contacts by rail.
#[allow(clippy::too_many_arguments)]
fn net_section(
    body: &Brep,
    f: &BlendFace,
    k: usize,
    v: scx_brep::VertexId,
    vertex: Point3,
    (side, common): (EdgeId, FaceId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point3, Vec3, f64, [Point3; 2]), CornerError> {
    let bad = CornerError::NotNet { edge: f.lead() };
    let r = crate::turn::circle_radius(f).ok_or(bad)?;
    // the plane's normal out of the material at the vertex, the wall's at the pole
    let mut normals = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (n, rail) in normals.iter_mut().zip(&f.rails) {
        *n = if rail.face == common {
            outward_at(body, f.at_vertex(body, v), rail.face, v)
        } else {
            outward_up(body, side, rail.face, v, r, budget, stop).map_err(|h| match h {
                Halt::Exhausted(x) => CornerError::Exhausted(x),
                Halt::Stopped => CornerError::Stopped,
            })?
        }
        .ok_or(bad)?;
    }
    // the side of each support's normal the ball lies on: the other rail's foot of the vertex
    let mut toward = [Vec3::new(0.0, 0.0, 0.0); 2];
    let [r0, r1] = &f.rails;
    for ((slot, n), other) in toward.iter_mut().zip(normals).zip([r1, r0]) {
        let foot = match other.curve.invert_within(vertex, None, budget, stop) {
            Ok(Inversion::Inside(x) | Inversion::Outside(x)) => other.curve.point(x.at),
            Err(scx_curve::CurveError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
            Err(scx_curve::CurveError::Stopped) => return Err(CornerError::Stopped),
            Err(_) => return Err(CornerError::Shape),
        };
        let s = n.dot(foot - vertex);
        if !(s.abs() > 0.0) {
            return Err(CornerError::Shape);
        }
        *slot = if s > 0.0 { n } else { -n };
    }
    // rail i's contact lies off the vertex along the other support's normal
    let contacts = [vertex + toward[1] * r, vertex + toward[0] * r];
    let centre = vertex + (toward[0] + toward[1]) * r;
    let u = toward[0]
        .cross(toward[1])
        .normalized()
        .ok_or(CornerError::Shape)?
        .as_vec();
    let rail = &f.rails[0];
    let (end, mid) = (
        rail.curve.point(if k == 0 {
            rail.over.min()
        } else {
            rail.over.max()
        }),
        rail.curve.point(rail.over.mid()),
    );
    let way = u.dot(end - mid);
    if !(way.abs() > 0.0) {
        return Err(bad);
    }
    Ok((centre, if way > 0.0 { u } else { -u }, r, contacts))
}

/// Solves a swept turn at `v` ([`classify`] routed it): each round trimmed at its section
/// through the side edge (the plane through the vertex square to its axis, a torus round's
/// meridian half-plane through it, [`section`]), the two rails
/// on the walls ending at the torus's pole and the two on the shared face apart; the horn
/// torus about the side edge through the pole meets each round on its end section, a
/// meridian, and the shared face on the arc about the side edge between the two rails'
/// ends there, a new edge.
#[allow(clippy::too_many_arguments)]
pub(crate) fn swept_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: scx_brep::VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFace, CornerError> {
    let at = ends_at(all, v);
    let &[a, b] = at.as_slice() else {
        return Err(CornerError::Faces);
    };
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    // the shared face, and the sharp edge between the two walls
    let (common, side) = {
        let mut read = |x: At| -> Result<(EdgeId, [FaceId; 2]), CornerError> {
            let f = face_at(all, x)?;
            Ok((f.at_vertex(body, v), [f.rails[0].face, f.rails[1].face]))
        };
        let ((ea, fa), (eb, fb)) = (read(a)?, read(b)?);
        let common = fa
            .into_iter()
            .find(|g| fb.contains(g))
            .ok_or(CornerError::Faces)?;
        let side = body
            .vertex(v)
            .ok_or(CornerError::Faces)?
            .edges()
            .map(scx_brep::Edge::id)
            .find(|e| *e != ea && *e != eb)
            .ok_or(CornerError::Faces)?;
        (common, side)
    };
    let mut balls = Vec::with_capacity(2);
    let mut ends: Vec<Ends> = Vec::with_capacity(2);
    for x in [a, b] {
        let f = face_at(all, x)?;
        if f.exact.is_none() {
            // a net round beside an extruded wall: its ball's contacts in closed form, each
            // rail at its own foot of its contact
            let (centre, u, radius, contacts) =
                net_section(body, f, x.2, v, vertex, (side, common), budget, stop)?;
            let edge = f.lead();
            let mut ended = [Point3::ORIGIN; 2];
            for ((rail, slot), want) in f.rails.iter_mut().zip(&mut ended).zip(contacts) {
                crate::turn::trim_net_to(body, rail, x.2, want, reach, res, edge, budget, stop)?;
                *slot = want;
            }
            let [p0, p1] = ended;
            let [r0, r1] = &f.rails;
            ends.push([(r0.face, p0), (r1.face, p1)]);
            balls.push((centre, u, radius));
            continue;
        }
        let (centre, u, radius, about) = section(f, x.2, vertex)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let [r0, r1] = &mut f.rails;
        let mut ended = [Point3::ORIGIN; 2];
        for (rail, slot) in [r0, r1].into_iter().zip(&mut ended) {
            *slot = match about {
                // a cylinder's rail is a line, cut by the section's plane
                None => trim_rail(body, &surface, rail, x.2, centre, u, res, edge)?,
                // a torus's rail is a circle about its axis, cut by the meridian half-plane
                // through the vertex: the circle's point that way, in closed form
                Some((o, z, out)) => {
                    let Curve::Circle(c) = &rail.curve else {
                        return Err(CornerError::Trim { edge });
                    };
                    let at = c.frame().origin();
                    if !((at - o).cross(z).length() <= reach) {
                        return Err(CornerError::Trim { edge });
                    }
                    let want = at + out * c.radius().mm();
                    crate::turn::trim_exact_to(
                        body, &surface, rail, x.2, want, reach, res, edge, budget, stop,
                    )?;
                    let t = if x.2 == 0 {
                        rail.over.min()
                    } else {
                        rail.over.max()
                    };
                    rail.curve.point(t)
                }
            };
        }
        let [p0, p1] = ended;
        let [r0, r1] = &f.rails;
        ends.push([(r0.face, p0), (r1.face, p1)]);
        balls.push((centre, u, radius));
    }
    let (&[ea, eb], &[(ca, ua, r), (cb, ub, rb)]) = (ends.as_slice(), balls.as_slice()) else {
        return Err(CornerError::Faces);
    };
    if !((r - rb).abs() <= reach) {
        return Err(CornerError::Apart {
            gap: (r - rb).abs(),
        });
    }
    // each rail's end on the shared face and on its wall
    let split = |e: Ends| -> Result<(Point3, Point3), CornerError> {
        let on = e
            .iter()
            .find(|(g, _)| *g == common)
            .ok_or(CornerError::Faces)?;
        let off = e
            .iter()
            .find(|(g, _)| *g != common)
            .ok_or(CornerError::Faces)?;
        Ok((on.1, off.1))
    };
    let ((pa, sa), (pb, sb)) = (split(ea)?, split(eb)?);
    // the side edge: square to both axes, through the vertex
    let d = ua
        .cross(ub)
        .normalized()
        .ok_or(CornerError::Shape)?
        .as_vec();
    let foot = |p: Point3| vertex + d * d.dot(p - vertex);
    let (oa, ob) = (foot(ca), foot(cb));
    let gap = (oa - ob).length();
    if !(gap <= reach) {
        return Err(CornerError::AxesApart { gap });
    }
    // the pole: both walls' rails end there, and each ball is r from it (a horn torus)
    let pole = oa;
    for (s, c) in [(sa, ca), (sb, cb)] {
        let gap = (s - pole).length().max(((c - pole).length() - r).abs());
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
    }
    // the torus: z along the side edge, the seam opposite the patch
    let mid = (ca - pole) + (cb - pole);
    let frame = Frame::new(pole, d, -mid).ok_or(CornerError::Shape)?;
    let torus = scx_surface::Torus::horn(frame, Length::from_mm(r), Sense::Forward)
        .map_err(|_| CornerError::Shape)?;
    let surface = Surface::Torus(torus);
    // each round's end section, a meridian from its rail on the shared face to the pole
    let mut ribs = Vec::with_capacity(2);
    for (k, (x, (e, (c, u)))) in [a, b]
        .into_iter()
        .zip([ea, eb].into_iter().zip([(ca, ua), (cb, ub)]))
        .enumerate()
    {
        let [(_, p), (_, q)] = e;
        let (curve, over) = arc(c, u, r, p, q)?;
        if face_at(all, x)?.exact.is_none() {
            // a net round's end section, its pcurve fitted on the net
            let on_corner = pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?;
            ribs.push((k, on_corner));
            let f = face_at(all, x)?;
            let rib = crate::turn::rib_on_net(f, &curve, over, res, budget, stop)?;
            if let Some(end) = f.ends.get_mut(x.2) {
                *end = crate::FaceEnd::Rounded {
                    vertex: v,
                    slot: k,
                    rib,
                };
            }
            continue;
        }
        end_on(all, x, v, k, &curve, over, &surface, res, &mut ribs)?;
    }
    // the arc on the shared face, r about the side edge between the rails' ends there
    let support = body.face(common).ok_or(CornerError::Faces)?.surface();
    let (curve, over) = arc(foot(pa), d, r, pa, pb)?;
    // on a net floor the ball is proved to touch it along the pcurve kept here, about the
    // built axis and at the built size, not only along the arc the route was read on
    let (on_face, on_face_stands) = if let Surface::Nurbs(_) = support {
        let held = arc_on_net(support, (&curve, over), (d, r), res, budget, stop);
        let held = held.map_err(|h| match h {
            Halt::Exhausted(x) => CornerError::Exhausted(x),
            Halt::Stopped => CornerError::Stopped,
        })?;
        let on = held.ok_or(CornerError::ArcOffFloor { face: common })?;
        (Curve2::Nurbs(on.pcurve), Some(Length::from_mm(on.off)))
    } else {
        let pc = pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?;
        (pc, None)
    };
    let contact = Contact {
        face: common,
        on_corner: pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?,
        on_face,
        on_face_stands,
        curve,
        over,
    };
    let like: At = a;
    Ok(CornerFace {
        vertex: v,
        surface,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: vec![contact],
        seams: Vec::new(),
        pole: true,
    })
}

impl scx_brep::Located for SweptRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoRoom { edge, side, .. } => [edge.loci(), side.loci()].concat(),
            Self::ShortRound { edge, .. } => edge.loci(),
            Self::OneRound
            | Self::NotThreeEdges
            | Self::NoSharedFace
            | Self::MixedConvexity
            | Self::NotEqualConstant
            | Self::TangentSide
            | Self::NotSquare
            | Self::NearStraight { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::{EdgeShape, past_reach};
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;

    /// A point 4.999999401 from the side edge, within a round's 5, far from the origin. The
    /// line read off the edge's NURBS form with its knots from 1 is 0.3 off along x, 0.4 along
    /// y, rounded on x, and puts the point past the reach: a NURBS side edge proves nothing,
    /// whichever its knots. A stored line does, on both sides of the reach.
    #[test]
    fn only_a_stored_side_line_proves_a_point_out_of_reach() {
        let p = Point3::new(1_099_511_627_776.0, 0.0, 0.0);
        let along = Vec3::new(30.0, 40.0, 0.0);
        let near = p + Vec3::new(4.0, -2.999_999, -0.000_1);
        let far = p + Vec3::new(8.0, -6.0, 0.0);
        let past = |curve: Curve, over: [f64; 2], point| {
            let interval = Extent1d::new(over[0], over[1]).unwrap();
            let side = EdgeShape::Curve { curve, interval };
            let within = Resolution::default().approx();
            past_reach(&side, Length::from_mm(5.0), within, point, 0.0)
        };
        let q = p + along;
        for from in [0.0, 1.0] {
            let over = [from, from + 100.0];
            let knots = KnotVector::new(1, vec![over[0], over[0], over[1], over[1]]).unwrap();
            let ends = vec![[p.x, p.y, p.z], [q.x, q.y, q.z]];
            let net = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, ends, None).unwrap()));
            let read = Curve::Line(net.as_line().unwrap());
            assert_eq!(
                past(read, over, near),
                from > 0.0,
                "the line read from {from}"
            );
            for point in [near, far] {
                assert!(!past(net.clone(), over, point), "knots from {from}");
            }
        }
        let line = Curve::Line(Line::new(p, along).unwrap());
        assert!(!past(line.clone(), [0.0, 1.0], near));
        assert!(past(line, [0.0, 1.0], far));
    }
}
