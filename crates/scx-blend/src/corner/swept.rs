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
//! is the meridian half-plane there, or a net round against a wall extruded along the side
//! edge (an ellipse's or a spline's extrusion: blend-corners5 slice 1), whose ball at the
//! section through the vertex touches the wall at the pole and the plane at the vertex
//! moved `r` along the wall's normal, in closed form ([`net_section`]); its rails are
//! trimmed at their feet of those contacts and its end section's pcurve is fitted on its
//! net. A round of any other wall (one not proved an extrusion along the side edge) is
//! refused as not square, where the pin's test asks only for the square side edge and its
//! build then fails where the feet miss: here the route is decided before the build. Under
//! the default (`Auto`) a turn whose two rounds are both net rounds (a window rim's joins
//! between extruded walls) is mitred as before; only an asked swept turn sweeps it
//! (deferred for its cost, docs/13).

use core::fmt;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, UseGeom};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, pcurve_of};

use super::{
    At, Contact, CornerError, CornerFace, SidesFrom, arc, axis, ball_round, bend_of, end_on,
    ends_at, face_at, plane_round, size_of, trim_rail,
};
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
    /// plane, or a round is neither a cylinder, a torus about its arc's axis nor a round
    /// against a wall extruded along the side edge.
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

/// The faces of `e`.
fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edge(e)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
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

/// Whether the pin's swept turn builds `corner`, a turn of two rounds of `plan` (planned
/// from `asks` on `body`): `Ok` where it does, else why not, in the pin's order.
///
/// `auto` is the default's choice ([`crate::TurnChoice::Auto`]): there a turn whose two
/// rounds are both net rounds (a join between two extruded walls, such as a window rim's)
/// is mitred, as before the net rounds were swept; only an asked swept turn sweeps it
/// (deferred: the swept turn of two nets costs several times the mitre, docs/13).
pub(crate) fn classify(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    auto: bool,
) -> Result<(), SweptRefusal> {
    let (common, radius) = turn(body, plan, asks, corner, auto)?;
    let v = corner.vertex();
    let tol = body.resolution().approx().mm();
    for &e in corner.blended() {
        if let Some(length) = short_round(body, plan, asks, e, v, radius.mm() + tol) {
            return Err(SweptRefusal::ShortRound {
                edge: e,
                length: Length::from_mm(length),
            });
        }
        // the far corner's mitre on the shared face reaching back past this turn's section
        // (a notch's side edge 0.0564 long ending on a pin's rim, whose round's rail on the
        // top runs 0.06 back along it at r 0.05: PF3030)
        if let Some(length) = mitred_past(body, plan, asks, e, v, common, auto) {
            return Err(SweptRefusal::ShortRound {
                edge: e,
                length: Length::from_mm(length),
            });
        }
    }
    Ok(())
}

/// [`classify`] up to its rounds' far ends: the turn's own refusals, in the pin's order, and
/// where it passes them its shared face and radius.
fn turn(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    auto: bool,
) -> Result<(FaceId, Length), SweptRefusal> {
    let v = corner.vertex();
    let &[e1, e2] = corner.blended() else {
        return Err(SweptRefusal::OneRound);
    };
    if e1 == e2 {
        return Err(SweptRefusal::OneRound);
    }
    let &[side] = corner.others() else {
        return Err(SweptRefusal::NotThreeEdges);
    };
    // the shared face, and each round's other face, the side edge's two
    let (f1, f2) = (faces_of(body, e1), faces_of(body, e2));
    let common = f1.iter().copied().find(|f| f2.contains(f));
    let other = |fs: &[FaceId], c: FaceId| match fs {
        [a, b] if *a == c => Some(*b),
        [a, b] if *b == c => Some(*a),
        _ => None,
    };
    let walls = common.and_then(|c| Some((c, other(&f1, c)?, other(&f2, c)?)));
    let fs = faces_of(body, side);
    let Some((common, w1, w2)) =
        walls.filter(|(_, w1, w2)| w1 != w2 && fs.contains(w1) && fs.contains(w2))
    else {
        return Err(SweptRefusal::NoSharedFace);
    };
    let bend = bend_of(plan, e1);
    if bend.is_none() || bend != bend_of(plan, e2) {
        return Err(SweptRefusal::MixedConvexity);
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
        _ => return Err(SweptRefusal::NotEqualConstant),
    };
    // the side edge's convexity: wall 1 against round 2's edge leaving the vertex (the
    // knife-edge rule), tangent where that does not show
    let (Some(n1), Some(n2), Some(t2)) = (
        outward_at(body, side, w1, v),
        outward_at(body, side, w2, v),
        crate::runout::leaving(body, e2, v),
    ) else {
        return Err(SweptRefusal::NotSquare);
    };
    let into = n1.dot(t2);
    let concave = bend == Some(crate::Bend::Concave);
    if into.abs() >= crate::chain::ROUNDING {
        let side_concave = into > 0.0;
        if side_concave == concave {
            return Err(SweptRefusal::NoRoom {
                edge: e1,
                side,
                concave: side_concave,
                radius,
            });
        }
    } else if n1.dot(n2) > 0.0 {
        return Err(SweptRefusal::TangentSide);
    }
    // square: the side edge a line, square to both rounded edges within tol / r, on a plane
    let sin_tol = tol / radius.mm();
    let line = body.edge(side).and_then(|x| match x.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } => Some(l.direction()),
        _ => None,
    });
    let t1 = crate::runout::leaving(body, e1, v);
    let plane = body
        .face(common)
        .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)));
    let square = match (line.and_then(Vec3::normalized), t1) {
        (Some(d), Some(t1)) => {
            let d = d.as_vec();
            d.dot(t1).abs() <= sin_tol && d.dot(t2).abs() <= sin_tol
        }
        _ => false,
    };
    let (Some(net1), Some(net2)) = (swept_round(body, e1, common), swept_round(body, e2, common))
    else {
        return Err(SweptRefusal::NotSquare);
    };
    if !(square && plane) || (auto && net1 && net2) {
        return Err(SweptRefusal::NotSquare);
    }
    // the torus's arc across the turn, its two meridians' distance on the shared face: within
    // the section tolerance they are one rib, and the build would fail only after the whole
    // blend (row PF505)
    let arc = t1.map_or(0.0, |t1| radius.mm() * t1.cross(t2).length());
    if arc <= body.resolution().xsect().mm() {
        return Err(SweptRefusal::NearStraight {
            arc: Length::from_mm(arc),
        });
    }
    Ok((common, radius))
}

/// Whether the corner of `plan` at `v` is a swept turn ([`turn`] and [`short_round`] pass
/// it), read without its own far ends' mitres (which would read this corner again).
fn sweeps(body: &Brep, plan: &Plan, asks: &[BlendAsk], v: scx_brep::VertexId, auto: bool) -> bool {
    let Some(corner) = plan.corners().iter().find(|c| c.vertex() == v) else {
        return false;
    };
    let tol = body.resolution().approx().mm();
    turn(body, plan, asks, corner, auto).is_ok_and(|(_, radius)| {
        corner
            .blended()
            .iter()
            .all(|&e| short_round(body, plan, asks, e, v, radius.mm() + tol).is_none())
    })
}

/// The length of line round `e` from `v` where the mitre at its far end crosses its rail
/// on the plane `common` at or before the swept turn's section through `v` (within `tol`):
/// that mitre's trim then runs past the turn's section (the pin's Auto falling back to the
/// mitre for "a round shorter than its radius between a swept turn and a mitre", decided here
/// up front). [`short_round`]'s radius bound holds for a square line beside it; this reads the
/// crossing in closed form where the far end has one other round on `common`, a line or a
/// circle about the plane's normal, both rounds of one bend: the rails lie on the plane
/// `w = r tan(beta / 2)` in from their edges (`beta` the angle between the edge's faces'
/// outward normals), a line and a line or a circle. `None` where the far end is no such
/// mitre (a swept turn there, [`sweeps`], ends on its own section), or the crossing is past
/// the section.
fn mitred_past(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    e: EdgeId,
    v: scx_brep::VertexId,
    common: FaceId,
    auto: bool,
) -> Option<f64> {
    let tol = body.resolution().approx().mm();
    let edge = body.edge(e)?;
    if !matches!(edge.shape(), EdgeShape::Curve { curve, .. } if curve.as_line().is_some()) {
        return None;
    }
    let Surface::Plane(plane) = body.face(common)?.surface() else {
        return None;
    };
    let n = plane.frame().z().as_vec();
    let [s, t] = edge.ends();
    let far = if s == v { t } else { s };
    let (a, z) = (body.vertex(v)?.point(), body.vertex(far)?.point());
    let length = (z - a).length();
    let d = (z - a).normalized()?.as_vec();
    // the one other round at the far end, on `common`, of `e`'s bend
    let mut others = body
        .vertex(far)?
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&o| o != e && size_of(plan, asks, o).is_some());
    let o = others.next()?;
    if others.next().is_some()
        || !faces_of(body, o).contains(&common)
        || bend_of(plan, o) != bend_of(plan, e)
        || sweeps(body, plan, asks, far, auto)
    {
        return None;
    }
    let concave = bend_of(plan, e)? == crate::Bend::Concave;
    // a round's rail on `common` at end `at` of its edge: the unit direction into the face
    // square to the edge, and the rail's distance from the edge
    let rail = |x: EdgeId, at: scx_brep::VertexId| -> Option<(Vec3, f64)> {
        let r = size_of(plan, asks, x)?.mm();
        let wall = faces_of(body, x).into_iter().find(|f| *f != common)?;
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
    let (me, we) = rail(e, far)?;
    // `e`'s rail: `a + me we + d s`, `s` from the section through `v`
    let p = a + me * we;
    let cross = match body.edge(o)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => {
            let axis = c.frame().z().as_vec();
            if axis.cross(n).length() > tol / c.radius().mm() {
                return None;
            }
            let (mo, wo) = rail(o, far)?;
            let centre = c.frame().origin();
            let out = z - centre;
            let out = out - n * n.dot(out);
            // the rail's circle: the rim's moved in toward the face's side
            let rho = c.radius().mm() + if mo.dot(out) > 0.0 { wo } else { -wo };
            // |p + d s - centre|^2 = rho^2 in the plane, the root nearest the far end
            let q = p - centre;
            let q = q - n * n.dot(q);
            let b = q.dot(d);
            let disc = b * b - (q.dot(q) - rho * rho);
            if !(disc >= 0.0) {
                return None;
            }
            let root = disc.sqrt();
            let (s0, s1) = (-b - root, -b + root);
            if (s0 - length).abs() <= (s1 - length).abs() {
                s0
            } else {
                s1
            }
        }
        EdgeShape::Curve { curve, .. } if curve.as_line().is_some() => {
            let (mo, wo) = rail(o, far)?;
            // `o`'s rail: its line moved `wo` along `mo` (square to it in the plane); `e`'s
            // crosses it where their offsets along `mo` agree. The rails are read to within
            // `tol`, so the crossing is placed to within `tol / |k|` along `e`: rails parallel
            // within the tolerance over the edge's length (as [`classify`] reads square within
            // the tolerance over the radius) have no crossing on it that the reading decides
            let k = d.dot(mo);
            if !(k.abs() * length > tol) {
                return None;
            }
            (z + mo * wo - p).dot(mo) / k
        }
        _ => return None,
    };
    (cross < tol).then_some(length)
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
/// rounded intervals. `false` where the side edge is not a line (no swept turn there) or the
/// comparison does not decide.
pub(crate) fn out_of_reach(
    body: &Brep,
    corner: &Corner,
    radius: Length,
    point: Point3,
    bound: f64,
) -> bool {
    use scx_num::interval::Ivl;
    let &[side] = corner.others() else {
        return false;
    };
    let Some(line) = body.edge(side).and_then(|x| match x.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } => Some(*l),
        _ => None,
    }) else {
        return false;
    };
    let (o, d) = (line.origin(), line.direction());
    let at = |p: f64, q: f64| Ivl::from(p) - Ivl::from(q);
    let [wx, wy, wz] = [at(point.x, o.x), at(point.y, o.y), at(point.z, o.z)];
    let d = [d.x, d.y, d.z].map(Ivl::from);
    let [dx, dy, dz] = d;
    let cross = [wy * dz - wz * dy, wz * dx - wx * dz, wx * dy - wy * dx];
    let sq = |v: [Ivl; 3]| v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    let reach =
        Ivl::from(radius.mm()) + Ivl::from(bound) + Ivl::from(body.resolution().approx().mm());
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
    let bad = CornerError::NotCylinder { edge: f.edge };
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

/// Whether the round of `e` is one a swept turn's section cuts in closed form: a line
/// between two planes (a cylinder, [`plane_round`]), a circle on the plane `common`
/// between it and a cylinder about the circle's own axis (a torus about that axis), or a
/// round between the plane `common` and a wall extruded along the plane's normal
/// ([`extruded_along`]: an ellipse's or a spline's extrusion, a net round), whose section
/// through the vertex is the ball whose wall contact is the side edge's point `r` off the
/// plane ([`net_section`]). `Some(true)` for such a net round, `Some(false)` for an
/// analytic one, `None` where the round is none of these.
fn swept_round(body: &Brep, e: EdgeId, common: FaceId) -> Option<bool> {
    if plane_round(body, e) {
        return Some(false);
    }
    let edge = body.edge(e)?;
    if let (Some(Surface::Plane(p)), Some(wall)) = (
        body.face(common).map(scx_brep::Face::surface),
        edge.fins()
            .map(|f| f.face)
            .find(|f| *f != common)
            .and_then(|f| body.face(f)),
    ) && !matches!(wall.surface(), Surface::Plane(_) | Surface::Cylinder(_))
        && extruded_along(
            wall.surface(),
            p.frame().z().as_vec(),
            body.resolution().zone().mm(),
        )
    {
        return Some(true);
    }
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
    let tol = body.resolution().zone().mm();
    let mut fins = edge.fins().map(|f| f.face);
    let (Some(f0), Some(f1), None) = (fins.next(), fins.next(), fins.next()) else {
        return None;
    };
    let wall = if f0 == common {
        f1
    } else if f1 == common {
        f0
    } else {
        return None;
    };
    let on_plane = body.face(common).is_some_and(|f| match f.surface() {
        Surface::Plane(p) => p.frame().z().as_vec().cross(z).length() <= tol / c.radius().mm(),
        _ => false,
    });
    let coaxial = body.face(wall).is_some_and(|f| match f.surface() {
        Surface::Cylinder(cy) => {
            let (a, d) = (cy.frame().origin(), cy.frame().z().as_vec());
            d.cross(z).length() <= tol / c.radius().mm() && (o - a).cross(d).length() <= tol
        }
        _ => false,
    });
    (on_plane && coaxial).then_some(false)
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
/// `k`, where its wall is extruded along the side edge, square to the plane `common`
/// ([`swept_round`]): its wall's contact is the pole, the side edge's point `r` off the
/// plane, and its plane's the vertex moved `r` along the wall's normal, so the centre is
/// the vertex moved `r` along both normals, toward the side each rail lies on. Gives the
/// centre, the section plane's unit normal pointing past end `k`, the radius, and the
/// two contacts by rail.
fn net_section(
    body: &Brep,
    f: &BlendFace,
    k: usize,
    v: scx_brep::VertexId,
    vertex: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point3, Vec3, f64, [Point3; 2]), CornerError> {
    let bad = CornerError::NotNet { edge: f.edge };
    let r = crate::turn::circle_radius(f).ok_or(bad)?;
    // each rail's support's normal out of the material at the vertex, from the rounded edge
    let mut normals = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (n, rail) in normals.iter_mut().zip(&f.rails) {
        *n = outward_at(body, f.edge, rail.face, v).ok_or(bad)?;
    }
    // the side of each support's normal the ball lies on: the other rail's foot of the vertex
    let mut toward = [Vec3::new(0.0, 0.0, 0.0); 2];
    let [r0, r1] = &f.rails;
    for ((slot, n), other) in toward.iter_mut().zip(normals).zip([r1, r0]) {
        let foot = match other.curve.invert_within(vertex, None, budget, stop) {
            Ok(scx_curve::Inversion::Inside(x) | scx_curve::Inversion::Outside(x)) => {
                other.curve.point(x.at)
            }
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
    let mut balls = Vec::with_capacity(2);
    let mut ends: Vec<Ends> = Vec::with_capacity(2);
    for x in [a, b] {
        let f = face_at(all, x)?;
        if f.exact.is_none() {
            // a net round beside an extruded wall: its ball's contacts in closed form, each
            // rail at its own foot of its contact
            let (centre, u, radius, contacts) = net_section(body, f, x.2, v, vertex, budget, stop)?;
            let edge = f.edge;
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
        let (surface, edge) = (f.surface.clone(), f.edge);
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
    // the shared face, and each rail's end on it and on its wall
    let common = ea
        .iter()
        .map(|(g, _)| *g)
        .find(|g| eb.iter().any(|(h, _)| h == g))
        .ok_or(CornerError::Faces)?;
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
    let contact = Contact {
        face: common,
        on_corner: pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?,
        on_face: pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?,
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
