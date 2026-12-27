// Written for solidcorex. Apache-2.0.
//! The edge roll (row `LP1-NG2`, the pin's edge support, its commit series): a
//! concave round wider than the face it rolls off, whose far edge is sharp and convex,
//! rolls on that edge. The ball keeps its offset from the kept face and moves along it until
//! it touches the far edge: the round is then the ball rolling between the kept face and the
//! edge (the pin's pipe over the edge's fan, offset by the ball), not the round continued
//! past the edge (the cliff overflow of [`crate::overflow`]).
//!
//! **Closed form.** In the section square to the edge (a line edge) or through its axis (a
//! circle edge), the kept face is a line through the edge's point `P` and the far edge is a
//! point `Q`. The centre `C` is on the kept face's offset by the ball, `|C - Q| = r` (the
//! larger root along the kept face, the first touch rolling in towards `P`). The round is the
//! cylinder (line edge) or the torus (circle edge) the ball's arc from its foot `F` on the
//! kept face to `Q` sweeps; its definition records what the ball touches, the kept face and
//! the far edge ([`MadeBlend::OnEdge`], row `PF2305`, ruled 12-08), with that exact round.
//!
//! **Taken** (the pin's gates, `tangent_rollover`'s `own_edge_concave`, `sharp_far_edge`,
//! `convex_far_edge`, `in_fan`): each chain one edge, concave, its round off a plane face
//! (about a circle edge, or a cylinder or cone coaxial with it, whose meridian is a line from
//! the edge to the far edge as a plane's is; along a line edge, or a convex cylinder along it,
//! row `PF2223`, whose chord from the far edge to the edge lies in the material); the far edge of that face sharp and convex (the face across turns away from the
//! face's material side); the ball's direction from `Q` in the fan between the two faces'
//! outward normals; for a circle, the swept arc clear of the axis (the pin's `clip_at_fold`:
//! a fan past the pipe's fold has no support). A line edge's strip ends on planes square to
//! it, or on the ends below; a circle edge is closed, its faces coaxial. A line edge's kept
//! face is a plane or a cylinder along the edge (row `PF1953`, the pin's prismatic pair of
//! `tangent_rollover_supports`): the centre is then on the kept circle's offset, at `r` from
//! `Q` ([`centre_on_circle`]), and `P F` is the kept circle's arc. The plan leaves a chain
//! these gates take off its face for the roll ([`takes`]), as the pin decides `sharp` before
//! its trace.
//!
//! **Ends** (the pin's `end_rail_on_rolled_edge_end`, its ring tab: the rail ends where the
//! edge rolled on meets the end face, at the side edge's far end, whatever the end face's
//! surface): a line edge's strip may end on any face whose surface the split takes (a plane,
//! cylinder, cone, sphere, torus or NURBS surface), its side edges lines or curves. The region
//! is swept past each end as far as the end's surface may cross it (in closed form for a
//! plane and for a cylinder whose axis is square to the edge and meets its line, the ring
//! about a radial tab; else the end face's own extent along the edge, since the crossing is on
//! it), split by each end's surface and the strip's own lump kept; the round then ends on the
//! end face's surface, as the pin's End on it does. A lump that still reaches a cap of the
//! sweep (the surface does not cross the region within its reach) is not built.
//!
//! An open circle edge (rows `PF2305`, `PF2339`: a boss's foot on a plate it overhangs) ends
//! at each end vertex on a plane parallel to the axis (the plate's side). Through the axis,
//! the turn ends on it exactly. Off the axis, the plane crosses each circle of the section at
//! its own angle (`phi +- acos(-s / rho)`, `s` the axis's distance from it), so the region is
//! turned past the end by the most those crossings move out of the arc plus their spread,
//! cut by the plane and the arc's own lump kept, with the same cap check ([`ArcEnd::past`]).
//!
//! **Built.** The section region `P F (arc) Q`, turned a whole turn about the axis (circle)
//! or extruded along the edge (line), is added to the body by one Boolean union, which
//! reaches only the kept face, the face rolled off, the face across and the strip's end
//! faces. A plan this does not match is left to the routed path (its answer unchanged).
//!
//! **Faces written as nets** (row `PF5502`). The kept face and the face rolled off are read as
//! the plane, cylinder or cone their nets are over the face ([`crate::flat::read_as`]), an end
//! face as the plane its whole net is ([`crate::flat::whole_plane`]: the cut runs on past the
//! face). With geometry promotion disabled (PF6194) a net end cuts the strip itself, and a round
//! that stands on a reading ([`Touch::promoted`]) is refused as one not built: the ball touches
//! the far edge all the same, which the routed path does not know. A Boolean writes every such net of the body as its analytic surface, wherever it
//! lies; that alone is not reaching the face ([`only_read`]).
//!
//! **Not built.** A roll whose gates all passed but whose region cannot be built (the section,
//! the sweep or the union refused, or the union reaching a face outside the reach set or an
//! earlier round) is refused, [`RollWhy::FarEdge`]. The routed path is no second answer to it:
//! it rolls the round on past the far edge, a ball that touches nothing there (until row
//! `PF5502` it was taken, owing `ScxRetry`, RD72, and built that wrong body).
//!
//! **Several** (the pin's `sharp` for rounds proved apart, `Apart` other than `No`, #24374):
//! every chain of the plan off its face so, each touch read on the body asked; their regions
//! are added in the chains' order, each union reaching only the faces some region may reach
//! (or what an earlier union made of them) and never a round an earlier one made. Rounds
//! whose regions meet are refused. Each region is one Boolean union, so the
//! work is the single round's times the chains.
//!
//! **Refused.** A ball whose foot is proved off the kept face (on its surface continued past
//! its boundary, the pin's `rolled_rails_on_their_faces`) touches no face there: the round of
//! that size does not exist, [`RollWhy::OffFace`].

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_bodyq::{Lies, curve_lies_on_face};
use scx_bodyq::{PointClass, classify_point_under};
use scx_boolean::{BooleanError, BooleanOp, Tool, analytic_reading, boolean, split};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide};
use scx_curve::{Circle, Curve, Line};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::blend::{ExactRound, Section, Side, Size, Support};
use scx_surface::{Cylinder, Plane, Surface, SurfaceError, pcurve_of, same_surface};

use crate::carry_on::{stopped, stops};
use crate::chain::{Reading, decide_sides, read};
use crate::flat::{Halt, read_as, whole_plane};
use crate::{
    Bend, BlendAsk, EdgeRoll, InsertError, MadeBlend, MadeCorner, MadeFace, Overflow, Plan,
    RollWhy, TraceError,
};

/// What [`roll`] answers: the body, its changes, the made faces and fills (none).
type Rolled = (Brep, scx_brep::Changes, Vec<MadeFace>, Vec<MadeCorner>);

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The angle (radians) the ball's direction must keep from each face's normal, and the most
/// its angles to the two may differ from the fan's: the edge is sharp past it.
const FAN: f64 = 1e-9;

/// Whether `to` lies strictly inside the fan between unit normals `n0` and `n1` (the pin's
/// `in_fan`): at least `tol` from each and on the short arc between them.
pub(crate) fn in_fan(to: Vec3, n0: Vec3, n1: Vec3, tol: f64) -> bool {
    let Some(d) = to.normalized() else {
        return false;
    };
    let d = *d;
    let angle = |a: Vec3, b: Vec3| fmath::acos(a.dot(b).clamp(-1.0, 1.0));
    let (a0, a1, a01) = (angle(d, n0), angle(d, n1), angle(n0, n1));
    a0 >= tol && a1 >= tol && (a0 + a1 - a01).abs() <= tol
}

/// The ball's centre in the section: on the line `p + m r + t k` (the kept face `p + t k`
/// offset by `r` along the unit `m`), at `r` from `q`, the larger root `t` (the first touch
/// rolling in towards `p`); `None` where the ball misses `q` or touches it only behind `p`.
pub(crate) fn centre_on_edge(p: Point2, k: Point2, m: Point2, q: Point2, r: f64) -> Option<Point2> {
    let b = Point2::new(p.x + m.x * r, p.y + m.y * r);
    let d = Point2::new(b.x - q.x, b.y - q.y);
    let dk = d.x * k.x + d.y * k.y;
    let disc = dk * dk - (d.x * d.x + d.y * d.y - r * r);
    if disc.is_nan() || disc < 0.0 {
        return None;
    }
    let t = -dk + disc.sqrt();
    (t > 0.0 && t.is_finite()).then(|| Point2::new(b.x + k.x * t, b.y + k.y * t))
}

/// The ball's centre and foot in the section where the kept face is the circle about `a` of
/// radius `big` (row `PF1953`: a cylinder along a line edge): the centre on that circle offset
/// by `r` to the ball's side `m` (taken at `p`), at `r` from `q`; of the two such points the
/// one farther along `k` from `p` (the first touch rolling in towards `p`, as
/// [`centre_on_edge`]'s larger root), its foot on the circle ahead of `p` along `k`. `None`
/// where the circles miss, the ball does not fit inside a concave kept face, or the foot is
/// behind `p`.
pub(crate) fn centre_on_circle(
    p: Point2,
    k: Point2,
    m: Point2,
    a: Point2,
    big: f64,
    q: Point2,
    r: f64,
) -> Option<(Point2, Point2)> {
    let pa = sub(p, a);
    let rr = if pa.x * m.x + pa.y * m.y > 0.0 {
        big + r
    } else {
        big - r
    };
    let d = sub(q, a);
    let dl = fmath::hypot(d.x, d.y);
    if rr.is_nan() || rr <= 0.0 || dl.is_nan() || dl <= 0.0 || dl > rr + r || dl < (rr - r).abs() {
        return None;
    }
    let along = (rr * rr - r * r + dl * dl) / (2.0 * dl);
    let h = (rr * rr - along * along).max(0.0).sqrt();
    let (ex, ey) = (
        Point2::new(d.x / dl, d.y / dl),
        Point2::new(-d.y / dl, d.x / dl),
    );
    let at = |s: f64| Point2::new(a.x + ex.x * along + ey.x * s, a.y + ex.y * along + ey.y * s);
    let ahead = |x: Point2| (x.x - p.x) * k.x + (x.y - p.y) * k.y;
    let (c0, c1) = (at(h), at(-h));
    let c = if ahead(c0) >= ahead(c1) { c0 } else { c1 };
    let f = Point2::new(a.x + (c.x - a.x) * big / rr, a.y + (c.y - a.y) * big / rr);
    (ahead(f) > 0.0 && c.x.is_finite() && c.y.is_finite()).then_some((c, f))
}

/// Whether the ball's arc about `c` from `f` to `q` (the short one) reaches the axis `x = 0`
/// of a meridian within `tol` (the pin's fold: the swept round would turn through itself).
pub(crate) fn folds(c: Point2, f: Point2, q: Point2, r: f64, tol: f64) -> bool {
    if c.x - r > tol {
        return false;
    }
    let ang = |p: Point2| fmath::atan2(p.y - c.y, p.x - c.x);
    let (a, b) = (ang(f), ang(q));
    let tau = 2.0 * core::f64::consts::PI;
    let sweep = (b - a) - tau * ((b - a) / tau).round();
    // the arc's point nearest the axis is at angle pi from the centre; it is on the arc
    // where it lies between a and a + sweep, or the arc's ends come close
    let tau = 2.0 * core::f64::consts::PI;
    let to_pi = {
        let s = core::f64::consts::PI - a;
        let s = s - tau * (s / tau).floor();
        if sweep >= 0.0 { s } else { s - tau }
    };
    let on_arc = if sweep >= 0.0 {
        to_pi <= sweep
    } else {
        to_pi >= sweep
    };
    if on_arc {
        return true;
    }
    f.x <= tol || q.x <= tol
}

/// The unit outward normal of face `f` at its point `q` (away from the solid); `None` where it
/// has none there.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn outward_at(
    body: &Brep,
    f: FaceId,
    q: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, Halt> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let s = face.surface();
    budget.charge(1).map_err(Halt::Exhausted)?;
    let foot = match s.invert(q, None, None, budget, stop) {
        Ok(i) => i.foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
        Err(_) => return Ok(None),
    };
    let j = s.jet::<1>(foot, ABOVE);
    let n = j
        .get(1, 0)
        .zip(j.get(0, 1))
        .and_then(|(u, v)| u.cross(v).normalized());
    Ok(n.map(|n| {
        if face.shell(FaceSide::Front).region().is_solid() {
            -*n
        } else {
            *n
        }
    }))
}

/// The unit direction of a straight edge's curve (a line, or a curve proved one by its
/// control points, [`crate::flat::line_of`]).
fn spine_direction(curve: &Curve, over: Extent1d, tol: f64) -> Option<Vec3> {
    let du = match curve {
        Curve::Line(l) => l.direction(),
        _ => crate::flat::line_of(curve, over, tol)?.1,
    };
    du.normalized().map(|d| *d)
}

/// The edge's section: its frame (x, y in the section; z along a line edge, the circle's
/// axis turned to y), and how its points map in and out.
pub(crate) struct Sect {
    pub(crate) frame: Frame,
    pub(crate) circle: bool,
}

impl Sect {
    pub(crate) fn flat(&self, q: Point3) -> Point2 {
        let o = self.frame.origin();
        let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
        Point2::new((q - o).dot(x), (q - o).dot(y))
    }

    pub(crate) fn lift(&self, p: Point2) -> Point3 {
        let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
        self.frame.origin() + x * p.x + y * p.y
    }

    pub(crate) fn vec(&self, v: Vec3) -> Point2 {
        let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
        Point2::new(v.dot(x), v.dot(y))
    }
}

fn sub(a: Point2, b: Point2) -> Point2 {
    Point2::new(a.x - b.x, a.y - b.y)
}

fn cross2(a: Point2, b: Point2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// The section's reach off the axis (its least and greatest `x`): the region `P F (arc) Q`, the
/// arc the short one about `c` of radius `r`, its extremes where it passes the circle's
/// points level with `c`.
fn section_reach(p: Point2, f: Point2, q: Point2, c: Point2, r: f64) -> (f64, f64) {
    let ang = |x: Point2| fmath::atan2(x.y - c.y, x.x - c.x);
    let a = ang(f);
    let tau = core::f64::consts::TAU;
    let sweep = {
        let d = ang(q) - a;
        d - tau * (d / tau).round()
    };
    // whether the arc from `a` through `sweep` passes angle `t`
    let passes = |t: f64| {
        let d = t - a;
        let d = d - tau * (d / tau).floor();
        if sweep >= 0.0 {
            d <= sweep
        } else {
            d - tau >= sweep
        }
    };
    let mut lo = p.x.min(f.x).min(q.x);
    let mut hi = p.x.max(f.x).max(q.x);
    if passes(0.0) {
        hi = hi.max(c.x + r);
    }
    if passes(core::f64::consts::PI) {
        lo = lo.min(c.x - r);
    }
    (lo, hi)
}

pub(crate) fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = body
        .edge(e)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect());
    out.dedup();
    out
}

pub(crate) fn face_edges(body: &Brep, f: FaceId) -> Vec<EdgeId> {
    let mut out: Vec<EdgeId> = body.face(f).map_or_else(Vec::new, |face| {
        face.uses().map(|u| u.record().edge).collect()
    });
    out.sort_unstable();
    out.dedup();
    out
}

/// The ball's touch: the edge, its faces, the section, the points and the radius.
pub(crate) struct Touch {
    pub(crate) edge: EdgeId,
    pub(crate) kept: FaceId,
    /// The kept face's surface as the gates read it: its own, or the plane, cylinder or cone
    /// its NURBS surface is over the face (row `PF5502`).
    pub(crate) kept_as: Surface,
    /// Whether the kept face, the face rolled off or an open arc's end is a NURBS surface read
    /// as an analytic one. That the ball touches the far edge is a fact of the body either way,
    /// but the round is built on those readings, which is geometry promotion (PF6194): with it
    /// disabled [`roll`] refuses the round.
    pub(crate) promoted: bool,
    /// How far the surfaces the round is built on are from the faces' own, at most, together: nets
    /// read as planes, and an end net continued. Counted by [`crate::outline`] only.
    pub(crate) carried: f64,
    /// The nets among a straight edge's two faces, each with a point and the natural unit normal
    /// of the plane the section is read on (row `PF7782`). Read by [`crate::outline`] only.
    pub(crate) nets: Vec<(FaceId, Point3, Vec3)>,
    pub(crate) off: FaceId,
    pub(crate) onto: FaceId,
    /// The far edge the ball touches.
    pub(crate) far: EdgeId,
    /// A circle edge's turn: whole for a closed edge, between its end planes through the axis
    /// for an open arc (row `PF2305`); unread for a line edge.
    pub(crate) turn: Turn,
    pub(crate) sect: Sect,
    pub(crate) spine: Curve,
    pub(crate) over: Extent1d,
    /// Line edges: the strip's end faces; an open circle edge: the faces at its end vertices
    /// (row `PF2305`). And a line edge's length along z.
    pub(crate) ends: Vec<FaceId>,
    pub(crate) length: f64,
    /// A line edge between curved end faces: the run along z, past both, that the region is swept
    /// over uncut ([`crate::outline`], row `PF9129`).
    pub(crate) run: Option<[f64; 2]>,
    /// Line edges: the end faces not square to the edge, which cut the strip's region
    /// (module docs: **Ends**), each with its end's place along the edge from the strip's
    /// start (0 or `length`); empty where both are planes square to it.
    pub(crate) cuts: Vec<(EndCut, f64)>,
    /// How far past an end of the edge the ends' surfaces may cross the region: the farthest
    /// [`EndCut::reach`], 0 with no cuts. Farther than this inside the ends the round and its
    /// foot are the strip's whatever the cuts ([`Touch::foot`]).
    pub(crate) reach: f64,
    /// How far the region is swept past each end before the cuts: [`Self::reach`], or more to
    /// keep the sweep's caps clear of a cut ([`swept_past`]). It bounds no crossing.
    pub(crate) past: f64,
    /// An open circle edge's ends on planes off the axis (row `PF2339`), `[from, to]` of the
    /// turn: each cut and the angle the region is turned past the end before it
    /// ([`ArcEnd::past`]).
    pub(crate) arc_cuts: [Option<(EndCut, f64)>; 2],
    /// A circle edge's stretch of the foot's rail proved between its ends (the whole edge's
    /// unless an end cuts the region, then short of each cut end by its angle past, inside
    /// which the plane crosses the section); `None` where nothing is left.
    pub(crate) arc_foot: Option<Extent1d>,
    pub(crate) p: Point2,
    pub(crate) f: Point2,
    pub(crate) c: Point2,
    pub(crate) q: Point2,
    /// Rolled past (row `PF5931`, [`crate::outline`]: **Rolled past**): the section region is
    /// `P F (arc) X Q`, `Q` the far rim the ball runs past. `None` where the ball touches the
    /// rim `Q` itself.
    pub(crate) rolled: Option<RolledPast>,
    pub(crate) r: f64,
    /// A kept cylinder's axis in the section (row `PF1953`): `P F` is its arc about it, not a
    /// line.
    pub(crate) kept_centre: Option<Point2>,
    /// Whether the ball held on this far edge has passed the other face's, a shorter one between sides that
    /// lean in: said with the blend (row `PF9311`).
    pub(crate) past_both: bool,
    pub(crate) kept_side: Side,
    /// A chamfer (row `PF7858`): the section region is the triangle `P F Q`, its cut the chord
    /// `F Q`; no ball, so `c` and `r` are read by nothing.
    pub(crate) chord: bool,
    /// The chamfer's side of the face it passes, where [`Self::chord`].
    pub(crate) off_side: Option<Side>,
}

/// A round rolled past the face's far rim (row `PF5931`, [`Touch::rolled`]).
#[derive(Clone, Copy)]
pub(crate) struct RolledPast {
    /// Where the ball's arc from `F` crosses the face across.
    pub(crate) x: Point2,
    /// The ball's foot on the face rolled off, continued.
    pub(crate) w: Point2,
    /// The ball's side of the face rolled off.
    pub(crate) off_side: Side,
    /// Where `x` is within the resolution of the rim (row `PF8630`), how far past the face
    /// rolled off, away from the ball, the section region goes: `P' F (arc) W W'` in place of
    /// `P F (arc) X Q`, `P'` and `W'` that far past `P` and `W`.
    pub(crate) past: Option<f64>,
}

/// An end face of a line edge's strip where some end is not a plane square to the edge (the
/// pin's `end_rail_on_rolled_edge_end`, whose End is on the end face whatever its surface):
/// the strip's region is swept past the end and cut by the face's surface `by`, keeping the
/// strip's own side (module docs: **Ends**).
#[derive(Clone)]
pub(crate) struct EndCut {
    /// The end face's surface.
    pub(crate) by: Surface,
    /// How far `by` is from the end face's own surface, at most: a net read as its plane.
    pub(crate) read: f64,
    /// Whether the strip is in front of the surface (the side its normal points to): the
    /// end face's outward normal at the strip's end points against the surface's.
    pub(crate) front: bool,
    /// How far past the end the surface may cross the region: closed in form for a plane and
    /// for a cylinder whose axis is square to the edge and meets its line, else the face's
    /// own extent along the edge ([`Reach::Within`]).
    pub(crate) reach: Reach,
}

/// How [`EndCut::reach`] bounds an end's crossing.
#[derive(Clone, Copy)]
pub(crate) enum Reach {
    /// A plane, its unit normal: its crossing moves along the edge linearly with a line's
    /// offset.
    Plane(Vec3),
    /// A cylinder of this radius whose axis is square to the edge and meets its line.
    Radial(f64),
    /// Any other surface: the crossing is on the end face (else no End is on it), so within
    /// this distance of the strip's end along the edge, the face's own extent along it
    /// ([`span_along`]). It only says how far to sweep: the cut's faces on the surface are
    /// proved to be the end's crossing ([`on_end_faces`]), so a reach read too far (still
    /// sound) cannot keep a crossing elsewhere as the strip's end (row `PF3524`).
    Within(f64),
}

impl EndCut {
    /// How far past the end, along the edge, the end's surface may cross a line along the
    /// edge at most `w` from it in the section, given as the section's two points `v` off the
    /// edge (3D, square to it) that bound the region; `None` where no such bound exists (a
    /// plane along the edge, a cylinder no wider than `w`: a line could miss it).
    pub(crate) fn reach(&self, du: Vec3, v: [Vec3; 2]) -> Option<f64> {
        match self.reach {
            // a plane's crossing moves along the edge linearly with the line's offset, so
            // the region's extreme points (P, on the edge, and F, Q) bound it
            Reach::Plane(n) => {
                let along = n.dot(du).abs();
                let most = v.iter().map(|x| n.dot(*x).abs()).fold(0.0, f64::max);
                (along > 0.0).then(|| most / along)
            }
            // the axis square to the edge and meeting it: a line at offset `w` from the edge
            // crosses `sqrt(R^2 - w_perp^2)` from the axis, at most `R - sqrt(R^2 - w^2)` short
            // of the end's point
            Reach::Radial(r) => {
                let w = v.iter().map(|x| x.length()).fold(0.0, f64::max);
                (r > w).then(|| r - (r * r - w * w).sqrt())
            }
            Reach::Within(d) => Some(d),
        }
    }

    /// Whether the end is a plane the region may end on as swept, square to the edge: a plane
    /// square to `du` to rounding, whose crossing of the region (its points `v`, as in
    /// [`Self::reach`]) stays within `tol` of the square section (row `PF6378`: the angle alone
    /// lets a wide region's far corner leave its end face by zones).
    pub(crate) fn square(&self, du: Vec3, v: [Vec3; 2], tol: f64) -> bool {
        matches!(self.reach, Reach::Plane(n) if n.cross(du).length() <= 1e-9)
            && self.reach(du, v).is_some_and(|d| d <= tol)
    }
}

/// How far `cuts` reach past the strip's ends, and how far past them the region is swept
/// ([`swept_past`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Swept {
    /// The farthest any cut's surface may cross the region ([`EndCut::reach`]).
    pub(crate) reach: f64,
    /// The sweep's length past each end, at least `reach`.
    pub(crate) past: f64,
}

/// How far past its ends the region (its points `v`, as in [`EndCut::reach`]) is swept for
/// `cuts` to cut it back: the farthest any of them reaches. A plane square to `du` to rounding
/// that still leaves the square section by more than `tol` ([`EndCut::square`]) reaches a few
/// zones only, and would touch the sweep's own cap along a sliver: past such an end the sweep
/// goes on by the region's width, clear of the cut (row `PF6378`). So it does past an end face
/// flat and square to the edge whose surface is not a plane (a net flat on its face, bent past
/// it or not read as its plane, row `PF5502`): its reach is nothing, and the cap would lie on
/// it. That width is room for the cut only, so the reach is answered apart from it. `None`
/// where a reach has no bound.
pub(crate) fn swept_past(
    cuts: &[(EndCut, f64)],
    du: Vec3,
    v: [Vec3; 2],
    tol: f64,
) -> Option<Swept> {
    let width = v.iter().map(|x| x.length()).fold(0.0, f64::max);
    let mut swept = Swept {
        reach: 0.0,
        past: 0.0,
    };
    for (cut, _) in cuts {
        let reach = cut.reach(du, v)?;
        let sliver = match cut.reach {
            Reach::Plane(n) => n.cross(du).length() <= 1e-9 && !cut.square(du, v, tol),
            Reach::Within(d) => d <= tol,
            Reach::Radial(_) => false,
        };
        swept.reach = swept.reach.max(reach);
        swept.past = swept
            .past
            .max(if sliver { reach.max(width) } else { reach });
    }
    Some(swept)
}

impl Touch {
    /// The stretch of the foot's rail `rail` on the kept face that is the strip's whatever its
    /// ends' cuts: past an end that cuts the strip the rail runs on to the end's surface, which
    /// crosses it within [`Self::reach`] of the edge's end, so the rail inside that. Not within
    /// [`Self::past`], which may be the region's width past an end that reaches nothing (row
    /// `PF5502`). `None` where nothing is left.
    fn foot(&self, rail: &Curve) -> Option<Extent1d> {
        match (&self.cuts[..], rail) {
            // an open arc cut by an end off the axis (row PF2339): short of the cut ends
            ([], Curve::Circle(_)) => self.arc_foot,
            ([], _) => Some(self.over),
            (_, Curve::Line(l)) => {
                let k = self.reach / l.direction().length();
                Extent1d::new(self.over.min() + k, self.over.max() - k).filter(|x| x.length() > 0.0)
            }
            _ => None,
        }
    }
}

/// End face `g` at the strip's end point `at` as a cut (module docs: **Ends**): its surface and
/// how far its crossing may reach; `None` for a surface the cut does not take (a procedural
/// one) or a face with no box. A NURBS face whose whole net is a plane is cut as that plane
/// where `promotes` ([`Cx::promotes`]), else as its net.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
#[allow(clippy::too_many_arguments)]
pub(crate) fn end_cut(
    body: &Brep,
    g: FaceId,
    at: Point3,
    line: &Line,
    tol: f64,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EndCut>, Halt> {
    let (Some(du), Some(face)) = (line.direction().normalized(), body.face(g)) else {
        return Ok(None);
    };
    let du: Vec3 = *du;
    // the cut runs on past the face, so a net is read as its plane only where the whole net is
    // that plane (row `PF5502`): cut by the net itself, the strip would end on its boundary
    let plane = if promotes {
        whole_plane(body, g, tol, budget, stop)?
    } else {
        None
    };
    let (by, read) = plane.map_or_else(
        || (face.surface().clone(), 0.0),
        |(p, off)| (Surface::Plane(p), off),
    );
    // the face's outward normal is the surface's turned where the face's front is solid
    // ([`outward_at`]), so the strip, behind the outward normal, is in front of the surface
    // exactly there
    let front = face.shell(FaceSide::Front).region().is_solid();
    let reach = match &by {
        Surface::Plane(gp) => Reach::Plane(gp.frame().z().into()),
        Surface::Cylinder(c) if radial(c, line, du, tol) => Reach::Radial(c.radius().mm()),
        Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_)
        | Surface::Nurbs(_) => {
            // the face's own extent along the edge, read on its surface over its uv box, so
            // the same whatever the axes (row `PF3344`: a world box's corners read along a
            // turned edge reach past the face)
            let Some([lo, hi]) = span_along(face, du, at) else {
                return Ok(None);
            };
            Reach::Within(hi.max(-lo).max(0.0))
        }
        _ => return Ok(None),
    };
    Ok(Some(EndCut {
        by,
        read,
        front,
        reach,
    }))
}

/// The plane through `at` with normal `n`, pointing into the strip, as a cut: an end that is no
/// face of the body (a ledge, [`crate::free_cap::ledge_plane`]). `None` where `n` has no
/// direction.
pub(crate) fn plane_cut(at: Point3, n: Vec3) -> Option<EndCut> {
    let n = n.normalized()?.as_vec();
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let frame = Frame::toward_first(at, n, &axes)?;
    Some(EndCut {
        by: Surface::Plane(Plane::new(frame)),
        read: 0.0,
        front: true,
        reach: Reach::Plane(n),
    })
}

/// The span along unit `du` from `at` that holds `face`: its surface's certified range along
/// `du` over the face's uv box ([`Surface::range_along`]), less `du . at`. An analytic kind
/// is read in its own frame (moved there, `du` in its axes), so the span turns with the face:
/// read on world coordinates, interval arithmetic wraps a turned surface (a quarter cylinder
/// 20 deep along a notch edge read 34.1 at 18 degrees about z). A NURBS surface, with no
/// frame of its own, is read in a frame at `at` whose axis is `du` (row `PF3472`): its range
/// is then that of `du . S` alone, its control points' components along the edge, the same
/// whatever the turn; read on world coordinates its boxes wrapped the turn as the analytic
/// kinds' did (the floor round's cylinder written as its NURBS image over the whole turn,
/// 18 degrees about z, read too far and the notch round refused `Unrolled`/`Concave`). `None`
/// for a face with no bounded uv box or a surface that cannot be ranged or moved.
pub(crate) fn span_along(face: scx_brep::Face<'_>, du: Vec3, at: Point3) -> Option<[f64; 2]> {
    span_over(face.surface(), face.uv_box()?, du, at)
}

/// [`span_along`] of the surface `s` over `uv`.
pub(crate) fn span_over(s: &Surface, uv: Extent2d, du: Vec3, at: Point3) -> Option<[f64; 2]> {
    let frame = match s {
        Surface::Cylinder(c) => Some(*c.frame()),
        Surface::Cone(c) => Some(*c.frame()),
        Surface::Sphere(c) => Some(*c.frame()),
        Surface::Torus(c) => Some(*c.frame()),
        Surface::Nurbs(_) => Some(Frame::toward_first(at, du, &[Vec3::X, Vec3::Y, Vec3::Z])?),
        _ => None,
    };
    let a = (at - Point3::ORIGIN).dot(du);
    let [lo, hi] = if let Some(f) = frame {
        let (local, map) = s.transformed(&f.to_affine().inverse()?).ok()?;
        let uv = Extent2d::from_corners(map.apply(uv.min()), map.apply(uv.max()))?;
        let r = local.range_along(f.dir_to_local(du), uv)?;
        let o = (f.origin() - Point3::ORIGIN).dot(du);
        [r.lo + o, r.hi + o]
    } else {
        let r = s.range_along(du, uv)?;
        [r.lo, r.hi]
    };
    (lo.is_finite() && hi.is_finite()).then_some([lo - a, hi - a])
}

/// Whether cylinder `c`'s axis is square to the edge's direction `du` and meets the edge's
/// line (the ring about a radial tab), within `tol`.
fn radial(c: &Cylinder, line: &Line, du: Vec3, tol: f64) -> bool {
    let (o, a): (Point3, Vec3) = (c.frame().origin(), c.frame().z().into());
    let d = line.origin() - o;
    let off = d - a * d.dot(a) - du * (d - a * d.dot(a)).dot(du);
    a.dot(du).abs() <= 1e-9 && off.length() <= tol
}

/// Edge `e` as a line: its own line, or a curve proved to lie within `tol` of one
/// ([`crate::flat::line_of`]; a straight edge an import wrote as a degree-1 NURBS curve).
fn straight(body: &Brep, e: EdgeId, tol: f64) -> Option<Line> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    if let Curve::Line(l) = curve {
        return Some(*l);
    }
    let (o, du) = crate::flat::line_of(curve, *interval, tol)?;
    Line::new(o, du).ok()
}

/// An open arc's end on a plane parallel to the axis but not through it (row `PF2339`, the
/// pin's edge support on a boss's rim where the boss stands off a plate's corner, the arc
/// ending on the plate's sides): the turned region is swept past the end and cut by the plane
/// (module docs: **Ends**).
#[derive(Clone)]
struct ArcEnd {
    /// The end face's plane as a cut, keeping the arc's side.
    cut: EndCut,
    /// `-s / rho` is the cosine of a crossing's angle from the plane's normal at radius `rho`:
    /// `s` the axis's signed distance from the plane.
    s: f64,
    /// The crossing's branch, `+1` or `-1` (which of the plane's two crossings of a circle
    /// about the axis the end vertex is on).
    branch: f64,
    /// The end vertex's radius off the axis (the arc's).
    rho: f64,
    /// `+1` at the turn's `to` end, `-1` at its `from` end: the way out of the arc.
    out: f64,
}

impl ArcEnd {
    /// How far (radians) the end's crossing moves out of the arc from the end vertex, at
    /// radius `rho` off the axis; `None` where the plane does not cross that circle.
    fn moves(&self, rho: f64) -> Option<f64> {
        let at = |x: f64| {
            let c = -self.s / x;
            (c.abs() < 1.0).then(|| fmath::acos(c))
        };
        Some(self.out * self.branch * (at(rho)? - at(self.rho)?))
    }

    /// How far (radians) past the end the region is turned before the cut, its section
    /// reaching from `rho0` to `rho1` off the axis: past where the plane crosses its farthest
    /// point out of the arc, by the crossings' spread over the section again, so that the
    /// plane leaves the cap wholly behind it ([`cut_ends`]'s cap check). `None` where the
    /// plane misses a circle of the section (it would not cross the region).
    fn past(&self, rho0: f64, rho1: f64) -> Option<f64> {
        let (m0, m1) = (self.moves(rho0)?, self.moves(rho1)?);
        Some(m0.max(m1).max(0.0) + (m1 - m0).abs())
    }
}

/// What [`open_arc`] reads at an open circle edge's ends: the faces at its end vertices, the
/// turn, each end's cut where its plane is not through the axis (`[from, to]`), and whether an
/// end is a NURBS surface read as its plane.
type ArcEnds = (Vec<FaceId>, Turn, [Option<ArcEnd>; 2], bool);

/// An open circle edge's ends (row `PF2305`, the pin's edge support on a boss's top rim where
/// the boss stands at a plate's corner): at each end vertex one face other than the kept face
/// `faces[0]` and the face rolled off `faces[1]` is a plane parallel to the axis (the plate's
/// side). Through the axis, the turned region ends exactly on it; off the axis (row `PF2339`)
/// the region is turned past the end and cut by it ([`ArcEnd`]). The faces at the end vertices
/// and the turn, right-handed about `a` from the edge's start (its radial `radial`), through
/// the arc's sweep. `None` where an end has no such face or more than one, or the arc's ends
/// do not read as its sweep, or an end vertex is not on its plane's crossing. `Some(Err)` where
/// the budget runs out or the call is stopped.
#[allow(clippy::too_many_arguments)]
fn open_arc(
    body: &Brep,
    ed: scx_brep::Edge<'_>,
    (curve, over): (&Curve, Extent1d),
    (o, a, radial): (Point3, Vec3, Vec3),
    faces: [FaceId; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Result<ArcEnds, Halt>> {
    let side = a.cross(radial);
    let angle = |q: Point3| fmath::atan2((q - o).dot(side), (q - o).dot(radial));
    let sweep = over.length();
    // the edge's start is the curve's at the interval's start (else not read here)
    if (curve.point(over.min()) - ed.start().point()).length() > tol
        || !(sweep > 0.0 && sweep < core::f64::consts::TAU)
    {
        return None;
    }
    let mid = angle(curve.point(over.mid()));
    let turn = if mid > 0.0 {
        Turn::Partial {
            from: 0.0,
            to: sweep,
        }
    } else {
        Turn::Partial {
            from: -sweep,
            to: 0.0,
        }
    };
    // the end vertex at the sweep's far end, the arc's radius off the axis
    let end = ed.end().point();
    let rho = ((end - o) - a * (end - o).dot(a)).length();
    let lands = if mid > 0.0 { sweep } else { -sweep };
    let wrap = |x: f64| x - core::f64::consts::TAU * (x / core::f64::consts::TAU).round();
    if (wrap(angle(end) - lands) * rho).abs() > tol {
        return None;
    }
    let mut ends = Vec::with_capacity(4);
    let mut cuts: [Option<ArcEnd>; 2] = [None, None];
    let mut promoted = false;
    // the start vertex at angle 0, the end vertex at `lands`; the way out of the arc at each
    // (`to` is the end with the larger angle)
    let (out_start, out_end) = if mid > 0.0 { (-1.0, 1.0) } else { (1.0, -1.0) };
    for (v, at, out) in [(ed.start(), 0.0, out_start), (ed.end(), lands, out_end)] {
        let mut beside: Vec<FaceId> = v
            .edges()
            .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
            .filter(|f| !faces.contains(f))
            .collect();
        beside.sort_unstable();
        beside.dedup();
        let mut at_plane: Vec<(FaceId, (Plane, f64))> = Vec::new();
        for f in &beside {
            let p = match whole_plane(body, *f, tol, budget, stop) {
                Ok(p) => p,
                Err(h) => return Some(Err(h)),
            };
            at_plane.extend(
                p.filter(|(p, _)| Vec3::from(p.frame().z()).dot(a).abs() <= 1e-9)
                    .map(|p| (*f, p)),
            );
        }
        let [(g, (plane, plane_off))] = at_plane.as_slice() else {
            return None;
        };
        promoted |= is_net(body, *g);
        let n: Vec3 = plane.frame().z().into();
        let s = (o - plane.frame().origin()).dot(n);
        if s.abs() > tol {
            // off the axis (row PF2339): the vertex on one of the plane's two crossings of
            // its circle, `phi +- acos(-s / rho)` from the plane's normal
            let rv = {
                let d = v.point() - o;
                (d - a * d.dot(a)).length()
            };
            let c = -s / rv;
            if c.abs() >= 1.0 {
                return None;
            }
            let phi = fmath::atan2(n.dot(side), n.dot(radial));
            let alpha = fmath::acos(c);
            let miss = |b: f64| (wrap(phi + b * alpha - at) * rv).abs();
            let branch = if miss(1.0) <= miss(-1.0) { 1.0 } else { -1.0 };
            if miss(branch) > tol {
                return None;
            }
            // the arc's side of the plane: behind the face's outward normal, which is the
            // plane's turned where the face's front is solid ([`end_cut`])
            let cut = EndCut {
                by: Surface::Plane(*plane),
                read: *plane_off,
                front: body.face(*g)?.shell(FaceSide::Front).region().is_solid(),
                reach: Reach::Plane(n),
            };
            let [from_end, to_end] = &mut cuts;
            *(if out > 0.0 { to_end } else { from_end }) = Some(ArcEnd {
                cut,
                s,
                branch,
                rho: rv,
                out,
            });
        }
        // the union ends the turn on that plane, and may rejoin the edges of every face at
        // the vertex (the boss's underside beside the plate's side): all are its reach
        for f in beside {
            if !ends.contains(&f) {
                ends.push(f);
            }
        }
    }
    Some(Ok((ends, turn, cuts, promoted)))
}

/// Whether face `f`'s surface is a NURBS surface.
fn is_net(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
}

/// The touch of `plan`'s chain `chain`, off its face along its edge `e`, on the far edge of
/// the face it rolls off (row `PF1949`). The plan names `off`, the first face of the edge's
/// reading whose foot is off at the edge's middle; where both feet are off there (the ring
/// tab off the axis: the ball's foot on the ring top past the outer wall as well as its foot
/// on the tab's end face above its top), that names the kept face as often as the face
/// rolled off. The pin reads both sides (`sides_wholly_off`, `rails_wholly_past`: each side
/// off at every section with a sharp convex far edge the ball is carried onto) and rolls off
/// the side the ball is carried off, so both are read here too: `off`, then the edge's other
/// face. Not a retry: [`touch`]'s gates are closed-form tests that build nothing (the face
/// rolled off a plane strip, its far edge sharp and convex, the ball touching it in that
/// edge's fan, so clear of the face rolled off), read on each side as the pin reads each
/// side's candidates; the kept face's foot is then proved on it in [`roll`] (`OffFace`
/// otherwise). Reading `off` first keeps every case whose gates take `off` as before.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped: neither side is then decided.
#[allow(clippy::too_many_arguments)]
fn rolled_off(
    body: &Brep,
    plan: &Plan,
    (chain, e, off): (usize, EdgeId, FaceId),
    asks: &[BlendAsk],
    tol: f64,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Touch>, Halt> {
    let mut sides = vec![off];
    sides.extend(faces_of(body, e).into_iter().filter(|f| *f != off));
    for f in sides {
        let at = (chain, e, f);
        if let Some(t) = touch(body, plan, at, asks, tol, promotes, budget, stop)? {
            return Ok(Some(t));
        }
    }
    Ok(None)
}

/// The touch of `plan`'s chain `chain` on its far edge, the chain off face `off` along its
/// edge `e`, where the gates take it (module docs).
///
/// # Errors
///
/// As [`gates`].
#[allow(clippy::too_many_arguments)]
fn touch(
    body: &Brep,
    plan: &Plan,
    (chain, e, off): (usize, EdgeId, FaceId),
    asks: &[BlendAsk],
    tol: f64,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Touch>, Halt> {
    let Some(planned) = plan.chains().get(chain) else {
        return Ok(None);
    };
    if planned.bend() != Bend::Concave || planned.chain().links().len() != 1 {
        return Ok(None);
    }
    let Some(ask) = asks.get(planned.ask()) else {
        return Ok(None);
    };
    gates(body, e, off, ask, tol, promotes, budget, stop)
}

/// Whether the edge roll takes the concave one-edge chain on `e` off face `off` or the
/// edge's other face, its gates read up front ([`rolled_off`]'s, nothing built): the plan
/// leaves such a chain off its face ([`crate::Overflow::Off`]) for [`roll`], not traced past
/// the face (row `PF1953`: the pin decides `sharp` before its trace). Whether the ball touches
/// the far edge does not depend on the promotion setting ([`Touch::promoted`]), so none is
/// asked.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn takes(
    body: &Brep,
    e: EdgeId,
    off: FaceId,
    ask: &BlendAsk,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let mut sides = vec![off];
    sides.extend(faces_of(body, e).into_iter().filter(|f| *f != off));
    for f in sides {
        if gates(body, e, f, ask, tol, true, budget, stop)?.is_some() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// [`touch`]'s gates for a concave one-edge chain on `e` off `off`, asked `ask`: `None` where
/// they do not take it. `promotes` ([`Cx::promotes`]) decides what a NURBS end cuts the strip
/// with ([`end_cut`]), never whether the gates take the chain.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
#[allow(clippy::too_many_arguments)]
fn gates(
    body: &Brep,
    e: EdgeId,
    off: FaceId,
    ask: &BlendAsk,
    tol: f64,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Touch>, Halt> {
    taken(body, e, off, ask, tol, promotes, budget, stop).transpose()
}

/// The value of a step of [`taken`] that answers `Result<Option<_>, Halt>`: a halt leaves it as
/// `Some(Err)`, no value as `None`.
macro_rules! step {
    ($e:expr) => {
        match $e.transpose()? {
            Ok(x) => x,
            Err(h) => return Some(Err(h)),
        }
    };
}

/// The reading of `e` at `t` ([`read`]); `None` where it is refused.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn read_at(
    body: &Brep,
    e: EdgeId,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Reading>, Halt> {
    match read(body, e, t, budget, stop) {
        Ok(rd) => Ok(Some(rd)),
        Err(TraceError::Exhausted(x)) => Err(Halt::Exhausted(x)),
        Err(TraceError::Stopped) => Err(Halt::Stopped),
        Err(_) => Ok(None),
    }
}

/// [`gates`], a halt as `Some(Err)`.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn taken(
    body: &Brep,
    e: EdgeId,
    off: FaceId,
    ask: &BlendAsk,
    tol: f64,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Result<Touch, Halt>> {
    let (Some(r), Section::Circle) = (ask.size.radius(), ask.section) else {
        return None;
    };
    let r = r.mm();
    let ed = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return None;
    };
    let p3 = ed.start().point();
    // a straight edge of any kind is a line (the pin's `edge_is_curved`, which samples it):
    // here proved by its control points ([`crate::flat::line_of`]), else left to the routed
    // path, as the pin leaves a curved edge to its sections
    let (spine, over) = match curve {
        Curve::Line(_) | Curve::Circle(_) => (curve.clone(), *interval),
        _ => {
            let (o, du) = crate::flat::line_of(curve, *interval, tol)?;
            let length = (ed.end().point() - o).dot(du);
            (
                Curve::Line(Line::new(o, du).ok()?),
                Extent1d::new(0.0, length).filter(|x| x.length() > 0.0)?,
            )
        }
    };
    let kept = faces_of(body, e).into_iter().find(|f| *f != off)?;
    // the face rolled off: a plane, or about a circle edge a cylinder or cone coaxial with it
    // (its meridian a line from the edge to the far edge, as a plane's)
    // Read off a NURBS image too (row `PF5502`): a face left to its kind sends the round to
    // the crease trim, which builds it rolled past the far edge.
    let s_off = step!(read_as(body, off, tol, budget, stop));
    match (&s_off, curve) {
        (Surface::Plane(_), _) => {}
        // a line edge's face rolled off may be a convex cylinder along the edge (row PF2223,
        // the pin's #24737: the lobes' sliver): every section is the same, the chord `Q P`
        // inside the material, so the region `P F Q` closed by it adds what the arc does
        (Surface::Cylinder(cy), _) if !matches!(curve, Curve::Circle(_)) => {
            let du = spine_direction(curve, *interval, tol)?;
            let a: Vec3 = cy.frame().z().into();
            if a.cross(du).length() > 1e-9 * a.length() {
                return None;
            }
            // convex: the face's outward normal at the edge points away from the axis
            let d = p3 - cy.frame().origin();
            let radial = d - a * (d.dot(a) / a.dot(a));
            if step!(outward_at(body, off, p3, budget, stop)).dot(radial) <= 0.0 {
                return None;
            }
        }
        (Surface::Cylinder(_) | Surface::Cone(_), Curve::Circle(c)) => {
            let (o, a): (Point3, Vec3) = (c.frame().origin(), c.frame().z().into());
            if !crate::meridian::coaxial(&s_off, o, a, tol) {
                return None;
            }
        }
        _ => return None,
    }
    let s_kept = step!(read_as(body, kept, tol, budget, stop));
    let mut promoted = [(off, &s_off), (kept, &s_kept)]
        .into_iter()
        .any(|(f, s)| is_net(body, f) && !matches!(s, Surface::Nurbs(_)));
    // a line edge's kept face a plane, or a cylinder along the edge (row `PF1953`: the pin's
    // `tangent_rollover_supports` takes a cylinder parallel to the edge as a plane, the pair
    // prismatic along it): its axis point and radius
    let kept_axis = match (&spine, &s_kept) {
        (Curve::Line(l), Surface::Cylinder(cy)) => {
            let a: Vec3 = cy.frame().z().into();
            let du = l.direction().normalized()?;
            if a.cross(*du).length() > 1e-9 {
                return None;
            }
            Some((cy.frame().origin(), cy.radius().mm()))
        }
        _ => None,
    };
    let off_edges = face_edges(body, off);
    let circle = matches!(spine, Curve::Circle(_));
    let (sect, far, ends, length, mut cuts, turn, arc) = match &spine {
        Curve::Circle(c) => {
            let (o, a): (Point3, Vec3) = (c.frame().origin(), c.frame().z().into());
            if !crate::meridian::coaxial(&s_kept, o, a, tol) {
                return None;
            }
            let closed = ed.start().id() == ed.end().id();
            let level = |x: Point3| (x - o).dot(a);
            // the band: the edge and one coaxial circle (and a cylinder's or cone's seam,
            // whose fins are both the band's); an open arc's band also has the rest of its
            // own circle's level beside it (the face's other edges there), not across it
            let others: Vec<EdgeId> = off_edges
                .iter()
                .copied()
                .filter(|x| *x != e && faces_of(body, *x).iter().any(|f| *f != off))
                .filter(|x| {
                    closed
                        || body.edge(*x).is_some_and(|xe| {
                            (level(xe.start().point()) - level(p3)).abs() > tol
                                || (level(xe.end().point()) - level(p3)).abs() > tol
                        })
                })
                .collect();
            let [far] = others.as_slice() else {
                return None;
            };
            let Some(EdgeShape::Curve {
                curve: Curve::Circle(c2),
                ..
            }) = body.edge(*far).map(scx_brep::Edge::shape)
            else {
                return None;
            };
            if !crate::meridian::coaxial(&Surface::Plane(Plane::new(*c2.frame())), o, a, tol) {
                return None;
            }
            let d2 = c2.frame().origin() - o;
            if (d2 - a * d2.dot(a)).length() > tol {
                return None;
            }
            let radial = ((p3 - o) - a * (p3 - o).dot(a)).normalized()?;
            let radial = *radial;
            let frame = Frame::new(o, radial.cross(a), radial)?;
            // an open arc (row PF2305, the pin's edge support on a boss's rim at a plate's
            // corner): each end on a planar face through the axis, where the turn ends
            let (ends, turn, arc, read) = if closed {
                (Vec::new(), Turn::Full, [None, None], false)
            } else {
                match open_arc(
                    body,
                    ed,
                    (curve, *interval),
                    (o, a, radial),
                    [kept, off],
                    tol,
                    budget,
                    stop,
                )? {
                    Ok(x) => x,
                    Err(h) => return Some(Err(h)),
                }
            };
            promoted |= read;
            (
                Sect { frame, circle },
                *far,
                ends,
                0.0,
                Vec::new(),
                turn,
                arc,
            )
        }
        Curve::Line(l) => {
            if !matches!(s_kept, Surface::Plane(_)) && kept_axis.is_none() {
                return None;
            }
            let du = l.direction().normalized()?;
            let du = *du;
            // the strip: the edge, a far line along it, two sides on end planes square to it
            let others: Vec<EdgeId> = off_edges.iter().copied().filter(|x| *x != e).collect();
            if others.len() != 3 || body.face(off).is_none_or(|f| f.loops().len() != 1) {
                return None;
            }
            let mut far = None;
            let mut ends: Vec<FaceId> = Vec::new();
            let mut cuts: Vec<(EndCut, f64)> = Vec::new();
            for x in others {
                // the far edge a line along the edge; a side edge any curve (an end face's
                // surface meets the plane face rolled off in a line or a curve)
                if straight(body, x, tol).is_some_and(|lx| {
                    lx.direction().cross(du).length() <= 1e-9 * lx.direction().length()
                }) {
                    far = Some(x);
                    continue;
                }
                let g = faces_of(body, x).into_iter().find(|f| *f != off)?;
                // the strip's end: the side edge's vertex on the edge
                let xe = body.edge(x)?;
                let at = [xe.start(), xe.end()]
                    .into_iter()
                    .find(|v| [ed.start().id(), ed.end().id()].contains(&v.id()))?
                    .point();
                let cut = match end_cut(body, g, at, l, tol, promotes, budget, stop) {
                    Ok(Some(cut)) => cut,
                    // the net itself cuts nothing: with promotion disabled the round is
                    // refused, never left to the routed path for its end's surface
                    Ok(None) if !promotes => {
                        promoted = true;
                        step!(end_cut(body, g, at, l, tol, true, budget, stop))
                    }
                    Ok(None) => return None,
                    Err(h) => return Some(Err(h)),
                };
                // one face at both ends (a sphere's or a cylinder's) is one cut, reaching
                // as far as either end's
                if let Some(i) = ends.iter().position(|h| *h == g) {
                    if let (
                        Some((
                            EndCut {
                                reach: Reach::Within(w),
                                ..
                            },
                            _,
                        )),
                        Reach::Within(d),
                    ) = (cuts.get_mut(i), cut.reach)
                    {
                        *w = w.max(d);
                    }
                    continue;
                }
                cuts.push((cut, (at - p3).dot(du)));
                ends.push(g);
            }
            let far = far?;
            let length = (ed.end().point() - p3).dot(du);
            if length.is_nan() || length <= tol {
                return None;
            }
            let turn = Turn::Full;
            let arc = [None, None];
            // x along the kept face's normal; y follows
            let rd = step!(read_at(body, e, interval.min(), budget, stop));
            let x = (rd.n[0] - du * rd.n[0].dot(du)).normalized()?;
            let frame = Frame::new(p3, du, *x)?;
            (Sect { frame, circle }, far, ends, length, cuts, turn, arc)
        }
        _ => return None,
    };
    let onto = faces_of(body, far).into_iter().find(|f| *f != off);
    let onto = onto?;
    // the section at the edge's start: the kept face's way and the ball's side
    let rd = step!(read_at(body, e, interval.min(), budget, stop));
    let Ok((sides, _)) = decide_sides(body, e, &rd, r) else {
        return None;
    };
    let kk = match rd.faces {
        [a, _] if a == kept => 0,
        [_, b] if b == kept => 1,
        _ => return None,
    };
    let (Some(n_k), Some(into_k), Some(side_k)) =
        (rd.n.get(kk), rd.into.get(kk), sides.get(kk).copied())
    else {
        return None;
    };
    let p = sect.flat(rd.p);
    let k = sect.vec(*into_k);
    let m = sect.vec(*n_k * side_k.sign());
    // the far edge's point in the section
    let q3 = if let Some(EdgeShape::Curve {
        curve: Curve::Circle(c2),
        ..
    }) = body.edge(far).map(scx_brep::Edge::shape)
    {
        let a: Vec3 = sect.frame.y().into();
        let x: Vec3 = sect.frame.x().into();
        let lvl = (c2.frame().origin() - sect.frame.origin()).dot(a);
        sect.frame.origin() + x * c2.radius().mm() + a * lvl
    } else {
        let o2 = straight(body, far, tol)?.origin();
        let du: Vec3 = sect.frame.z().into();
        o2 - du * (o2 - rd.p).dot(du)
    };
    let q = sect.flat(q3);
    let (c, f, kept_centre) = match kept_axis {
        None => {
            let c = centre_on_edge(p, k, m, q, r)?;
            (c, Point2::new(c.x - m.x * r, c.y - m.y * r), None)
        }
        Some((a3, big)) => {
            let a = sect.flat(a3);
            let (c, f) = centre_on_circle(p, k, m, a, big, q, r)?;
            (c, f, Some(a))
        }
    };
    // how far past its ends the strip is swept before an end not square to it cuts it: every
    // end's crossing bounded, decided here (module docs: **Ends**)
    let du: Vec3 = sect.frame.z().into();
    let v = [sect.lift(f), sect.lift(q)].map(|x| x - sect.frame.origin());
    // both ends planes square to the edge: the region ends on them as swept; else every end
    // cuts it, a square one too (swept past, cut back to it)
    if cuts.iter().all(|(c, _)| c.square(du, v, tol)) {
        cuts.clear();
    }
    let Swept { reach, past } = swept_past(&cuts, du, v, tol)?;
    // the far edge sharp and convex, and the ball in its fan
    let c3 = sect.lift(c);
    let o_off = step!(outward_at(body, off, q3, budget, stop));
    let o_onto = step!(outward_at(body, onto, q3, budget, stop));
    // the face rolled off leaves `Q` towards `P` along its tangent there (a plane's is the
    // chord; a cylinder's turns from it), square to the edge
    let chord = rd.p - q3;
    let d = (chord - o_off * chord.dot(o_off)).normalized()?;
    if d.dot(o_onto).is_nan() || d.dot(o_onto) >= -FAN || !in_fan(c3 - q3, o_off, o_onto, FAN) {
        return None;
    }
    if circle && folds(c, f, q, r, tol) {
        return None;
    }
    // an open arc's ends off the axis (row PF2339): how far past each the region is turned
    // before its plane cuts it, the section reaching from rho0 to rho1 off the axis
    let (rho0, rho1) = section_reach(p, f, q, c, r);
    let mut arc_cuts: [Option<(EndCut, f64)>; 2] = [None, None];
    for (slot, end) in arc_cuts.iter_mut().zip(arc) {
        if let Some(end) = end {
            let past = end.past(rho0, rho1)?;
            *slot = Some((end.cut, past));
        }
    }
    let past_of = |i: usize| {
        arc_cuts
            .get(i)
            .and_then(Option::as_ref)
            .map_or(0.0, |(_, x)| *x)
    };
    let (past0, past1) = (past_of(0), past_of(1));
    let arc_foot = match turn {
        Turn::Partial { from, to } => {
            if to - from + past0 + past1 >= core::f64::consts::TAU {
                return None;
            }
            // the edge's start is at angle 0: the turn's `from` end where the arc turns up
            // from it, else its `to` end
            let (at_min, at_max) = if from == 0.0 {
                (past0, past1)
            } else {
                (past1, past0)
            };
            Extent1d::new(over.min() + at_min, over.max() - at_max).filter(|x| x.length() > 0.0)
        }
        Turn::Full => Some(over),
    };
    Some(Ok(Touch {
        edge: e,
        kept,
        kept_as: s_kept,
        promoted,
        carried: 0.0,
        nets: Vec::new(),
        off,
        onto,
        far,
        turn,
        sect,
        spine,
        over,
        ends,
        length,
        run: None,
        cuts,
        reach,
        past,
        arc_cuts,
        arc_foot,
        p,
        f,
        c,
        q,
        rolled: None,
        r,
        kept_centre,
        past_both: false,
        kept_side: side_k,
        chord: false,
        off_side: None,
    }))
}

/// The kept support of the round's definition (row `PF2305`, ruled 12-08: the ball rests on
/// the kept face and touches the far edge, recorded as [`MadeBlend::OnEdge`], not as a roll
/// between the kept face and a surface tangent to the ball along the edge); with it, the
/// ball's foot on the kept face, its rail there.
pub(crate) fn kept_support(t: &Touch, res: Resolution) -> Option<(Support, Curve)> {
    support_at(t, &t.kept_as, t.kept_side, t.f, res)
}

/// The support `on`, the blend on its side `side`, its rail through the section's point `at`;
/// with that rail.
pub(crate) fn support_at(
    t: &Touch,
    on: &Surface,
    side: Side,
    at: Point2,
    res: Resolution,
) -> Option<(Support, Curve)> {
    let f3 = t.sect.lift(at);
    let rail_k = match &t.spine {
        Curve::Line(l) => {
            let du = l.direction();
            let p0 = l.origin();
            let d = f3 - p0;
            Curve::Line(Line::new(p0 + (d - du * (d.dot(du) / du.dot(du))), du).ok()?)
        }
        Curve::Circle(c) => {
            let a: Vec3 = t.sect.frame.y().into();
            let o = t.sect.frame.origin();
            let x0: Vec3 = c.frame().x().into();
            let fr = Frame::new(o + a * at.y, a, x0)?;
            Curve::Circle(Circle::new(fr, Length::from_mm(at.x), c.sense()).ok()?)
        }
        _ => return None,
    };
    let support = Support::new(
        Arc::new(on.clone()),
        side,
        pcurve_of(&rail_k, on, t.over, res).ok()?,
    );
    Some((support, rail_k))
}

/// Whether `s` is the round of touch `t`: the torus about the axis through the ball's centre
/// `C` (circle edge), or the cylinder of radius `r` along the edge through `C` (line edge); of a
/// chamfer's ([`Touch::chord`]) the plane or cone its chord sweeps, the one face of the region
/// through both its ends that is not square to the edge.
pub(crate) fn is_round(t: &Touch, s: &Surface, tol: f64) -> Option<ExactRound> {
    let du: Vec3 = t.sect.frame.z().into();
    if t.chord {
        return match *s {
            Surface::Cone(c) if t.sect.circle => Some(ExactRound::Cone(c)),
            Surface::Plane(p) if !t.sect.circle => {
                let n: Vec3 = p.frame().z().into();
                let off = |x: Point2| (t.sect.lift(x) - p.frame().origin()).dot(n).abs();
                (n.dot(du).abs() <= 1e-9 && off(t.f) <= tol && off(t.q) <= tol)
                    .then_some(ExactRound::Plane(p))
            }
            _ => None,
        };
    }
    match *s {
        Surface::Torus(tor) if t.sect.circle => {
            let a: Vec3 = t.sect.frame.y().into();
            let d = tor.frame().origin() - t.sect.frame.origin();
            ((d - a * t.c.y).length() <= tol
                && Vec3::from(tor.frame().z()).cross(a).length() <= 1e-9
                && (tor.major().mm() - t.c.x).abs() <= tol
                && (tor.minor().mm() - t.r).abs() <= tol)
                .then_some(ExactRound::Torus(tor))
        }
        // a spindle torus's apple band (row `PF5959`): the ball's centre circle nearer the axis
        // than the ball, which [`revolve`] turns as the exact revolution of the arc itself
        Surface::Procedural(ref p) if t.sect.circle => {
            let scx_surface::Definition::Revolution(rev) = p.definition() else {
                return None;
            };
            let view = rev.spindle_within(tol)?;
            if view.generator_part()? != scx_surface::TorusPart::Apple {
                return None;
            }
            let a: Vec3 = t.sect.frame.y().into();
            let o = view.frame().origin();
            let d = o - t.sect.frame.origin();
            if !((d - a * t.c.y).length() <= tol
                && Vec3::from(view.frame().z()).cross(a).length() <= 1e-9
                && (view.major().mm() - t.c.x).abs() <= tol
                && (view.minor().mm() - t.r).abs() <= tol)
            {
                return None;
            }
            // its sense, as a torus's: forward where the face's normal points away from the
            // tube's centre (read at the middle of its domain, on the apple, off the axis)
            let uv = s
                .domain()
                .working(
                    scx_num::domain::Clamp::Sample,
                    scx_num::domain::Clamp::Sample,
                )
                .mid();
            let at = s.point(uv);
            let n: Vec3 = s.normal(uv, ABOVE)?.into();
            let za: Vec3 = view.frame().z().into();
            let w = at - o;
            let radial = w - za * w.dot(za);
            let k = o + radial * (view.major().mm() / radial.length());
            let away = n.dot(at - k);
            if away.is_nan() || away.abs() <= 0.5 * t.r {
                return None;
            }
            let sense = if away > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            scx_surface::blend::SpindleRound::new(*view.frame(), view.major(), view.minor(), sense)
                .map(ExactRound::Spindle)
        }
        // the ball of a round as wide as the bar, its centre on the axis (row `PF9277`)
        Surface::Sphere(ball) if t.sect.circle => {
            let d = ball.frame().origin() - t.sect.lift(t.c);
            (d.length() <= tol && (ball.radius().mm() - t.c.distance(t.f)).abs() <= tol)
                .then_some(ExactRound::Sphere(ball))
        }
        // the ball's: about C (a kept cylinder's arc sweeps a cylinder along it too)
        Surface::Cylinder(c) if !t.sect.circle => {
            let za: Vec3 = c.frame().z().into();
            let d = t.sect.lift(t.c) - c.frame().origin();
            (za.cross(du).length() <= 1e-9
                && (c.radius().mm() - t.r).abs() <= tol
                && (d - za * (d.dot(za) / za.dot(za))).length() <= tol)
                .then_some(ExactRound::Cylinder(c))
        }
        _ => None,
    }
}

/// The edge roll of `plan`, where it is one (module docs); `None` leaves the plan to the
/// routed path.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn roll(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Rolled>, InsertError> {
    let doc = cx.doc;
    let res = doc.resolution();
    let tol = res.approx().mm();
    budget.charge(1)?;
    // every chain one edge off its face along its whole length, each once (the pin's
    // `sharp` takes a lone round, or rounds proved apart: `Apart` other than `No`)
    let mut offs = Vec::new();
    for o in plan.overflows() {
        let Overflow::Off { chain, edge, face } = *o else {
            return Ok(None);
        };
        if offs.iter().any(|(c, _, _)| *c == chain) {
            return Ok(None);
        }
        offs.push((chain, edge, face));
    }
    if offs.len() != plan.chains().len() {
        return Ok(None);
    }
    offs.sort_unstable();
    let Some(def_res) = Resolution::new(res.approx() * 2.0) else {
        return Ok(None);
    };
    let mut rolls = Vec::with_capacity(offs.len());
    for at in offs {
        let promotes = cx.promotes();
        let Some(t) = rolled_off(body, plan, at, asks, tol, promotes, budget, cx.stop)? else {
            return Ok(None);
        };
        // promotion disabled (PF6194): the ball touches the far edge all the same, so the
        // routed path would build a wrong body; the round has no other route here
        if t.promoted && !promotes {
            return Err(unbuilt(at.0, &t));
        }
        let Some((support, rail_k)) = kept_support(&t, def_res) else {
            return Err(unbuilt(at.0, &t));
        };
        rolls.push((at.0, t, support, rail_k));
    }
    // the ball's foot runs on the kept face (the pin's `rolled_rails_on_their_faces`): a foot
    // proved off that face's trim touches only the face's surface continued, so no ball of
    // the asked size touches the kept face and the far edge there (WR-631's concave round 8,
    // whose foot is above the wall's top). Refused by name; a trim the test cannot decide
    // keeps the roll.
    for (chain, t, _, rail_k) in &rolls {
        // none left: nothing to test
        let Some(over) = t.foot(rail_k) else {
            continue;
        };
        match curve_lies_on_face(body, t.kept, rail_k, over, res.approx(), budget, cx.stop) {
            // off the surface: a net ends with its face, where a plane runs on past the trim
            Ok(Lies::OutsideTrim | Lies::OffSurface { .. }) => {
                return Err(InsertError::Unrolled {
                    overflow: Box::new(Overflow::Off {
                        chain: *chain,
                        edge: t.edge,
                        face: t.off,
                    }),
                    why: RollWhy::OffFace { face: t.kept },
                });
            }
            Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
            Ok(_) | Err(_) => {}
        }
    }
    // each round's region added in turn, the chains' order (module docs: **Several**)
    let mut at = body.clone();
    let mut all: Option<scx_brep::Changes> = None;
    let mut made: Vec<MadeFace> = Vec::new();
    // the faces of `body` some region may reach
    let mut reach: BTreeSet<FaceId> = BTreeSet::new();
    for (_, t, _, _) in &rolls {
        reach.extend(t.ends.iter().copied());
        reach.extend([t.kept, t.off, t.onto]);
    }
    // perf: one extrude or revolve plus one Boolean union per chain (rib both sides 4.1M ->
    // 69.9M instructions over main's wrong crease trim; declared in research 88, SD row asked)
    for (chain, t, support, _) in &rolls {
        let Some((done, changes, rounds, round)) =
            region(body, &at, t, &reach, &made, res, budget, cx)?
        else {
            return Err(unbuilt(*chain, t));
        };
        let ask = plan.chains().get(*chain).map_or(0, crate::Planned::ask);
        let Some(rim_curve) = body.edge(t.far).and_then(|e| match e.shape() {
            EdgeShape::Curve { curve, .. } => Some(curve.clone()),
            EdgeShape::Collapsed => None,
        }) else {
            return Ok(None);
        };
        let blend = MadeBlend::OnEdge(EdgeRoll {
            support: support.clone(),
            rim: t.far,
            rim_curve,
            spine: t.spine.clone(),
            size: Size::Constant(Length::from_mm(t.r)),
            section: Section::Circle,
            round: Some(round),
        });
        let start = made.len();
        made.extend(
            changes
                .faces
                .created
                .iter()
                .filter(|(face, _)| rounds.contains(face))
                .map(|(face, _)| MadeFace {
                    face: *face,
                    edge: t.edge,
                    chain: *chain,
                    ask,
                    blend: blend.clone(),
                }),
        );
        if made.len() == start {
            // the union made no round of the edge
            return Err(unbuilt(*chain, t));
        }
        all = Some(match all {
            None => changes,
            Some(c) => c.then(changes, &done, |o| o),
        });
        at = done;
    }
    let Some(changes) = all else {
        return Ok(None);
    };
    // a round made by an earlier region and changed by a later one is no longer the face made
    made.retain(|m| at.face(m.face).is_some());
    if made.is_empty() {
        // later unions changed every round made
        return match rolls.first() {
            Some((chain, t, _, _)) => Err(unbuilt(*chain, t)),
            None => Ok(None),
        };
    }
    Ok(Some((at, changes, made, Vec::new())))
}

/// The refusal of a decided roll that was not built: the edge, the face the ball rolls off.
fn unbuilt(chain: usize, t: &Touch) -> InsertError {
    InsertError::Unrolled {
        overflow: Box::new(Overflow::Off {
            chain,
            edge: t.edge,
            face: t.off,
        }),
        why: RollWhy::FarEdge { edge: t.far },
    }
}

/// A built region: the body, the blend's changes, the round's pieces and the round.
type Built = (Brep, scx_brep::Changes, BTreeSet<FaceId>, ExactRound);

/// Round `t`'s region added to `at` (the body built so far from `body`): the body, its
/// changes (the round's faces owned by `t`'s edge); `None`
/// where the region cannot be built, or the union reaches a face of `body` outside `reach` or
/// a round already `made`, which [`roll`] refuses.
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::too_many_arguments)]
fn region(
    body: &Brep,
    at: &Brep,
    t: &Touch,
    reach: &BTreeSet<FaceId>,
    made: &[MadeFace],
    res: Resolution,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Built>, InsertError> {
    let Some(section) = section_of(t, res) else {
        return Ok(None);
    };
    budget.charge(1)?;
    let w = if t.sect.circle && t.arc_cuts.iter().any(Option::is_some) {
        cut_turn(&section, t, budget, cx)?
    } else if t.sect.circle {
        match revolve(&section, &t.sect.frame, t.turn, cx) {
            Ok(m) => Some(m.body),
            Err(e) => refused(e.kind(), cx)?,
        }
    } else if t.cuts.is_empty() {
        let span = Span {
            start: Length::from_mm(0.0),
            end: Length::from_mm(t.length),
        };
        match extrude(&section, &t.sect.frame, span, cx) {
            Ok(m) => Some(m.body),
            Err(e) => refused(e.kind(), cx)?,
        }
    } else {
        cut_strip(&section, t, budget, cx)?
    };
    let Some(w) = w else {
        return Ok(None);
    };
    // the arc's sweep: a torus about the axis, or a cylinder along the strip (a kept
    // cylinder wall revolves to a cylinder too, so the kind is picked by the edge; an end's
    // cylinder cut is told from it by its axis)
    let tol = res.approx().mm();
    let Some((round, exact)) = w
        .faces()
        .find_map(|f| is_round(t, f.surface(), tol).map(|x| (f.id(), x)))
    else {
        return Ok(None);
    };
    budget.charge(1)?;
    cx.stop.check()?;
    let done = match boolean(at, &w, BooleanOp::Union, cx) {
        Ok(done) => done,
        Err(e) => return refused(e.kind(), cx),
    };
    // the union reaches only the kept face, the face rolled off, the face across and the
    // ends of some region (or what an earlier region made of them), never an earlier round
    let ch = &done.changes.faces;
    let barred = |f: FaceId| {
        (body.face(f).is_some() && !reach.contains(&f)) || made.iter().any(|m| m.face == f)
    };
    let mut replaced = Vec::new();
    for (f, _) in &ch.replaced {
        // a face the union may reach needs no reading
        if barred(*f) && !only_read(at, &done.body, *f, res, budget, cx.stop)? {
            replaced.push(*f);
        }
    }
    let mut touched = replaced
        .into_iter()
        .chain(ch.removed.iter().copied())
        .chain(ch.split.iter().map(|x| x.from))
        .chain(
            ch.merged
                .iter()
                .flat_map(|m| core::iter::once(m.survivor).chain(m.absorbed.iter().copied())),
        );
    if touched.any(barred) {
        return Ok(None);
    }
    let (changes, rounds) = crate::crease::own(done.changes, &[(round, t.edge)]);
    Ok(Some((done.body, changes, rounds, exact)))
}

/// What a refused step of a region answers: nothing, or the budget's or the stop's own cause.
pub(crate) fn refused<T>(kind: ErrorKind, cx: &Cx<'_>) -> Result<Option<T>, InsertError> {
    if stops(kind) {
        Err(stopped(kind, cx))
    } else {
        Ok(None)
    }
}

/// Whether a Boolean changed face `f` of `at` only by writing its net as the analytic surface
/// it is: every net of the body is so written, wherever it lies, so such a face was not reached
/// (row `PF5502`). Read on both bodies, not taken from the Boolean:
/// - its loops run over the same edges in the same order and senses, a seam's two uses both
///   counted;
/// - each of those edges has the same curve, interval and end points;
/// - its surface is the one [`analytic_reading`] gives for its net, and nothing else.
///
/// The face is then the same piece of the same surface.
///
/// perf: one recognition per net of the body outside the reach set, the Boolean's own again.
///
/// # Errors
///
/// A spent budget or a stop.
fn only_read(
    at: &Brep,
    done: &Brep,
    f: FaceId,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let (Some(was), Some(is)) = (at.face(f), done.face(f)) else {
        return Ok(false);
    };
    if !matches!(was.surface(), Surface::Nurbs(_)) || matches!(is.surface(), Surface::Nurbs(_)) {
        return Ok(false);
    }
    let same_loops = was.loops().len() == is.loops().len()
        && was.loops().zip(is.loops()).all(|(a, b)| {
            a.uses().len() == b.uses().len()
                && a.uses().zip(b.uses()).all(|(x, y)| {
                    let (x, y) = (x.record(), y.record());
                    x.edge == y.edge && x.sense == y.sense
                })
        });
    if !same_loops {
        return Ok(false);
    }
    let same_edges = face_edges(at, f).into_iter().all(|e| {
        at.edge(e).zip(done.edge(e)).is_some_and(|(a, b)| {
            a.shape() == b.shape()
                && a.start().point() == b.start().point()
                && a.end().point() == b.end().point()
        })
    });
    if !same_edges {
        return Ok(false);
    }
    match analytic_reading(was.surface(), res, budget, stop) {
        Ok(read) => Ok(read.is_some_and(|r| r.surface == *is.surface())),
        Err(BooleanError::Exhausted { limit }) => Err(Exhausted { limit }.into()),
        Err(BooleanError::Cancelled) => Err(InsertError::Stopped),
        Err(_) => Ok(false),
    }
}

/// Touch `t`'s section region `P F (arc) Q`, counter-clockwise; `None` where it is refused.
pub(crate) fn section_of(t: &Touch, res: Resolution) -> Option<Region> {
    // the section region P F (arc) Q, counter-clockwise
    let ccw = cross2(sub(t.f, t.p), sub(t.q, t.p)) > 0.0;
    let short = |a: Point2, b: Point2| {
        if cross2(sub(a, t.c), sub(b, t.c)) > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        }
    };
    // P F along the kept face: a line, or a kept cylinder's short arc (row `PF1953`)
    let kept = |a: Point2, b: Point2| match t.kept_centre {
        None => Segment::line(a, b),
        Some(o) => Segment::arc(
            o,
            a,
            b,
            if cross2(sub(a, o), sub(b, o)) > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            },
        ),
    };
    if t.chord {
        let (a, b) = if ccw { (t.f, t.q) } else { (t.q, t.f) };
        let segs = vec![
            Segment::line(t.p, a),
            Segment::line(a, b),
            Segment::line(b, t.p),
        ];
        return Region::new(segs, Vec::new(), res).ok();
    }
    // row `PF8630`: a side `X Q` shorter than the resolution is none, and at `W` the arc runs along
    // the face rolled off, so the region closes past that face instead
    if let Some(RolledPast {
        w, past: Some(d), ..
    }) = t.rolled
    {
        let [p1, w1] = [t.p, w].map(|u| Point2::new(u.x + d, u.y));
        let segs = if ccw {
            vec![
                kept(p1, t.f),
                Segment::arc(t.c, t.f, w, short(t.f, w)),
                Segment::line(w, w1),
                Segment::line(w1, p1),
            ]
        } else {
            vec![
                Segment::line(p1, w1),
                Segment::line(w1, w),
                Segment::arc(t.c, w, t.f, short(w, t.f)),
                kept(t.f, p1),
            ]
        };
        return Region::new(segs, Vec::new(), res).ok();
    }
    let segs = match (t.rolled.map(|x| x.x), ccw) {
        (None, true) => vec![
            kept(t.p, t.f),
            Segment::arc(t.c, t.f, t.q, short(t.f, t.q)),
            Segment::line(t.q, t.p),
        ],
        (None, false) => vec![
            Segment::line(t.p, t.q),
            Segment::arc(t.c, t.q, t.f, short(t.q, t.f)),
            kept(t.f, t.p),
        ],
        // rolled past: P F (arc) X Q, X on the face across (row `PF5931`)
        (Some(x), true) => vec![
            kept(t.p, t.f),
            Segment::arc(t.c, t.f, x, short(t.f, x)),
            Segment::line(x, t.q),
            Segment::line(t.q, t.p),
        ],
        (Some(x), false) => vec![
            Segment::line(t.p, t.q),
            Segment::line(t.q, x),
            Segment::arc(t.c, x, t.f, short(x, t.f)),
            kept(t.f, t.p),
        ],
    };
    Region::new(segs, Vec::new(), res).ok()
}

/// The strip's region `section` swept along a line edge whose ends are not both planes square
/// to it (module docs: **Ends**): swept `t.past` past each end (as far as an end's surface may
/// cross the region, [`EndCut::reach`]), then cut by each end ([`cut_ends`]), the strip's own
/// point `inside` a point of the section near `P`, half way along the edge. `None` where the
/// sweep or a cut is refused, which [`roll`] refuses.
///
/// Row `PF3344`: an end face on a surface other than a plane or a radial cylinder (its
/// reach the face's own extent along the edge, [`Reach::Within`]) may have a surface that
/// crosses the strip a second time beyond that reach, off the face (a floor round's whole
/// cylinder, met again by a notch round's strip behind the round). That crossing is no end of
/// the strip: an end's surface cuts only the strip's part within the end's reach. Where the
/// two ends' reaches leave room between them, such an end cuts its own part of the strip,
/// swept from past its end to just past its reach, and the rest is a part of its own
/// ([`own_parts`]); the parts are joined by Boolean unions. A join that is not one lump is left
/// out.
///
/// Row `PF3524`: whatever the parts, the strip kept is refused unless each of
/// its faces on such an end's surface is that end's crossing, at the edge's end
/// ([`on_end_faces`]). The reach is a bound read from the face's box, so it may read too far
/// and still be sound; read far enough that no room is left, the whole strip was cut by such
/// a surface and kept its second crossing, off the face, as the strip's end (a Full-clean body
/// short of the round by the stretch past it). The test does not read the reach: a reach
/// that over-reads refuses the strip, never builds a wrong body. It also stands
/// for the parts' old margin test (a face kept on the end's surface past its reach).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn cut_strip(
    section: &Region,
    t: &Touch,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let Some(strip) = cut_strip_parts(section, t, budget, cx)? else {
        return Ok(None);
    };
    let o = t.sect.frame.origin();
    let du: Vec3 = t.sect.frame.z().into();
    let ends = [o, o + du * t.length];
    let res = cx.doc.resolution();
    // Each such end's surface, and the analytic surface the cuts' Booleans wrote it as on the
    // strip (row `PF4669`: a NURBS end read as its cylinder), so its faces are found on either.
    // perf: one structure test per such end, and a recognition only where a NURBS end's net
    // has a cone's, cylinder's, plane's or sphere's structure (not measured)
    let mut ends_by: Vec<(&Surface, Option<Surface>)> = Vec::new();
    for (c, _) in t
        .cuts
        .iter()
        .filter(|(c, _)| matches!(c.reach, Reach::Within(_)))
    {
        // With geometry promotion disabled (PF6194) the cuts' Booleans keep the end's net,
        // so its faces are found on the end's own surface and no reading is made.
        let read = if cx.promotes() {
            match analytic_reading(&c.by, res, budget, cx.stop) {
                Ok(r) => r.map(|r| r.surface),
                Err(BooleanError::Exhausted { limit }) => return Err(Exhausted { limit }.into()),
                Err(BooleanError::Cancelled) => return Err(InsertError::Stopped),
                // not read: the strip's faces on the end cannot be told, so it is not kept
                Err(_) => return Ok(None),
            }
        } else {
            None
        };
        ends_by.push((&c.by, read));
    }
    Ok(on_end_faces(&strip, ends, &ends_by, res).then_some(strip))
}

/// [`cut_strip`]'s strip before its end faces are proved: whole, or in parts.
///
/// # Errors
///
/// A spent budget or a stop.
fn cut_strip_parts(
    section: &Region,
    t: &Touch,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let du: Vec3 = t.sect.frame.z().into();
    let o = t.sect.frame.origin();
    let res = cx.doc.resolution();
    let tol = res.approx().mm();
    let lift = t.sect.lift(inside_section(t));
    if let Some(parts) = own_parts(t, du) {
        // perf: an extrude more per part and one Boolean union per joint, only where such an
        // end has room
        let mut joined: Option<Brep> = None;
        for part in parts {
            budget.charge(1)?;
            let span = Span {
                start: Length::from_mm(part.span[0]),
                end: Length::from_mm(part.span[1]),
            };
            let swept = match extrude(section, &t.sect.frame, span, cx) {
                Ok(swept) => swept,
                Err(e) => return refused(e.kind(), cx),
            };
            let caps: Vec<(Point3, Vec3)> = if t.past > tol {
                part.caps.iter().map(|c| (o + du * *c, du)).collect()
            } else {
                Vec::new()
            };
            let inside = lift + du * part.at;
            let Some(piece) = cut_ends(
                swept.body,
                part.cuts.iter().copied(),
                inside,
                &caps,
                budget,
                cx,
            )?
            else {
                return Ok(None);
            };
            joined = Some(match joined {
                None => piece,
                Some(sofar) => {
                    budget.charge(1)?;
                    cx.stop.check()?;
                    let u = match boolean(&sofar, &piece, BooleanOp::Union, cx) {
                        Ok(u) => u,
                        Err(e) => return refused(e.kind(), cx),
                    };
                    u.body
                }
            });
        }
        // the parts meet square to the edge on uncut stretches: joined, they are one lump, else
        // an end's surface reached a joint (a wrong strip)
        return Ok(joined.filter(|j| j.lumps().count() == 1));
    }
    budget.charge(1)?;
    let span = Span {
        start: Length::from_mm(-t.past),
        end: Length::from_mm(t.length + t.past),
    };
    let swept = match extrude(section, &t.sect.frame, span, cx) {
        Ok(swept) => swept,
        Err(e) => return refused(e.kind(), cx),
    };
    let inside = lift + du * (0.5 * t.length);
    // the sweep's caps: the planes square to the edge at either end of the sweep
    let caps: Vec<(Point3, Vec3)> = if t.past > tol {
        [-t.past, t.length + t.past]
            .into_iter()
            .map(|c| (o + du * c, du))
            .collect()
    } else {
        Vec::new()
    };
    cut_ends(
        swept.body,
        t.cuts.iter().map(|(c, _)| c),
        inside,
        &caps,
        budget,
        cx,
    )
}

/// Whether every face of `strip` on the surface of an end reaching by its face's extent
/// ([`Reach::Within`]; `by`: each such end's surface and the analytic surface a Boolean writes
/// it as, [`analytic_reading`]) is that end's own crossing: the cut of the strip's corner along the edge
/// (`P`'s line, the edge itself) by the surface at the edge's end, so a vertex of the face is
/// at one of `ends`, the edge's end points, within the resolution's accuracy. A face on the
/// surface with no such vertex is a crossing elsewhere along the strip (row `PF3344`'s second
/// crossing, behind the round, off the face; row `PF3524`'s too far reach), and leaves the
/// strip refused (`false`). Ends whose reach is closed in form (a plane, a radial
/// cylinder) are not read. The crossing's face itself may leave the end face's trim (on its
/// surface continued, where the strip stands proud of the face), so the test is the vertex,
/// not the trim.
fn on_end_faces(
    strip: &Brep,
    ends: [Point3; 2],
    by: &[(&Surface, Option<Surface>)],
    res: Resolution,
) -> bool {
    let tol = res.approx().mm();
    let Some(over) = strip.bounding_box() else {
        return false;
    };
    let at_end = |q: Point3| ends.iter().any(|e| (q - *e).length() <= tol);
    by.iter().all(|(by, read)| {
        strip
            .faces()
            .filter(|f| {
                same_surface(f.surface(), by, &over, res)
                    || read
                        .as_ref()
                        .is_some_and(|r| same_surface(f.surface(), r, &over, res))
            })
            .all(|f| {
                face_edges(strip, f.id()).into_iter().any(|e| {
                    strip
                        .edge(e)
                        .is_some_and(|x| at_end(x.start().point()) || at_end(x.end().point()))
                })
            })
    })
}

/// A part of the strip ([`cut_strip`], row `PF3344`): the ends that cut it, the span swept
/// along the edge from the strip's start, the place of the part's own point along it (on an
/// uncut stretch) and the places of the sweep's caps it reaches.
struct Part<'a> {
    cuts: Vec<&'a EndCut>,
    span: [f64; 2],
    at: f64,
    caps: Vec<f64>,
}

/// The strip's parts, each cut by its own ends only ([`cut_strip`]), where the strip's two
/// ends are cut by different faces, one of them or both on a surface whose reach is its face's
/// extent ([`Reach::Within`]). Such an end's surface may cross the strip again anywhere past
/// its reach, so its part ends there: at its reach plus a margin of the region's own width
/// (the joint's cap as wide as long, clear of the face and of the tolerance), the part's own
/// point half way through that margin. The rest of the strip is one part cut by the other end
/// where that is a plane or a radial cylinder (its crossing bounded by its reach), else, with
/// both ends such surfaces, an uncut middle between the two margins (none where they meet).
/// `None` where neither end is such a surface (both ends cut the whole strip, as before), a
/// reach is unbounded, or the two reaches leave no room between them.
fn own_parts(t: &Touch, du: Vec3) -> Option<Vec<Part<'_>>> {
    let [(c0, s0), (c1, s1)] = t.cuts.as_slice() else {
        return None;
    };
    let within = |c: &EndCut| matches!(c.reach, Reach::Within(_));
    if !within(c0) && !within(c1) {
        return None;
    }
    // the strip's start end first
    let ((a, sa), (b, sb)) = if s0 <= s1 {
        ((c0, s0), (c1, s1))
    } else {
        ((c1, s1), (c0, s0))
    };
    let v = [t.sect.lift(t.f), t.sect.lift(t.q)].map(|x| x - t.sect.frame.origin());
    let (ra, rb) = (a.reach(du, v)?, b.reach(du, v)?);
    let (lo, hi) = (sa + ra, sb - rb);
    if hi.partial_cmp(&lo) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    // the margin: the region's width (its farthest point off the edge), at most half the room
    // (two such ends then meet half way, with no middle)
    let g = v
        .iter()
        .map(|x| x.length())
        .fold(0.0, f64::max)
        .min(0.5 * (hi - lo));
    let (wa, wb) = (within(a), within(b));
    // the joints: past each such end's reach by the margin, else the other end's reach
    let (ja, jb) = if wa && wb && 2.0 * g >= hi - lo {
        let mid = 0.5 * (lo + hi);
        (mid, mid)
    } else {
        (if wa { lo + g } else { lo }, if wb { hi - g } else { hi })
    };
    // the middle part's span: from each such end's joint, else from past the sweep's end
    let from = if wa { ja } else { -t.past };
    let to = if wb { jb } else { t.length + t.past };
    let mut parts = Vec::with_capacity(3);
    if wa {
        parts.push(Part {
            cuts: vec![a],
            span: [-t.past, ja],
            at: lo + 0.5 * g,
            caps: vec![-t.past],
        });
    }
    let (mut cuts, mut caps) = (Vec::new(), Vec::new());
    if !wa {
        cuts.push(a);
        caps.push(-t.past);
    }
    if !wb {
        cuts.push(b);
        caps.push(t.length + t.past);
    }
    // with both such ends meeting half way, no middle
    if ja < jb {
        parts.push(Part {
            cuts,
            span: [from, to],
            at: 0.5 * (ja + jb),
            caps,
        });
    }
    if wb {
        parts.push(Part {
            cuts: vec![b],
            span: [jb, t.length + t.past],
            at: hi - 0.5 * g,
            caps: vec![t.length + t.past],
        });
    }
    Some(parts)
}

/// An open arc's region `section` turned past each end on a plane off the axis (row `PF2339`,
/// module docs: **Ends**) by that end's angle ([`ArcEnd::past`]), then cut by those planes
/// ([`cut_ends`]), the arc's own point `inside` a point of the section near `P` at the arc's
/// middle. `None` where the turn or a cut is refused, which [`roll`] refuses.
///
/// # Errors
///
/// A spent budget or a stop.
fn cut_turn(
    section: &Region,
    t: &Touch,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let Turn::Partial { from, to } = t.turn else {
        return Ok(None);
    };
    let past = t.arc_cuts.clone().map(|x| x.map(|(_, p)| p));
    let [p0, p1] = past.map(|x| x.unwrap_or(0.0));
    budget.charge(1)?;
    let turn = Turn::Partial {
        from: from - p0,
        to: to + p1,
    };
    let swept = match revolve(section, &t.sect.frame, turn, cx) {
        Ok(swept) => swept,
        Err(e) => return refused(e.kind(), cx),
    };
    let o = t.sect.frame.origin();
    let (radial, a): (Vec3, Vec3) = (t.sect.frame.x().into(), t.sect.frame.y().into());
    let side = a.cross(radial);
    // the section's point at angle `th` of the turn (right-handed about the axis)
    let at = |x: Point2, th: f64| {
        let (sn, cs) = (fmath::sin(th), fmath::cos(th));
        o + radial * (x.x * cs) + side * (x.x * sn) + a * x.y
    };
    let inside = at(inside_section(t), 0.5 * (from + to));
    // the turn's caps at the cut ends: the half planes through the axis at their angles
    let caps: Vec<(Point3, Vec3)> = [(past[0], from - p0), (past[1], to + p1)]
        .into_iter()
        .filter(|(x, _)| x.is_some())
        .map(|(_, th)| {
            let (sn, cs) = (fmath::sin(th), fmath::cos(th));
            (o, a.cross(radial * cs + side * sn))
        })
        .collect();
    let cuts = t.arc_cuts.iter().flatten().map(|(c, _)| c);
    cut_ends(swept.body, cuts, inside, &caps, budget, cx)
}

/// A point inside the section: a tenth of the way from P to the middle of F and Q (the arc
/// bulges from the chord F Q towards P but stays clear of it).
fn inside_section(t: &Touch) -> Point2 {
    Point2::new(
        t.p.x + 0.1 * (0.5 * (t.f.x + t.q.x) - t.p.x),
        t.p.y + 0.1 * (0.5 * (t.f.y + t.q.y) - t.p.y),
    )
}

/// The region `swept` past its ends cut by each end's surface ([`scx_boolean::split`]),
/// keeping the lump that holds the region's own point `inside`. `None` where a split or the
/// lump's part is refused, the point is on a boundary, or the lump kept still has a face on a
/// cap of the sweep, a plane `caps` names by a point and its normal (an end's surface does not
/// cross the region within its reach).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn cut_ends<'c>(
    mut swept: Brep,
    cuts: impl Iterator<Item = &'c EndCut>,
    inside: Point3,
    caps: &[(Point3, Vec3)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    for c in cuts {
        budget.charge(1)?;
        cx.stop.check()?;
        // perf: a split builds both sides and one is parted off, where a cylinder or plane end
        // was one Boolean with a tool body (ring tab test 620.9M -> 779.4M; SD179)
        let sides = match split(&swept, &Tool::Surface(&c.by), cx) {
            Ok(sides) => sides,
            Err(e) => return refused(e.kind(), cx),
        };
        let body = sides.done.body;
        // the region's side; of several lumps there, the one holding the region's own point
        let side = if c.front { &sides.front } else { &sides.back };
        let lump = match side.as_slice() {
            [] => return Ok(None),
            [one] => *one,
            _ => {
                cx.rest_on_nets(&body);
                let lump = match classify_point_under(
                    &body,
                    inside,
                    cx.settings.proofs,
                    budget,
                    cx.stop,
                ) {
                    Ok(PointClass::In(lump)) => lump,
                    Ok(_) => return Ok(None),
                    Err(e) => return refused(e.kind(), cx),
                };
                if !side.contains(&lump) {
                    return Ok(None);
                }
                lump
            }
        };
        let Ok((kept, _)) = body.part(&[lump], cx.doc) else {
            return Ok(None);
        };
        swept = kept;
    }
    // every cap of the sweep cut away: no face of the lump on a cap's plane
    let tol = cx.doc.resolution().approx().mm();
    let capped = swept.faces().any(|f| match f.surface() {
        Surface::Plane(p) => {
            let n: Vec3 = p.frame().z().into();
            caps.iter().any(|(at, m)| {
                let m = m.normalized().map_or(*m, |x| *x);
                n.cross(m).length() <= 1e-9 && (p.frame().origin() - *at).dot(m).abs() <= tol
            })
        }
        _ => false,
    });
    if capped {
        return Ok(None);
    }
    Ok(Some(swept))
}

#[cfg(test)]
mod tests {
    use super::*;

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_brep::op::Proofs;
    use scx_mass::{RelAccuracy, volume};
    use scx_testkit::bodies::made;

    /// The edge of `b` nearest `q`.
    fn edge_near(b: &Brep, q: Point3) -> EdgeId {
        let near = |e: &scx_brep::Edge<'_>| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return f64::INFINITY;
            };
            (0..=64)
                .map(|i| {
                    (curve.point(interval.min() + interval.length() * f64::from(i) / 64.0) - q)
                        .length()
                })
                .fold(f64::INFINITY, f64::min)
        };
        b.edges()
            .map(|e| (near(&e), e.id()))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|x| x.1)
            .unwrap()
    }

    fn ask(b: &Brep, q: Point3, r: f64) -> BlendAsk {
        BlendAsk {
            edges: vec![edge_near(b, q)],
            size: crate::Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }
    }

    fn vol(b: &Brep) -> f64 {
        let (mut scratch, mut budget) = (scx_brep::op::Scratch::new(), Budget::unlimited());
        volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut scratch,
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
        .value
    }

    #[test]
    fn a_strip_ending_on_a_nurbs_face_is_never_cut_wrong_by_a_reach_read_too_far() {
        // row PF3524 (order-review-4): a 50 x 50 x 20 block notched x < 10, z > 15, its front
        // bottom edge rounded 20 and that round's cylinder written as its NURBS image over the
        // whole turn, so the notch round's strip (5.1) ends at the front on a NURBS face
        // (`Reach::Within`) whose surface crosses the strip again behind the round, at
        // y = 20 + sqrt(375), off the face. The reach is a bound read from the face's box:
        // read too far (still sound) it left no room for the end's own part, the whole strip
        // was cut by the surface and kept that second crossing as its back end, a Full-clean
        // body 43437.088476 short of the round's 43495.089917 (or4_nurbs_sweep, turned 37
        // degrees about z, with the frame of row PF3472 off). Every looser reach gives the
        // strip of the true reach or none, never another
        let doc = Document::default();
        let block = |lo: [f64; 3], size: [f64; 3]| {
            let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
            made::block(&frame, size.map(Length::from_mm), &doc)
                .unwrap()
                .body
        };
        let d = 50.0;
        let notched = boolean(
            &block([0.0; 3], [50.0, d, 20.0]),
            &block([-1.0, -1.0, 15.0], [11.0, d + 2.0, 6.0]),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let floor = crate::blend(
            &notched,
            &[ask(&notched, Point3::new(25.0, 0.0, 0.0), 20.0)],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .done
        .body;
        let cyl: Vec<_> = floor
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 20.0).abs() < 1e-9))
            .map(|f| (f.id(), f.uv_box().unwrap()))
            .collect();
        assert_eq!(cyl.len(), 1);
        let mut draft = floor.into_draft();
        for (id, uv) in &cyl {
            let tau = 20.0 * core::f64::consts::TAU;
            let whole = Extent2d::from_corners(
                Point2::new(uv.min().x - 0.125 * tau, uv.min().y),
                Point2::new(uv.max().x + 0.625 * tau, uv.max().y),
            )
            .unwrap();
            let face = draft.face_mut(*id).unwrap();
            let image = face.surface.to_nurbs(&whole).unwrap();
            face.surface = Surface::Nurbs(Arc::new(image));
            draft
                .write_pcurves_fitting(
                    *id,
                    &doc,
                    Proofs::Prove,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
        }
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let a = ask(&body, Point3::new(10.0, 0.5 * d, 15.0), 5.1);
        let e = a.edges[0];
        let res = doc.resolution();
        let tol = res.approx().mm();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let t = faces_of(&body, e)
            .into_iter()
            .find_map(|f| gates(&body, e, f, &a, tol, true, &mut budget, &stop).unwrap())
            .unwrap();
        let section = section_of(&t, res).unwrap();
        let du: Vec3 = t.sect.frame.z().into();
        let v = [t.sect.lift(t.f), t.sect.lift(t.q)].map(|x| x - t.sect.frame.origin());
        let true_reach = t
            .cuts
            .iter()
            .find_map(|(c, _)| matches!(c.reach, Reach::Within(_)).then(|| c.reach(du, v)))
            .flatten()
            .unwrap();
        // the reach of each such end read as `d`, the sweep as far as the farthest end's
        let loosen = |t: &mut Touch, d: f64| {
            for (c, _) in &mut t.cuts {
                if let Reach::Within(_) = c.reach {
                    c.reach = Reach::Within(d);
                }
            }
            t.reach = t
                .cuts
                .iter()
                .map(|(c, _)| c.reach(du, v).unwrap())
                .fold(0.0, f64::max);
            t.past = t.reach;
        };
        let mut t = t;
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let strip = |t: &Touch, checked: bool, cx: &mut Cx<'_>| {
            let mut budget = Budget::unlimited();
            if checked {
                cut_strip(&section, t, &mut budget, cx).unwrap()
            } else {
                cut_strip_parts(&section, t, &mut budget, cx).unwrap()
            }
        };
        let right = vol(&strip(&t, true, &mut cx).expect("the true reach cuts the strip"));
        // read far enough to leave no room for the end's own part, the unproved strip is cut
        // at the second crossing (the wrong body's route); proved, it is refused
        loosen(&mut t, 2.0 * d);
        let wrong = strip(&t, false, &mut cx).map(|b| vol(&b));
        assert!(
            wrong.is_some_and(|w| (w - right).abs() > 1.0),
            "{wrong:?} vs {right}"
        );
        assert!(strip(&t, true, &mut cx).is_none());
        // every looser reach: the true strip or none
        for k in [1.25, 1.5, 1.75, 1.9, 2.0, 2.1, 2.5, 3.0, 5.0] {
            loosen(&mut t, k * true_reach);
            let got = strip(&t, true, &mut cx).map(|b| vol(&b));
            assert!(
                got.is_none_or(|g| (g - right).abs() <= 1e-9 * right),
                "reach {k} x {true_reach}: {got:?} vs {right}"
            );
        }
    }

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    /// An end's reach is what it reaches, however far the sweep goes on past it: a net flat and
    /// square reaches nothing, a plane a hair off square a few zones, and both are swept past
    /// by the region's width.
    #[test]
    fn the_sweep_s_room_past_an_end_is_not_its_reach() {
        let cut = |reach: Reach| {
            let by = Surface::Plane(Plane::new(Frame::WORLD));
            (
                EndCut {
                    by,
                    read: 0.0,
                    front: false,
                    reach,
                },
                0.0,
            )
        };
        let tol = 1e-5;
        let at = |cuts: &[(EndCut, f64)], w: f64| {
            swept_past(cuts, Vec3::Z, [v(w, 0.0, 0.0), v(0.0, 1.0, 0.0)], tol).unwrap()
        };
        let near = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs().max(1.0);
        let net = at(&[cut(Reach::Within(0.0))], 4.0);
        assert!(net.reach == 0.0 && near(net.past, 4.0), "{net:?}");
        // 5e-10 off square: 1e-4 at the far corner of a region 2e5 wide
        let lean = v(5e-10, 0.0, 1.0);
        let plane = at(&[cut(Reach::Plane(lean))], 2e5);
        assert!(
            near(plane.reach, 1e-4) && near(plane.past, 2e5),
            "{plane:?}"
        );
        // beside an end that does reach, the farther of each
        let both = at(&[cut(Reach::Within(0.0)), cut(Reach::Within(1.5))], 4.0);
        assert!(near(both.reach, 1.5) && near(both.past, 4.0), "{both:?}");
        let far = at(&[cut(Reach::Within(6.0)), cut(Reach::Within(0.0))], 4.0);
        assert!(near(far.reach, 6.0) && near(far.past, 6.0), "{far:?}");
    }

    /// A strip 6 long, the foot 4 from its edge, one square end a net and promotion disabled
    /// (row `PF5502`): the net is cut, so the sweep goes on by 4 past both ends, and all 6 of
    /// the foot is still tested. On a floor 3 wide it is off the trim, on one 10 wide on it.
    #[test]
    fn a_short_strip_s_foot_is_tested_along_its_whole_length() {
        let doc = Document::default();
        let tol = doc.resolution().approx().mm();
        let block = |x: f64, z: f64| {
            made::block(&Frame::WORLD, [x, 6.0, z].map(Length::from_mm), &doc)
                .unwrap()
                .body
        };
        // the wall 1 above the floor: a ball of 8.5 on its top edge rests 4 from it
        let r = 8.5;
        for (floor, on) in [(3.0, false), (10.0, true)] {
            let body = boolean(
                &block(2.0 + floor, 2.0),
                &block(2.0, 3.0),
                BooleanOp::Union,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            let mid = Point3::new(2.0, 3.0, 2.0);
            let end = end_at(&body, 6.0);
            let body = scx_bodyq::nurbs_twin_of(&body, &[end]).unwrap().body;
            let a = ask(&body, mid, r);
            let e = a.edges[0];
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let t = faces_of(&body, e)
                .into_iter()
                .find_map(|f| gates(&body, e, f, &a, tol, false, &mut budget, &stop).unwrap())
                .unwrap();
            assert_eq!(t.cuts.len(), 2);
            assert!(t.reach <= tol && t.past >= 4.0, "{} {}", t.reach, t.past);
            let (_, rail) = kept_support(&t, doc.resolution()).unwrap();
            let over = t.foot(&rail).unwrap();
            let Curve::Line(l) = &rail else {
                panic!("the foot's rail is a line");
            };
            let tested = over.length() * l.direction().length();
            assert!((tested - 6.0).abs() <= 2.0 * tol, "{tested}");
            let lies = curve_lies_on_face(
                &body,
                t.kept,
                &rail,
                over,
                doc.resolution().approx(),
                &mut budget,
                &stop,
            )
            .unwrap();
            assert_eq!(!matches!(lies, Lies::OutsideTrim), on, "{lies:?}");
        }
    }

    /// The face of `b` in the plane y = `y`.
    fn end_at(b: &Brep, y: f64) -> FaceId {
        b.faces()
            .find(|f| {
                f.uses().all(|u| {
                    let g = b.edge(u.record().edge).unwrap();
                    [g.start(), g.end()]
                        .iter()
                        .all(|v| (v.point().y - y).abs() < 1e-9)
                })
            })
            .unwrap()
            .id()
    }

    #[test]
    fn a_direction_between_two_normals_is_in_their_fan() {
        let (n0, n1) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        assert!(in_fan(v(1.0, 1.0, 0.0), n0, n1, FAN));
        assert!(!in_fan(v(1.0, -0.1, 0.0), n0, n1, FAN));
        assert!(!in_fan(v(-1.0, -1.0, 0.0), n0, n1, FAN));
        // on a normal is not strictly inside
        assert!(!in_fan(n0, n0, n1, FAN));
        // a tangent edge has no fan
        assert!(!in_fan(v(1.0, 0.0, 0.0), n0, n0, FAN));
    }

    #[test]
    fn the_ball_on_a_step_s_rim_is_where_its_offset_meets_the_rim_circle() {
        // the floor y = 0 kept, the ball above it at 4; the step's rim at (0, 2): the centre
        // is at x = sqrt(16 - 4) = sqrt(12) (the larger root)
        let c = centre_on_edge(
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(0.0, 1.0),
            Point2::new(0.0, 2.0),
            4.0,
        );
        let c = c.unwrap_or(Point2::new(f64::NAN, f64::NAN));
        assert!((c.x - 12.0_f64.sqrt()).abs() < 1e-15 && (c.y - 4.0).abs() < 1e-15);
        // the pin's step: the wall rho = 5.5 kept, ball outward at 10, the rim at (7, 10):
        // the centre at (15.5, 10 + sqrt(27.75))
        let c = centre_on_edge(
            Point2::new(5.5, 10.0),
            Point2::new(0.0, 1.0),
            Point2::new(1.0, 0.0),
            Point2::new(7.0, 10.0),
            10.0,
        )
        .unwrap_or(Point2::new(f64::NAN, f64::NAN));
        assert!((c.x - 15.5).abs() < 1e-14 && (c.y - (10.0 + 27.75_f64.sqrt())).abs() < 1e-14);
        // a rim farther than the ball reaches has no touch
        assert!(
            centre_on_edge(
                Point2::new(0.0, 0.0),
                Point2::new(1.0, 0.0),
                Point2::new(0.0, 1.0),
                Point2::new(0.0, 9.0),
                4.0,
            )
            .is_none()
        );
    }

    #[test]
    fn a_section_s_reach_off_the_axis_counts_the_arc_s_bulge() {
        // the arc from below the centre round past its left point: the reach is the circle's
        let c = Point2::new(7.0, 0.0);
        let (sn, cs) = (
            fmath::sin(170_f64.to_radians()),
            fmath::cos(170_f64.to_radians()),
        );
        let q = Point2::new(7.0 + cs, sn);
        let (lo, hi) = section_reach(Point2::new(7.5, -1.0), Point2::new(7.0, -1.0), q, c, 1.0);
        assert!(
            (lo - 6.0).abs() < 1e-15 && (hi - 7.5).abs() < 1e-15,
            "{lo} {hi}"
        );
        // the arc short of it: the corners'
        let q = Point2::new(7.0 + cs, -sn);
        let (lo, _) = section_reach(Point2::new(7.5, -1.0), Point2::new(7.0, -1.0), q, c, 1.0);
        assert!((lo - q.x).abs() < 1e-15, "{lo}");
    }

    #[test]
    fn an_end_plane_off_the_axis_is_crossed_past_the_end_by_the_section_s_spread() {
        // the plane x = 2 about an axis at the origin (s = -2), the end on the arc of radius 6
        // turning out towards the larger crossing angle: a circle of radius rho crosses it at
        // acos(2 / rho)
        let end = ArcEnd {
            cut: EndCut {
                by: Surface::Plane(Plane::new(Frame::WORLD)),
                read: 0.0,
                front: false,
                reach: Reach::Plane(Vec3::X),
            },
            s: -2.0,
            branch: 1.0,
            rho: 6.0,
            out: 1.0,
        };
        let a = |rho: f64| fmath::acos(2.0 / rho);
        let m = end.moves(8.0).unwrap_or(f64::NAN);
        assert!((m - (a(8.0) - a(6.0))).abs() < 1e-15);
        // the farthest crossing out of the arc, and the spread from the nearest again
        let past = end.past(5.0, 8.0).unwrap_or(f64::NAN);
        assert!(
            (past - (2.0 * a(8.0) - a(6.0) - a(5.0))).abs() < 1e-15,
            "{past}"
        );
        // a circle inside the plane's distance is not crossed
        assert!(end.past(1.5, 8.0).is_none());
    }

    #[test]
    fn an_arc_through_the_axis_folds_and_one_clear_of_it_does_not() {
        // the pin's step: the centre at (15.5, 15.27), far from the axis
        let s = 27.75_f64.sqrt();
        let c = Point2::new(15.5, 10.0 + s);
        assert!(!folds(
            c,
            Point2::new(5.5, 10.0 + s),
            Point2::new(7.0, 10.0),
            10.0,
            1e-9
        ));
        // a ball about (3, 0) of radius 4 from (3, 4) to (3, -4) the short way round through
        // (-1, 0) crosses the axis
        let c = Point2::new(3.0, 0.0);
        assert!(folds(
            c,
            Point2::new(3.0, 4.0),
            Point2::new(-0.2, -2.4),
            4.0,
            1e-9
        ));
        // the same ball's arc on the far side, (7, 0) between its ends, does not
        assert!(!folds(
            c,
            Point2::new(3.0, -4.0),
            Point2::new(7.0, 0.0),
            4.0,
            1e-9
        ));
    }

    /// An L bracket, floor and wall 2 thick, 20 wide and 10 high, 20 long along y, every face a
    /// net, and its inside edge.
    fn bracket_of_nets() -> (Brep, EdgeId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let block = |w: f64, h: f64| {
            made::block(&Frame::WORLD, [w, 20.0, h].map(Length::from_mm), &doc)
                .unwrap()
                .body
        };
        let body = boolean(
            &block(20.0, 2.0),
            &block(2.0, 10.0),
            BooleanOp::Union,
            &mut cx,
        )
        .unwrap()
        .body;
        let ids: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let twin = scx_bodyq::nurbs_twin_of(&body, &ids).unwrap().body;
        let e = edge_near(&twin, Point3::new(2.0, 10.0, 2.0));
        (twin, e)
    }

    /// Row PF5502 (t2 1222jT): the gates on nets with every budget up to the one they need
    /// answer the halt, never "not a roll", which would send the round down another route.
    #[test]
    fn the_gates_short_of_budget_are_halted_at_every_step() {
        let (body, e) = bracket_of_nets();
        let ask = ask(&body, Point3::new(2.0, 10.0, 2.0), 8.1);
        let wall = faces_of(&body, e)
            .into_iter()
            .find(|f| {
                let n = outward_at(
                    &body,
                    *f,
                    Point3::new(2.0, 10.0, 2.0),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                n.unwrap().unwrap().x.abs() > 0.5
            })
            .unwrap();
        let tol = body.resolution().approx().mm();
        let mut limit = 0;
        loop {
            let mut budget = Budget::new(limit);
            let got = gates(&body, e, wall, &ask, tol, true, &mut budget, &Stop::new());
            match got {
                Err(Halt::Exhausted(_)) => limit += 1,
                Ok(Some(t)) => {
                    assert!(t.promoted);
                    break;
                }
                Ok(None) => panic!("limit {limit}: not a roll"),
                Err(Halt::Stopped) => panic!("limit {limit}: stopped"),
            }
        }
        assert!(limit > 0, "the gates charge their work");
    }

    /// Row PF5502 (t2 1222jT): a face counts as only read where nothing but its surface's
    /// writing changed. A union on the bracket's floor writes the far nets as their planes,
    /// each only read, and splits the floor. With the underside then moved down, the faces
    /// beside it keep the same surfaces and edge ids on longer edges: reached.
    #[test]
    fn a_face_is_only_read_where_its_edges_stay_too() {
        let doc = Document::default();
        let res = doc.resolution();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let (body, _) = bracket_of_nets();
        let up = Frame::new(Point3::new(8.0, 8.0, 2.0), Vec3::Z, Vec3::X).unwrap();
        let stud = made::block(&up, [Length::from_mm(3.0); 3], &doc)
            .unwrap()
            .body;
        let done = boolean(&body, &stud, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let read_only = |done: &Brep, f: FaceId| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            only_read(&body, done, f, res, &mut budget, &stop).unwrap()
        };
        let ids: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let floor = |f: &FaceId| {
            let at = Point3::new(15.0, 10.0, 2.0);
            let s = body.face(*f).unwrap().surface();
            let foot = s
                .invert(at, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            (s.point(foot.foot().at) - at).length() < 1e-9
        };
        for f in &ids {
            assert_eq!(read_only(&done, *f), !floor(f), "{f:?}");
        }
        let under = *ids
            .iter()
            .find(|f| match done.face(**f).unwrap().surface() {
                Surface::Plane(p) => {
                    let n: Vec3 = p.frame().z().into();
                    n.z.abs() > 0.5 && p.frame().origin().z.abs() < 1e-9
                }
                _ => false,
            })
            .unwrap();
        let Surface::Plane(p) = done.face(under).unwrap().surface() else {
            panic!("written as its plane");
        };
        let f = p.frame();
        let down = Frame::new(f.origin() - Vec3::Z, Vec3::from(f.z()), Vec3::from(f.x())).unwrap();
        let moved =
            scx_local::replace_faces(&done, &[(under, Surface::Plane(Plane::new(down)))], &mut cx)
                .unwrap()
                .body;
        let mut kept_ids = 0;
        for f in &ids {
            let beside = faces_beside(&done, under).contains(f);
            if beside {
                assert_eq!(face_edges(&body, *f), face_edges(&moved, *f));
                kept_ids += 1;
            }
            assert_eq!(
                read_only(&moved, *f),
                !floor(f) && !beside && *f != under,
                "{f:?}"
            );
        }
        assert_eq!(kept_ids, 4);
    }

    /// The faces sharing an edge with `f`.
    fn faces_beside(b: &Brep, f: FaceId) -> BTreeSet<FaceId> {
        face_edges(b, f)
            .into_iter()
            .flat_map(|e| faces_of(b, e))
            .filter(|g| *g != f)
            .collect()
    }
}
