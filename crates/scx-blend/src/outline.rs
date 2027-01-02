// Written for solidcorex. Apache-2.0.
//! A convex round bigger than a face beside its edge keeps that face's far edge (row
//! `PF3892`, pin #30567: `blend::fillet_outline` and
//! `FilletSession::end_round_on_outline`, tangency-labs/solidcraft#30466, solidcore #2541).
//!
//! A convex round rolls a ball between two faces. Where one face is narrower than the ball
//! reaches, its rail runs past that face's far edge (the rim), a convex edge where the body's
//! outline turns away. Rolled past ([`EdgeOverflow::RollPast`], the crease trim and the analytic
//! roll of [`crate::overflow`]) the round is built on that face continued and trimmed at its
//! crease with the face beyond, which swallows the rim and cuts into the face beyond. Kept
//! ([`EdgeOverflow::KeepEdges`], the default) the ball touches the rim instead: it stays
//! tangent to the face it keeps and passes through the rim, so the round ends on the body's
//! outline and only the material above that arc goes.
//!
//! **A far edge that is a foot** (row `PF7858`, the owner's D134 to D136; the pin's
//! `run_out::plan_past_narrow_side`, `rim_run_out`, #35133). The side beside the edge may end
//! where another face stands out from it: a low step on a floor, a boss's side, a counterbore's.
//! The same ball touches that edge, by the same decision: the region between the ball and the
//! two faces does not depend on which way the outline turns there. Asked to be cut under a
//! wall's foot ([`WallFoot::CutUnder`], a pick) the blend is, and that edge is not kept.
//! The wall's height plays no part. The foot must be the face's boundary along the whole edge, in
//! one piece or split ([`joined_rim`]): where a post or a wall covers a part of the run the
//! blend is not resized, and stops on it by the wall's own rule. A foot that runs along the whole
//! edge at a slant takes no one section: rolled past, and said ([`feet_passed`]). In a request
//! of several edges a foot is kept where no other picked edge shares a corner with it
//! (`insert::feet_in_turns`), and by rounds that meet at a corner of a low top ([`crate::low_corner`]),
//! else rolled past and said.
//!
//! **A chamfer** (row `PF7858`) wider than one of its two faces ends at that face's far edge
//! too where that is a foot, and keeps its distance on the other: the region is the triangle `P F
//! Q`, its cut the chord `F Q`, a plane or a cone. So does one of two typed distances. The
//! distance not reached is named ([`NotHonoured::DistanceStopsAtEdge`]). A typed angle never
//! changes: such a chamfer rolls past and says so, or is refused naming the distance that ends at
//! the far edge ([`angle_past`]). Past both faces' far edges, and where the foot would leave the
//! kept face, a chamfer rolls past as a round does; so does one past an outer far edge (a
//! plate's bottom, a wall's other side), as the pin's, or it is refused as too large there. The pin has no such setting for two typed sizes (docs/12 `typed-chamfer-past-a-low-side`).
//!
//! **Decided** as the pin decides it, in the round's section, where it is exact ([`decide`]):
//! along a straight edge between two planes, or along a closed circular edge between a plane
//! square to its axis and a coaxial cylinder. A rim of a face counts where the ball's rail on
//! that face runs past it by more than the body's tolerance ([`rims_of_face`]: a convex sharp
//! edge of the face along the whole round). How far the ball on the face's continuation then
//! passes inside the rim does not matter (row `PF8630`): a radius a hair over the wall passes it
//! by less than the tolerance, where the pin rolls past. The ball then touches the rim and is
//! tangent to the other face, if its foot there lies on that face (short of its own rim) and it cuts neither face; exactly one such ball, or
//! the round rolls past. Along a straight edge the ball's contact line must stay on the kept
//! face over the edge's length ([`contact_on_face`]); about an axis the region the round
//! takes must stay clear of the axis (`on_edge::folds`: a ring torus, or a spindle torus
//! whose arc keeps to the apple, row `PF6105`, where the pin rolls past); and the surface
//! tangent to the ball along the rim (the face turned about it, or the wall's cylinder leaned
//! into a cone) must turn the face's normal by less than a right angle. About a closed rim the
//! ball's contact circle must not run off the kept face over a smooth edge ([`contact_stays`],
//! row PF6114): no ball about the axis touches the face beyond. Where that face curves tighter
//! than the ball the round is refused as too large, naming the size whose contact stays on the
//! flat; else as a roll-over not made. Of a request of several edges each round is read so, as if
//! picked alone, and those that keep an outer far edge are cut first ([`crate::kept_first`], row
//! `PF7336`; the pin takes only a request of one). Only a round of one edge and one constant radius whose ends are cut by planes is taken, as the
//! pin does: every other face at its edge's ends planar, or, beyond the pin
//! (row `PF6378`), a cylinder the round ends beside on the plane tangent to it there (a lip's
//! rounded nose, [`crate::free_cap::ledge_plane`]). A side the edge runs on into within the 10 degrees of
//! a smooth end ([`crate::side_trim::runs_on`]), turned out, in line or turned in, does not end it: the
//! round ends square at the vertex (rows `PF9250`, `PF9187`). A net end wall whose own turn is
//! not read refuses the round kept, naming it ([`CreaseError::SideUnread`]).
//!
//! **Nets** (row `PF7782`). Along a straight edge a face written as a net is read on the plane
//! its own corners span ([`crate::own_plane`]), with nothing recognized in the net, so it and
//! the plane it stands for are one answer with geometry promotion on or off. The net is held to
//! half the body's zone ([`Resolution::approx`]), in place alone: a test of the corner plane, where
//! the rules for ledges above and for a narrow wall below let it be asked. A net proved off
//! that plane is a curved face: the round rolls past, as beside a curved face of any kind, and
//! warns that the rim was not kept ([`NotHonoured::EdgeRolledPast`]). One proved neither rolls
//! past with that warning too under Prove, the proof owed ([`Owed::NetPlaneUntold`]); under
//! Sample it keeps the rim where every point tried on the net is that near, decided at
//! the site [`DecisionSite::NetOwnPlane`]. Where the net not kept to a plane is the face the round
//! is wider than, rolling past is refused instead (row `PF7881`, **Not taken here**).
//! What the nets stand off those planes is counted (row `PF7157`): of the round's two faces
//! together, and of the end that moves the round's end the more. An edge made that states a figure
//! states that with it ([`crate::carried_end::restated`]); one that states none lies within the zone,
//! and nets together farther than the zone refuse the round, naming the far edge
//! ([`RollWhy::FarEdge`]).
//!
//! **Built** as the edge roll's ball ([`crate::on_edge`], the concave twin: the ball resting on
//! the kept face and touching a sharp edge, recorded as [`MadeBlend::OnEdge`]): the section
//! region `P F (arc) Q`, `P` on the edge, `F` the ball's foot on the kept face and `Q` the rim,
//! extruded along a straight edge (cut by its end planes) or turned whole about the axis, is
//! taken from the body by one Boolean difference. The round is the exact cylinder or torus the
//! arc sweeps. The pin builds the same round by rolling its ball on the surface tangent to it
//! along the rim (that surface in place of the face, the round's rail the rim); here the
//! decision is the pin's and the round is written in closed form.
//!
//! **Curved ends** (row `PF9129`, beyond the pin, whose outline takes plane ends). A straight edge may end
//! at hollow faces that cut into the narrow face (bites). The region is then swept past both ends into the
//! air and not cut: the bites cut the round ([`open_ends`]). That is done only where every face in the
//! sweep's way is read to let each line along the edge out of the part once; otherwise the round rolls
//! past the far edge, and says so.
//!
//! **Open arcs** (row `PF4981`, beyond the pin, whose outline takes only a closed circle: a
//! disc with a bite `r 10` cut through its rim, the rim's big arc rounded `r 22` past the 20 mm
//! wall). An open circular edge is decided as a closed one, in the same section, where its two
//! end vertices each have one other face and that is one face `g` (the bite's wall, any
//! surface); the face rolled off is the strip between the edge and its far rim (a coaxial arc
//! covering the edge's turn) closed on `g` at both ends; and `g`, and every other face whose
//! box (interior and rim) reaches the region's `(rho, z)` box, is a cut into the solid the kept
//! face, the face rolled off and the face across bound turned about the axis: a face of the
//! edge's own solid, a plane or cylinder ruled along the axis, its edges inside that solid
//! ([`open_arc_clear`]). Material carried on past the wall (an outward tab joined on where the
//! bite is cut, review 1220zzIW) is not taken: the region turned whole would cut it clean off;
//! nor is a face of another solid in reach (a ball sitting in the bite, review 1220zzJG): the
//! region would cut it too. Where such a thing stands off the arc's own run (row PF7858, a pad
//! across the axis from a half rim) a kept region is turned over that run alone, on past the plane it
//! ends at ([`own_run`]). Else the region is turned whole, as a closed
//! rim's: past the arc's
//! ends it is the round continued until `g` cuts it, or until it meets itself where `g` does
//! not reach across the section (the bite reaches in to `rho = 40`, the round to `rc = 28.09`,
//! so the round passes in front of the bite and the bite cuts a hole through its band). Ends
//! on two faces (a disc with two bites) are not taken: the whole turn would reach the other
//! arc's material.
//!
//! **Rolled past** (row `PF5931`, beyond the pin for the user's bite, whose roll refuses it
//! with status 1001 while it builds a bite square to the axes). An open arc rolled past its
//! wall ([`EdgeOverflow::RollPast`], or kept where the outline takes no ball, [`touch`]: none
//! decided, or one whose arc would reach the axis; a spindle whose arc stays clear is kept,
//! row `PF6105`, superseding row `PF5959`'s ring-torus test) is the closed rim's analytic
//! roll ([`crate::overflow`]) continued until the arc's end face cuts it: the ball tangent to the kept face and to the face rolled off (a coaxial cylinder)
//! continued, its arc from its foot `F` on the kept face crossing the face across (a plane
//! square to the axis) at `X`. The region `P F (arc) X Q`, `Q` the rim rolled past, is turned
//! whole and taken from the body under the same conditions as a kept open arc's, the box
//! read over `X` too. A round whose ball's circle crosses the axis (row `PF5959`, the ball's
//! centre nearer the axis than its radius) is a spindle torus's apple band, turned as the exact
//! revolution of its arc; a ball centred on the axis is left to the routed path. The round is
//! the ball's torus, recorded as the rolled blend between the two faces continued.
//!
//! **Used up** (row `PF14278`, scx#4985, beyond the pin, which cuts such a chamfer into the floor). A blend
//! that passes the far edge of both its faces, one a wall's foot and the other an outer edge, as on a rail no
//! wider than the blend: the foot is kept and the other face used up ([`foot_and_top`]). The chamfer's place
//! on that face, or the ball's, then lies past the face's far edge `T`, and the region is `P T X (cut) Q`,
//! `X` where the cut crosses the wall that goes down from `T`, so that nothing past that wall is cut. That
//! wall is a plane along the edge, or a plane square to the axis or a cylinder about it; beside any other the
//! blend rolls past as before.
//!
//! **Not taken here** (rolled past, as on main): a round of several edges, a law, offsets,
//! a NURBS face about an axis, a NURBS rim, an open circular edge other than above, an end vertex of more
//! than three edges. A lone round that passes a far edge and keeps none says so
//! ([`NotHonoured::EdgeRolledPast`], row `PF9623`) where both its faces are too narrow for a ball that keeps
//! one, and where a slanted or a curved edge of the face kept crosses the ball's contact line. An edge clear
//! of the line is no bar, straight or curved. Nor is a far edge shorter than the picked one, where it stops on
//! the flat sides that close the picked edge ([`between_sides`], row `PF9311`): the round ends on those sides, up
//! to where they meet (row `PF9770`). Where only such a shorter edge is in the way of the ball held on the
//! other far edge, that ball is kept and the shorter edge is said to be passed. But a lone round along a straight edge, wider than a face beside it that is a
//! net not proved a plane, up to a rim of that face as above, is refused under [`EdgeOverflow::KeepEdges`]
//! ([`RollWhy::FarEdge`], row `PF7881`): the ball that touches the rim is not built beside a
//! curved face, and the one rolled past is not what was asked. Beside a side that is one curve moved
//! along the edge, where the ball is proved short of the rim, off the face only by a hole or a slot in
//! it, the rim is not passed and nothing is refused for it. (Wider than a flat face beside a
//! curved one it rolls past, as the pin's does.) A
//! decided round whose region or Boolean does not finish is refused by name
//! ([`InsertError::KeptEdge`]); it is not rolled past instead (the pin's own choice of rolling
//! past after a failure lives in the application, which asks again with
//! [`EdgeOverflow::RollPast`]).

// `!(a <= b)` also passes a NaN, on purpose
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::op::{Cx, NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FaceSide, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, Line};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::{Blend, Section, Side, Size, Support};
use scx_surface::{Surface, pcurve_of};

use crate::balance::on_balance;
use crate::chain::{decide_sides, read};
use crate::crease::CreaseError;
use crate::on_edge::{EndCut, RolledPast, Sect, Swept, Topped, Touch, face_edges, faces_of};
use crate::own_plane::OwnPlane;
use crate::retried::Retried;
use crate::split_back::{Meter, in_blocks};
use crate::{
    Bend, BlendAsk, BlendOptions, Chamfer, EdgeOverflow, EdgeRoll, InsertError, MadeBlend,
    MadeCorner, MadeFace, Overflow, Plan, RollWhy, WallFoot,
};

mod open_ends;
mod sampled;

/// What [`keep`] answers: the body, its changes, the made faces and fills (none).
type Kept = (Brep, scx_brep::Changes, Vec<MadeFace>, Vec<MadeCorner>);

/// The sine of the angle two directions may make and still count as the same direction (the
/// pin's `fillet_outline::DIR_TOL`, ported as it is).
pub(crate) const DIR_TOL: f64 = 1.0e-9;

/// The tolerance a NURBS edge's curve is proved straight within (the pin's
/// `fillet_outline::CURVE_TOL`, its `is_line` tolerance).
const CURVE_TOL: f64 = 1.0e-8;

/// A leaned wall's radius at or below this reaches the axis (the pin's `EFF_ZERO`).
const EFF_ZERO: f64 = 1.0e-12;

/// A face's line in the section: the points `p` with `n . p = c` (`n` a unit vector).
#[derive(Debug, Clone, Copy)]
struct Line2 {
    n: Vec2,
    c: f64,
}

impl Line2 {
    fn signed(&self, p: Point2) -> f64 {
        self.n.dot(p.to_vec()) - self.c
    }

    fn foot(&self, p: Point2) -> Point2 {
        p - self.n * self.signed(p)
    }

    /// Where it meets `o`; `None` where they are parallel (the sine of their angle at most
    /// [`DIR_TOL`]).
    fn meet(&self, o: &Self) -> Option<Point2> {
        let det = self.n.cross(o.n);
        if det.is_nan() || det.abs() <= DIR_TOL {
            return None;
        }
        Some(Point2::new(
            (self.c * o.n.y - self.n.y * o.c) / det,
            (self.n.x * o.c - self.c * o.n.x) / det,
        ))
    }
}

/// A face of the round in the section: its line, the unit direction along it away from the
/// edge (toward the round's rail), and the nearest rim past the edge on it, with its distance
/// from the edge.
#[derive(Debug, Clone, Copy)]
struct SideAt {
    line: Line2,
    along: Vec2,
    rim: Option<(Point2, f64)>,
}

/// Whether the ball of `radius` about `centre` meets side `side`'s line inside the face,
/// between the edge `e` and the rim, other than at `touch` (the pin's `cuts_face`).
fn cuts_face(
    side: &SideAt,
    e: Point2,
    centre: Point2,
    radius: f64,
    touch: Point2,
    tol: f64,
) -> bool {
    let h = side.line.signed(centre);
    let w2 = radius * radius - h * h;
    if w2.is_nan() || w2 <= 0.0 {
        return false;
    }
    let w = w2.sqrt();
    let foot = side.line.foot(centre);
    let t = side.line.n.perp();
    let limit = side.rim.map_or(f64::INFINITY, |(_, s)| s);
    [foot + t * w, foot - t * w].into_iter().any(|p| {
        let s = (p - e).dot(side.along);
        p.distance(touch) > tol && s > tol && s < limit - tol
    })
}

/// The centre of the ball of `radius` tangent to `keep`'s line (on the side of `toward`) and
/// passing through `rim`, whose foot on `keep`'s line lies on the face (past the edge `e`, not
/// past its own rim) and which cuts neither face: of two, the one nearer `toward` (the pin's
/// `tangent_through_rim`).
fn tangent_through_rim(
    keep: &SideAt,
    leave: &SideAt,
    rim: Point2,
    e: Point2,
    toward: Point2,
    radius: f64,
    tol: f64,
) -> Option<Point2> {
    let side = if keep.line.signed(toward) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    let offset = Line2 {
        n: keep.line.n,
        c: keep.line.c + side * radius,
    };
    let foot = offset.foot(rim);
    let h = foot.distance(rim);
    let w2 = radius * radius - h * h;
    if w2.is_nan() || w2 < 0.0 {
        return None;
    }
    let w = w2.sqrt();
    let t = offset.n.perp();
    let mut best: Option<Point2> = None;
    for centre in [foot + t * w, foot - t * w] {
        let touch = keep.line.foot(centre);
        let s = (touch - e).dot(keep.along);
        let on_face = s > tol && keep.rim.is_none_or(|(_, limit)| s <= limit + tol);
        // (tangent to the kept face's line, it meets that line only at its foot)
        if !on_face || cuts_face(leave, e, centre, radius, rim, tol) {
            continue;
        }
        if best.is_none_or(|b| centre.distance(toward) < b.distance(toward)) {
            best = Some(centre);
        }
    }
    best
}

/// The ball the round ends on the outline with ([`decide`]): its centre in the section, and
/// for each side the rim it touches there (`None`: it stays tangent to that face).
#[derive(Debug, Clone, Copy)]
struct Outline {
    centre: Point2,
    touches: [Option<Point2>; 2],
}

/// Each face's side in the section ([`SideAt`]) and whether the ball's rail on it runs past its
/// nearest rim by more than `tol` ([`decide`]); with the edge's point. `None` where a rail does not leave the
/// edge.
fn sides_at(
    lines: [Line2; 2],
    c2: Point2,
    rims: [&[Point2]; 2],
    tol: f64,
) -> Option<(Point2, [SideAt; 2], [bool; 2])> {
    let [l0, l1] = lines;
    // the filleted edge: where the faces' lines meet
    let e = l0.meet(&l1)?;
    let mut sides = [None, None];
    let mut passed = [false, false];
    for (k, (line, face_rims)) in lines.into_iter().zip(rims).enumerate() {
        let rail = line.foot(c2);
        let reach = rail.distance(e);
        if reach.is_nan() || reach <= tol {
            return None;
        }
        let along = (rail - e) * (1.0 / reach);
        let mut rim: Option<(Point2, f64)> = None;
        for &p in face_rims {
            let s = (p - e).dot(along);
            if !(line.signed(p).abs() <= tol) || s.is_nan() || s <= tol {
                continue;
            }
            if rim.is_none_or(|(_, best)| s < best) {
                rim = Some((p, s));
            }
        }
        // the rail runs past the rim (row PF8630: however little the ball on the continued
        // face passes inside it)
        if let Some(x) = passed.get_mut(k) {
            *x = rim.is_some_and(|(_, s)| s < reach - tol);
        }
        if let Some(x) = sides.get_mut(k) {
            *x = Some(SideAt { line, along, rim });
        }
    }
    let [Some(s0), Some(s1)] = sides else {
        return None;
    };
    Some((e, [s0, s1], passed))
}

/// The ball of `radius` the round ends on the outline with, if it does (the pin's `decide`):
/// `lines` the faces' lines in the section, `c2` the centre of the ball on the faces'
/// continuations, `rims[i]` the rims of face `i` in the section.
///
/// A rim counts when the ball's rail on that face runs past it by more than `tol`. The ball then touches
/// that rim and stays tangent to the other face, if its foot there lies on that face (up to that face's own
/// nearest rim) and it cuts neither face. Otherwise (no rim passed, or no such ball, or two)
/// `None`.
fn decide(
    lines: [Line2; 2],
    c2: Point2,
    radius: f64,
    rims: [&[Point2]; 2],
    tol: f64,
) -> Option<Outline> {
    let (e, [s0, s1], [p0, p1]) = sides_at(lines, c2, rims, tol)?;
    if !p0 && !p1 {
        return None;
    }
    let mut found = Vec::with_capacity(2);
    for (keep, leave, leaving, first) in [(&s1, &s0, p0, true), (&s0, &s1, p1, false)] {
        let Some((rim, _)) = leave.rim.filter(|_| leaving) else {
            continue;
        };
        if let Some(centre) = tangent_through_rim(keep, leave, rim, e, c2, radius, tol) {
            found.push(Outline {
                centre,
                touches: if first {
                    [Some(rim), None]
                } else {
                    [None, Some(rim)]
                },
            });
        }
    }
    // (no such ball, where the kept face is too narrow as well, or two: the round rolls past)
    match found.as_slice() {
        [one] => Some(*one),
        _ => None,
    }
}

/// The first face a ball's rail runs past the rim of, and that rim in the section ([`sides_at`]).
fn first_passed(
    lines: [Line2; 2],
    c2: Point2,
    rims: [&[Point2]; 2],
    tol: f64,
) -> Option<(usize, Point2)> {
    let (_, sides, passed) = sides_at(lines, c2, rims, tol)?;
    let k = passed.iter().position(|p| *p)?;
    Some((k, sides.get(k)?.rim?.0))
}

/// The faces at vertex `v`, each once.
fn faces_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = body.vertex(v).map_or_else(Vec::new, |x| {
        x.edges().flat_map(|e| e.fins().map(|f| f.face)).collect()
    });
    out.sort_unstable();
    out.dedup();
    out
}

/// Edge `e`'s line and the span of its ends along it: an exact line, or a curve proved one
/// within [`CURVE_TOL`] ([`crate::flat::line_of`]).
pub(crate) fn line_edge(body: &Brep, e: EdgeId) -> Option<(Line, [Point3; 2])> {
    line_edge_within(body, e, CURVE_TOL)
}

/// [`line_edge`], with `each` asked before each pole of a spline is read ([`Curve::line_within_paid`]).
///
/// # Errors
///
/// `each`'s, at once.
pub(crate) fn line_edge_paid<E>(
    body: &Brep,
    e: EdgeId,
    each: impl FnMut() -> Result<(), E>,
) -> Result<Option<(Line, [Point3; 2])>, E> {
    let Some(ed) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(None);
    };
    let ends = [ed.start().point(), ed.end().point()];
    if let Curve::Line(l) = curve {
        return Ok(Some((*l, ends)));
    }
    let read = curve.line_within_paid(*interval, CURVE_TOL, each)?;
    Ok(read.and_then(|(o, du)| Some((Line::new(o, du).ok()?, ends))))
}

/// [`line_edge`] within `tol`: for the edges of a face that itself is read as its plane within it.
fn line_edge_within(body: &Brep, e: EdgeId, tol: f64) -> Option<(Line, [Point3; 2])> {
    let ed = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return None;
    };
    let ends = [ed.start().point(), ed.end().point()];
    if let Curve::Line(l) = curve {
        return Some((*l, ends));
    }
    let (o, du) = crate::flat::line_of(curve, *interval, tol)?;
    Some((Line::new(o, du).ok()?, ends))
}

/// The unit direction of `l`.
fn unit(l: &Line) -> Option<Vec3> {
    l.direction().normalized().map(|d| *d)
}

/// The round's section: straight (every plane square to the edge) or turned about the circle
/// edge's axis `(o, a)`.
#[derive(Debug, Clone, Copy)]
enum Spine {
    Straight { du: Vec3 },
    Turned { o: Point3, a: Vec3 },
}

/// The rims of `face` for a round of `e` read in the section `sect` (the pin's
/// `rims_of_face`): each other edge of the face where the body's outline turns away from the
/// material at an angle (a convex sharp edge, [`crate::plan::convex`]) and that runs the edge's
/// whole length: along a straight edge, a straight edge parallel to it whose span along it
/// covers the edge's; about a circle, a whole circle about the same axis. Such a line or circle
/// split into several edges of one character counts as one ([`joined_rim`]). Each is its edge, its point
/// in the section, and whether it runs as far as the picked edge: a straight one may stop short of it on the sides
/// that close the picked edge ([`between_sides`]).
///
/// # Errors
///
/// A spent budget or a stop of the convexity reading.
#[allow(clippy::too_many_arguments)]
fn rims_of_face(
    body: &Brep,
    e: EdgeId,
    ends: [Point3; 2],
    face: FaceId,
    spine: Spine,
    sect: &Sect,
    r: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(EdgeId, Point2, bool)>, InsertError> {
    let mut rims = Vec::new();
    for x in face_edges(body, face) {
        if x == e {
            continue;
        }
        let mut whole = true;
        let point = match spine {
            Spine::Straight { du } => {
                let Some((l, rim_ends)) = line_edge(body, x) else {
                    continue;
                };
                let Some(rd) = unit(&l) else {
                    continue;
                };
                if !(du.cross(rd).length() <= DIR_TOL) {
                    continue;
                }
                // its span along the edge covers the edge's
                let along = |p: Point3| (p - l.origin()).dot(du);
                let [a0, a1] = ends.map(along);
                let [r0, r1] = rim_ends.map(along);
                let covers = r0.min(r1) <= a0.min(a1) + tol && r0.max(r1) >= a0.max(a1) - tol;
                if !covers
                    && !joined_rim(body, (e, face), (x, spine), r, (ends, tol), budget, stop)?
                {
                    // one that stops short on the flat sides closing the edge (row PF9311) comes first: a
                    // ball held on the other far edge may still pass it. Else an outer one that ends on the
                    // end faces the edge does counts as whole (row PF9129)
                    if between_sides(body, (e, x), du, tol) {
                        whole = false;
                    } else if !(ends_alike(body, e, x, face)
                        && crate::plan::convex(body, x, r, budget, stop)
                            .map_err(InsertError::Plan)?)
                    {
                        continue;
                    }
                }
                sect.flat(l.origin())
            }
            Spine::Turned { o, a } => {
                let Some(xe) = body.edge(x) else {
                    continue;
                };
                let EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } = xe.shape()
                else {
                    continue;
                };
                // a whole circle about the same axis; about an open arc (row PF4981) an arc
                // about it whose turn covers the edge's, to the planes that ends at, does too
                let za: Vec3 = c.frame().z().into();
                let d = c.frame().origin() - o;
                let coaxial = za.cross(a).length() <= DIR_TOL && (d - a * d.dot(a)).length() <= tol;
                let whole = xe.start().id() == xe.end().id();
                let covers = || {
                    let EdgeShape::Curve { interval, .. } = xe.shape() else {
                        return false;
                    };
                    let rho = c.radius().mm();
                    let turn = turn_to_cover(body, e, (c.frame().origin(), a), rho);
                    turn.is_some_and(|(r0, at)| {
                        rho > tol && arc_covers(arc_about(o, a, r0, c, *interval), at, tol / rho)
                    })
                };
                if !coaxial
                    || !(whole
                        || covers()
                        || joined_rim(body, (e, face), (x, spine), r, (ends, tol), budget, stop)?)
                {
                    continue;
                }
                Point2::new(c.radius().mm(), d.dot(a))
            }
        };
        // where the face ends at an angle: the outline turns away (convex), or another face
        // stands up from it (concave: a boss's foot, a counterbore's, a step's, row PF7858)
        let sharp = matches!(
            crate::plan::character(body, x, r, budget, stop).map_err(InsertError::Plan)?,
            crate::plan::Character::Sharp(_)
        );
        if sharp {
            rims.push((x, point, whole));
        }
    }
    Ok(rims)
}

/// Whether the straight edges `e` and `x` of `face` end on the same other faces, one at each end: one
/// outline drawn in or out between them, as by the bites or slants the face ends at. The material ends
/// there too: each end face meets `face` at a convex corner (a window's jamb stands on its ceiling, and
/// the wall runs on past it).
fn ends_alike(body: &Brep, e: EdgeId, x: EdgeId, face: FaceId) -> bool {
    let (Some(from), Some(to)) = (end_faces(body, e, face), end_faces(body, x, face)) else {
        return false;
    };
    let ([a, b], [c, d]) = (&from, &to);
    let one = |at: &Vec<FaceId>| at.len() == 1;
    from.iter().chain(&to).all(one) && ((a, b) == (c, d) || (a, b) == (d, c))
}

/// Whether the straight edge `x` of `face` runs along all of `e`, at a slant: at each end of `e` it
/// reaches as far, `reaches`, or ends on the one face that ends `e` there ([`ends_alike`]), which is not
/// square to the edge.
fn runs_all_along(body: &Brep, (e, x): (EdgeId, EdgeId), face: FaceId, reaches: [bool; 2]) -> bool {
    let (Some(from), Some(to)) = (end_faces(body, e, face), end_faces(body, x, face)) else {
        return false;
    };
    (from.iter().zip(reaches)).all(|(at, far)| far || at.len() == 1 && to.contains(at))
}

/// The faces besides its own two that end the straight edge `y` of `face` at its start and its end, none
/// where one does not end `face` at a convex corner there ([`ends_alike`]).
fn end_faces(body: &Brep, y: EdgeId, face: FaceId) -> Option<[Vec<FaceId>; 2]> {
    let own = faces_of(body, y);
    body.edge(y).map(|y| {
        y.ends().map(|v| {
            let mut at = faces_at(body, v);
            at.retain(|g| *g != face && !own.contains(g));
            let ends_it = |g: &FaceId| {
                body.vertex(v).is_some_and(|x| {
                    x.edges().any(|c| {
                        let on = faces_of(body, c.id());
                        on.contains(&face)
                            && on.contains(g)
                            && crate::side_trim::convex(body, c.id(), v)
                    })
                })
            };
            if !at.iter().all(ends_it) {
                at.clear();
            }
            at
        })
    })
}

/// The flat face that closes the straight edge `e`, along the unit `du`, at each of its ends, start first: the one face
/// there besides `e`'s own two, a plane, or a net on the plane its corners span as [`setup`] ends a round on it.
/// `None` at an end with more faces or a curved one, and where the edge runs on smoothly, since a round
/// ends square to the edge there and not on the side.
fn closing_sides(body: &Brep, e: EdgeId, du: Vec3) -> [Option<FaceId>; 2] {
    let Some(ed) = body.edge(e) else {
        return [None, None];
    };
    let own = faces_of(body, e);
    let held = body.resolution().approx().mm();
    let chord = ed.end().point() - ed.start().point();
    let way = if chord.dot(du) < 0.0 { -du } else { du };
    [(ed.start(), way), (ed.end(), -way)].map(|(v, inward)| {
        let mut sides = faces_at(body, v.id())
            .into_iter()
            .filter(|f| !own.contains(f));
        let (Some(g), None) = (sides.next(), sides.next()) else {
            return None;
        };
        if crate::side_trim::runs_on(body, e, v.id()) {
            return None;
        }
        match body.face(g).map(scx_brep::Face::surface)? {
            Surface::Plane(_) => Some(g),
            Surface::Nurbs(_) => crate::own_plane::of_net(body, g, v.point(), None, inward, held)
                .filter(|own| matches!(own, OwnPlane::On { .. }))
                .map(|_| g),
            _ => None,
        }
    })
}

/// Whether the straight edge `x`, parallel to the straight edge `e` along the unit `du`, runs the whole way between
/// the sides `e` ends at: at each end it covers `e`'s, or it stops on the flat face that closes `e` there
/// ([`closing_sides`]), a side leaning in toward the other (a window narrowing inwards, row `PF9311`). The face
/// between the two is then as long as that side lets it be, and no part of it lies past `x`'s ends.
fn between_sides(body: &Brep, (e, x): (EdgeId, EdgeId), du: Vec3, tol: f64) -> bool {
    let (Some(of), Some(at)) = (body.edge(e), body.edge(x)) else {
        return false;
    };
    let station = |v: scx_brep::Vertex<'_>| v.point().to_vec().dot(du);
    let mid = f64::midpoint(station(of.start()), station(of.end()));
    let sides = closing_sides(body, e, du);
    [of.start(), of.end()]
        .into_iter()
        .zip(sides)
        .all(|(v, side)| {
            let out = (station(v) - mid).signum();
            // `x`'s end that way
            let w = if (station(at.end()) - station(at.start())) * out > 0.0 {
                at.end()
            } else {
                at.start()
            };
            (station(v) - station(w)) * out <= tol
                || side.is_some_and(|g| faces_at(body, w.id()).contains(&g))
        })
}

/// Whether edge `x` of `face` is a piece of one rim that, its pieces taken together, runs along the
/// whole of edge `e` (`ends` its two ends): they lie on one line parallel to `e`, or on one circle
/// about its axis, round it for a closed `e` and over its turn for an arc, follow one another without a gap, and all turn the
/// outline the same way. True for the first piece alone, so the rim counts once. A foot
/// that a post or an outer edge breaks off is not one (row `PF7858`): the blend is not fitted
/// to a part of its run.
///
/// # Errors
///
/// A spent budget or a stop of the convexity reading.
fn joined_rim(
    body: &Brep,
    (e, face): (EdgeId, FaceId),
    (x, spine): (EdgeId, Spine),
    r: f64,
    (ends, tol): ([Point3; 2], f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    // each piece on the rim of `x`, with the stretch of it that it covers
    let mut pieces: Vec<(EdgeId, [f64; 2])> = Vec::new();
    let run = match spine {
        Spine::Straight { du } => {
            let Some((l, _)) = line_edge(body, x) else {
                return Ok(false);
            };
            let along = |p: Point3| (p - l.origin()).dot(du);
            let off = |p: Point3| (p - l.origin() - du * along(p)).length() <= tol;
            for y in face_edges(body, face) {
                if let Some((_, at)) = line_edge(body, y)
                    && y != e
                    && at.iter().all(|p| off(*p))
                {
                    let [a, b] = at.map(along);
                    pieces.push((y, [a.min(b), a.max(b)]));
                }
            }
            let [a, b] = ends.map(along);
            [a.min(b), a.max(b)]
        }
        // pieces of one circle on one face meet end to end: they are the whole of it where
        // they turn all the way round
        Spine::Turned { o, a } => {
            let circle = |y: EdgeId| match body.edge(y).map(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    interval,
                }) => Some((*c, *interval)),
                _ => None,
            };
            let Some((c, _)) = circle(x) else {
                return Ok(false);
            };
            let rho = c.radius().mm();
            let own = |y: EdgeId| circle(y).filter(|(d, _)| y != e && one_circle(&c, d, tol));
            let open = open_turn(body, e, (o, a)).is_some();
            let turn = turn_to_cover(body, e, (c.frame().origin(), a), rho);
            if open && turn.is_none() {
                return Ok(false);
            }
            if let Some((r0, (es, ew))) = turn {
                for y in face_edges(body, face) {
                    if let Some((d, over)) = own(y) {
                        for at in along_turn((es, ew), arc_about(o, a, r0, &d, over)) {
                            pieces.push((y, at.map(|t| t * rho)));
                        }
                    }
                }
                [0.0, ew.abs() * rho]
            } else {
                let mut at = 0.0;
                for y in face_edges(body, face) {
                    if let Some((_, over)) = own(y) {
                        let from = at;
                        at += over.length() * rho;
                        pieces.push((y, [from, at]));
                    }
                }
                [0.0, core::f64::consts::TAU * rho]
            }
        }
    };
    // what of the line or circle lies past the run is no piece of this rim (nor is the second place of
    // an arc that counts once), and what is missing there no gap
    pieces.retain(|(_, [from, to])| *to > run[0] + tol && *from < run[1] - tol);
    if pieces.len() < 2 || pieces.first().is_none_or(|p| p.0 != x) {
        return Ok(false);
    }
    let of = crate::plan::character(body, x, r, budget, stop).map_err(InsertError::Plan)?;
    for (y, _) in &pieces {
        budget.charge(1)?;
        if crate::plan::character(body, *y, r, budget, stop).map_err(InsertError::Plan)? != of {
            return Ok(false);
        }
    }
    pieces.sort_by(|a, b| a.1[0].total_cmp(&b.1[0]));
    let mut upto = run[0];
    for (_, [from, to]) in pieces {
        if from > upto + tol {
            return Ok(false);
        }
        upto = upto.max(to);
    }
    Ok(upto >= run[1] - tol)
}

/// Whether `c` and `d` are one circle to `tol`, whichever way each turns: one axis direction, centre and
/// radius. How the pieces of a rim about an axis are told, by what they are and not by points tried.
pub(crate) fn one_circle(c: &scx_curve::Circle, d: &scx_curve::Circle, tol: f64) -> bool {
    let [z, w] = [c, d].map(|c| Vec3::from(c.frame().z()));
    z.cross(w).length() <= DIR_TOL
        && (d.radius().mm() - c.radius().mm()).abs() <= tol
        && (d.frame().origin() - c.frame().origin()).length() <= tol
}

/// Whether edge `x` of `body` is an arc of the circle `far` runs on ([`one_circle`]), or `far` itself.
fn piece_of(body: &Brep, x: EdgeId, far: EdgeId, tol: f64) -> bool {
    let circle = |y: EdgeId| match body.edge(y).map(scx_brep::Edge::shape) {
        Some(EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        }) => Some(*c),
        _ => None,
    };
    x == far
        || circle(x)
            .zip(circle(far))
            .is_some_and(|(c, d)| one_circle(&c, &d, tol))
}

/// Where an arc about the axis lies along the turn `(es, ew)`, both a start angle and a signed sweep
/// ([`arc_about`]): its two ends as angles from that start, the way that runs, in the one turn
/// before it and in the one after, since an arc over the start counts on both sides of it.
fn along_turn((es, ew): (f64, f64), (ys, yw): (f64, f64)) -> [[f64; 2]; 2] {
    let whole = core::f64::consts::TAU;
    let low = if yw * ew > 0.0 { ys } else { ys + yw };
    let low = (low - es) * ew.signum();
    let low = low - whole * (low / whole).floor();
    [low - whole, low].map(|from| [from, from + yw.abs()])
}

/// The turn of the open arc `e` about the axis `(o, a)`, with the unit radial of its start it is
/// counted from ([`arc_about`]); `None` for a whole circle or any other edge.
fn open_turn(body: &Brep, e: EdgeId, (o, a): (Point3, Vec3)) -> Option<(Vec3, (f64, f64))> {
    let ed = body.edge(e)?;
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval,
    } = ed.shape()
    else {
        return None;
    };
    if ed.start().id() == ed.end().id() {
        return None;
    }
    let d = ed.start().point() - o;
    let r0 = *(d - a * d.dot(a)).normalized()?;
    Some((r0, arc_about(o, a, r0, c, *interval)))
}

/// The turn of the open arc `e` about the axis `(o, a)` ([`open_turn`]), and how far past its start
/// and its end the circle of radius `rho` about `o` runs on to the faces `e` ends at ([`turns_past`]):
/// below zero where that circle ends short of it.
fn turn_and_past(
    body: &Brep,
    e: EdgeId,
    (o, a): (Point3, Vec3),
    rho: f64,
) -> Option<(Vec3, (f64, f64), [f64; 2])> {
    let (r0, (from, sweep)) = open_turn(body, e, (o, a))?;
    let ed = body.edge(e)?;
    let faces = faces_of(body, e);
    let (sense, side) = (sweep.signum(), a.cross(r0));
    let past = |v: scx_brep::Vertex<'_>, turn: f64, sense: f64| {
        let q = o + (r0 * scx_num::fmath::cos(turn) + side * scx_num::fmath::sin(turn)) * rho;
        let reach = (q - v.point()).length();
        turns_past(
            body,
            (v.id(), v.point()),
            &faces,
            &[q],
            ((o, a), sense),
            reach,
        )
        .into_iter()
        .fold(f64::NEG_INFINITY, f64::max)
    };
    let past = [
        past(ed.start(), from, -sense),
        past(ed.end(), from + sweep, sense),
    ];
    Some((r0, (from, sweep), past))
}

/// The turn a far edge on the circle of radius `rho` about `o` must cover to run along the whole of the
/// open arc `e` ([`open_turn`]): that of `e`, cut back where the plane `e` ends at meets that circle
/// sooner (a rim cut short of its axis turns further than the foot inside it, and both end on the
/// cut). `None` too where nothing of it is left.
fn turn_to_cover(
    body: &Brep,
    e: EdgeId,
    axis: (Point3, Vec3),
    rho: f64,
) -> Option<(Vec3, (f64, f64))> {
    let (r0, (from, sweep), past) = turn_and_past(body, e, axis, rho)?;
    let [before, after] = past.map(|x| x.min(0.0));
    let left = sweep.abs() + before + after;
    let sense = sweep.signum();
    (left > 0.0).then_some((r0, (from - before * sense, left * sense)))
}

/// A net's face proved off the plane its own corners span: beside a straight edge its normal is read on
/// the net itself ([`constant_beside`]).
struct Bent;

/// The unit normal away from the material of face `f` at a point `at` of its edge; of a net beside
/// a straight edge along `along`, that of the plane its own corners span, as the section reads it
/// ([`setup`]), or [`Bent`] where it is proved off that plane: a post's wall is on no plane, and the
/// one its corners span turns with its seam (row `PF11507`). `None` for any other net.
fn outward_beside(
    body: &Brep,
    f: FaceId,
    at: Point3,
    along: Option<Vec3>,
) -> Option<Result<Vec3, Bent>> {
    let face = body.face(f)?;
    if !matches!(face.surface(), Surface::Nurbs(_)) {
        return crate::cliff::outward_at(body, f, at).map(Ok);
    }
    let du = along?;
    let over = face.uv_box()?;
    let mid = Point2::new(over.x_interval().mid(), over.y_interval().mid());
    let natural = face
        .surface()
        .normal(mid, [scx_nurbs::Approach::Above; 2])?
        .as_vec();
    let toward = crate::chain::outward(body, f, natural)?;
    let held = body.resolution().approx().mm();
    crate::own_plane::of_net(body, f, at, Some(du), toward, held).map(|own| match own {
        OwnPlane::Off { .. } => Err(Bent),
        own => Ok(own.plane().1),
    })
}

/// The unit normal away from the material of the [`Bent`] net `f` beside its edge `e`, the same all
/// along the edge; `None` where it is not shown to be. Read by the edge's one use on the face, over
/// the edge's own parameters, whatever its speed along the line.
///
/// # Errors
///
/// A spent budget or a stop.
fn constant_beside(
    body: &Brep,
    f: FaceId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, InsertError> {
    let (Some(face), Some(edge)) = (body.face(f), body.edge(e)) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let mut m = Meter::new(budget, stop);
    let mut image = None;
    for lp in face.loops() {
        m.pay(1)?;
        for u in lp.uses() {
            m.pay(1)?;
            if u.edge().id() != e {
                continue;
            }
            // an edge used twice has the face on both its sides
            if image.replace(u).is_some() {
                return Ok(None);
            }
        }
    }
    let Some(UseGeom::Pcurve { curve: on, .. }) = image.map(scx_brep::Use::geom) else {
        return Ok(None);
    };
    let place = (
        curve.point(interval.mid()),
        crate::chain::accuracy(body, edge),
    );
    let n = constant_normal(face.surface(), (on, *interval), place, &mut m)?;
    Ok(n.and_then(|n| crate::chain::outward(body, f, n)))
}

/// The unit normal of the net `s` along its curve `on` over `interval`, where it is proved to hold
/// all along to [`DIR_TOL`]; `None` where it is not, or where the curve's middle is not the point
/// given, within the distance given with it. The curve is boxed block by block of its knots and the
/// normal read piece by piece of the net under that box, each paid before it is read. Past a closed net's
/// cut the box is taken home first, and there is none where it lies too many turns out to be read.
///
/// # Errors
///
/// A spent budget or a stop.
fn constant_normal(
    s: &Surface,
    (on, interval): (&Curve2, Extent1d),
    (at, within): (Point3, f64),
    m: &mut Meter<'_>,
) -> Result<Option<Vec3>, InsertError> {
    let Surface::Nurbs(net) = s else {
        return Ok(None);
    };
    let knots = match on {
        Curve2::Nurbs(c) => c.knots(),
        // drawn through a 3-D curve, on an analytic surface only
        Curve2::OnChart(_) => return Ok(None),
        _ => &[],
    };
    let uv = on.point(interval.mid());
    if !(s.point(uv).distance(at) <= within) {
        return Ok(None);
    }
    let Some(n) = s
        .normal(uv, [scx_nurbs::Approach::Above; 2])
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let mut over: Option<Point2<Ivl>> = None;
    in_blocks(knots, [interval.min(), interval.max()], m, |a, b| {
        let next = on.enclose_boxed_over(a, b);
        over = Some(over.map_or(next, |o| Point2::new(o.x.hull(next.x), o.y.hull(next.y))));
    })?;
    let Some(over) = over.filter(|o| o.x.is_finite() && o.y.is_finite()) else {
        return Ok(None);
    };
    // where the net reads the box: on its own knots, no more than once round
    let [us, vs] = [(ParamAxis::U, over.x), (ParamAxis::V, over.y)]
        .map(|(axis, r)| s.parts_read(axis, r.lo, r.hi).map(|own| (axis, own)));
    let (Some(us), Some(vs)) = (us, vs) else {
        return Ok(None);
    };
    let points = ((net.degree(ParamAxis::U) + 1) * (net.degree(ParamAxis::V) + 1)) as u64;
    for (u0, u1) in between_knots(net, &us) {
        for (v0, v1) in between_knots(net, &vs) {
            m.pay(points)?;
            let one = Extent2d::from_bounds(u0, v0, u1, v1)
                .and_then(|b| s.normal_cone_over(b))
                .is_some_and(|(axis, half)| {
                    let off = scx_num::fmath::atan2(axis.cross(n).length(), axis.dot(n));
                    off + half <= DIR_TOL
                });
            if !one {
                return Ok(None);
            }
        }
    }
    Ok(Some(n))
}

/// The ranges `own` along an axis of `net` cut at its knots, each piece found as it is asked for.
fn between_knots<'a>(
    net: &'a scx_nurbs_surface::NurbsSurface<3>,
    (axis, own): &'a (ParamAxis, Vec<(f64, f64)>),
) -> impl Iterator<Item = (f64, f64)> + 'a {
    let knots = net.knots(*axis);
    own.iter().flat_map(move |&(lo, hi)| {
        let mut from = Some(lo);
        core::iter::from_fn(move || {
            let at = from?;
            let next = knots.get(knots.partition_point(|&k| k <= at)).copied();
            let next = next.filter(|&k| k < hi);
            from = next;
            Some((at, next.unwrap_or(hi)))
        })
    })
}

/// The wedge of material at edge `e` between its two faces `faces`, an angle, read half way along
/// it; `None` where a face is not analytic there, or the faces meet smoothly or fold.
///
/// # Errors
///
/// A spent budget or a stop.
fn wedge(
    body: &Brep,
    e: EdgeId,
    faces: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let along = line_edge(body, e).and_then(|(l, _)| unit(&l));
    let Some(at) = middle(body, e) else {
        return Ok(None);
    };
    let mut normals = [Vec3::X; 2];
    for (slot, f) in normals.iter_mut().zip(faces) {
        let read = match outward_beside(body, f, at, along) {
            Some(Err(Bent)) => constant_beside(body, f, e, budget, stop)?,
            read => read.and_then(Result::ok),
        };
        let Some(n) = read else {
            return Ok(None);
        };
        *slot = n;
    }
    Ok(wedge_of(normals))
}

/// The point half way along `e`.
fn middle(body: &Brep, e: EdgeId) -> Option<Point3> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    Some(curve.point(interval.mid()))
}

/// [`wedge`] between planes.
fn wedge_of_planes(body: &Brep, e: EdgeId, faces: [FaceId; 2]) -> Option<f64> {
    let at = middle(body, e)?;
    let n = |f| crate::cliff::outward_at(body, f, at);
    wedge_of([n(faces[0])?, n(faces[1])?])
}

/// The wedge of material between two faces by their outward normals.
fn wedge_of([n0, n1]: [Vec3; 2]) -> Option<f64> {
    let turn = scx_num::fmath::atan2(n0.cross(n1).length(), n0.dot(n1));
    let wedge = core::f64::consts::PI - turn;
    (turn > DIR_TOL && wedge > DIR_TOL).then_some(wedge)
}

/// How far back from an edge of `wedge` between `faces` the blend `ask` reaches along each of
/// them, one of one size all along; `None` for a law or offsets. `into` are the unit
/// directions from the edge into the faces, in the section.
fn reaches(ask: &BlendAsk, wedge: f64, faces: [FaceId; 2], into: [Vec2; 2]) -> Option<[f64; 2]> {
    let half = 0.5 * wedge;
    let back = match (&ask.size, ask.section) {
        (crate::Size::Chamfer(c), Section::Chord) => setbacks(*c, faces, into)?,
        // a ball's foot stands `r / tan(wedge / 2)` back from the edge
        (crate::Size::Radius(r), _) => {
            [r.mm() * scx_num::fmath::cos(half) / scx_num::fmath::sin(half); 2]
        }
        (crate::Size::ChordWidth(w), _) => [0.5 * w.mm() / scx_num::fmath::sin(half); 2],
        _ => return None,
    };
    back.iter().all(|d| d.is_finite()).then_some(back)
}

/// A far edge that bounds a face beside a blended edge along the whole of it, nearer than the
/// blend reaches: a wall's foot (row `PF7858`) or an outer edge (rows `PF7858`, `PF9129`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct FarEdge {
    /// The foot, the first of its edges where it is split.
    pub(crate) edge: EdgeId,
    /// Whether no one section ends on it all along: it runs at a slant to the blended edge, or, beside
    /// an open arc, stands only along a part of it (a rib across the ring breaks it off).
    pub(crate) slanted: bool,
    /// Whether the outline turns away there (a plate's bottom): a chamfer keeps no such edge.
    pub(crate) outer: bool,
}

/// Whether point `p` lies on the foot `foot` of the blend of `e` ([`foot_beside`]), any of its pieces
/// where it is split: on its line or its circle, over the run of `e` on to the planes `e` ends at
/// there ([`runs_past`], [`turns_past`]). All of the circle where `e` is closed.
pub(crate) fn on_foot(body: &Brep, e: EdgeId, foot: EdgeId, p: Point3) -> bool {
    let tol = body.resolution().approx().mm();
    let Some(ed) = body.edge(e) else {
        return false;
    };
    let faces = faces_of(body, e);
    let ends = [ed.start(), ed.end()].map(|v| (v.id(), v.point()));
    if let Some(EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    }) = body.edge(foot).map(scx_brep::Edge::shape)
    {
        let (o, a, rho) = (
            c.frame().origin(),
            Vec3::from(c.frame().z()),
            c.radius().mm(),
        );
        let d = p - o;
        let up = d.dot(a);
        let out = (d.dot(d) - up * up).max(0.0).sqrt();
        if up.abs() > tol || (out - rho).abs() > tol {
            return false;
        }
        let Some((r0, (from, sweep), [before, after])) = turn_and_past(body, e, (o, a), rho) else {
            return true;
        };
        // counted the way `e` runs, from its start
        let (sense, side) = (sweep.signum(), a.cross(r0));
        let whole = core::f64::consts::TAU;
        let hair = tol / rho;
        let turn = (scx_num::fmath::atan2(d.dot(side), d.dot(r0)) - from) * sense + before + hair;
        let turn = turn - whole * (turn / whole).floor();
        return turn <= sweep.abs() + before + after + 2.0 * hair;
    }
    let (Some((l, _)), Some((m, _))) = (line_edge(body, foot), line_edge(body, e)) else {
        return false;
    };
    let (Some(dl), Some(dm)) = (unit(&l), unit(&m)) else {
        return false;
    };
    let foot_of = |p: Point3| l.origin() + dl * (p - l.origin()).dot(dl);
    if (p - foot_of(p)).length() > tol {
        return false;
    }
    let u = if (ends[1].1 - ends[0].1).dot(dm) > 0.0 {
        dm
    } else {
        -dm
    };
    // how far `p` stands past each end, less how far the foot runs on there
    let within = |end: (VertexId, Point3), out: Vec3| {
        let q = foot_of(end.1);
        let past = runs_past(body, end, &faces, &[q], out, (q - end.1).length())
            .into_iter()
            .fold(f64::NEG_INFINITY, f64::max);
        (p - end.1).dot(out) <= past + tol
    };
    within(ends[0], -u) && within(ends[1], u)
}

/// Whether the blend `ask` of `e` reaches a far edge beside it ([`foot_beside`]) or passes it: a foot,
/// or, for a round, an outer edge, which a chamfer never keeps. One it only comes to
/// counts: the blend takes the side whole there, in one piece or in several (row `PF9245`). Not where
/// a round is as wide as the flat end the rim goes round: it takes that to a point, which is built
/// from the rim's pieces and refused of a whole one (row `PF3263`).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn reaches_far_edge(
    body: &Brep,
    ask: &BlendAsk,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let round = ask.section == Section::Circle;
    let resting = !(round && as_wide_as_its_end(body, ask, e));
    let far = far_edge_beside(body, ask, (e, &[]), resting, budget, stop)?;
    Ok(far.is_some_and(|far| round || !far.outer))
}

/// Whether the arc or circle `e` goes round a flat disc, whole or with others, whose radius is the
/// round `ask`'s.
fn as_wide_as_its_end(body: &Brep, ask: &BlendAsk, e: EdgeId) -> bool {
    let Some(EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    }) = body.edge(e).map(scx_brep::Edge::shape)
    else {
        return false;
    };
    let tol = body.resolution().approx().mm();
    (c.radius().mm() - ask.size.scale().mm()).abs() <= 2.0 * tol
        && faces_of(body, e).into_iter().any(|f| {
            body.face(f).is_some_and(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && f.loops().count() == 1
                    && f.uses()
                        .all(|u| u.edge().id() == e || one_curve(body, u.edge().id(), e))
            })
        })
}

/// Whether the run of picks that ends with piece `e` at `v` and piece `f` at `w`, all on one line or
/// circle, ends as [`setup`] asks of one that keeps a far edge: one other face at each end, the same
/// one for an arc, whose own faces are a plane and a cylinder (nets only where they are read as
/// such, `promotes`).
pub(crate) fn ends_as_one_kept(body: &Brep, ends: [(EdgeId, VertexId); 2], promotes: bool) -> bool {
    let [(e, _), _] = ends;
    let arc = matches!(
        body.edge(e).map(scx_brep::Edge::shape),
        Some(EdgeShape::Curve {
            curve: Curve::Circle(_),
            ..
        })
    );
    let others = ends.map(|(x, v)| {
        let own = faces_of(body, x);
        let mut others = faces_at(body, v);
        others.retain(|f| !own.contains(f));
        others
    });
    let ([g], [h]) = (others[0].as_slice(), others[1].as_slice()) else {
        return false;
    };
    let read = faces_of(body, e).into_iter().all(|f| {
        promotes
            || matches!(
                body.face(f).map(scx_brep::Face::surface),
                Some(Surface::Plane(_) | Surface::Cylinder(_))
            )
    });
    !arc || g == h && read
}

/// The foot or outer edge the blend `ask` of `e` reaches past ([`far_edge_beside`]).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn foot_beside(
    body: &Brep,
    ask: &BlendAsk,
    e: (EdgeId, &[EdgeId]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FarEdge>, InsertError> {
    far_edge_beside(body, ask, e, false, budget, stop)
}

/// Whether the blend `ask` of `e` on the line `l` comes past an edge on the line `m`, side by side with it,
/// and not only up to it: told of parallel lines, `e` between planes, else `None`.
pub(crate) fn comes_past(
    body: &Brep,
    ask: &BlendAsk,
    (e, l): (EdgeId, &Line),
    m: &Line,
) -> Option<bool> {
    let faces = <[FaceId; 2]>::try_from(faces_of(body, e)).ok()?;
    let flat = |f: &FaceId| {
        matches!(
            body.face(*f).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        )
    };
    if !faces.iter().all(flat) {
        return None;
    }
    let (du, dm) = (unit(l)?, unit(m)?);
    if du.cross(dm).length() > DIR_TOL {
        return None;
    }
    let open = wedge_of_planes(body, e, faces)?;
    let into = [
        Vec2::new(1.0, 0.0),
        Vec2::new(scx_num::fmath::cos(open), scx_num::fmath::sin(open)),
    ];
    let back = reaches(ask, open, faces, into)?;
    let apart = (m.origin() - l.origin()).cross(du).length();
    Some(back[0].max(back[1]) - apart > body.resolution().approx().mm())
}

/// The far edge, a foot or an outer edge, the lone round `ask` of `e` reaches past; a round whose
/// radius varies is read at its largest.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn passed_by_round(
    body: &Brep,
    ask: &BlendAsk,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FarEdge>, InsertError> {
    let widest = match &ask.size {
        crate::Size::Law(_) => Some(BlendAsk {
            size: crate::Size::Radius(ask.size.scale()),
            ..ask.clone()
        }),
        _ => None,
    };
    foot_beside(body, widest.as_ref().unwrap_or(ask), (e, &[]), budget, stop)
}

/// The far edge the blend `ask` of `e` reaches past, a foot or an outer edge, and
/// one it comes to and does not pass where `resting`, where the edge is convex and straight between
/// planes, or an arc or a circle between a plane square to its axis and a cylinder about it. The
/// edges `picks` are none: one picked itself is not kept, and hides no foot past the other face.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: two faces' edges read per asked edge, by arithmetic on lines and circles; the convexity
// only of those nearer than the blend reaches
fn far_edge_beside(
    body: &Brep,
    ask: &BlendAsk,
    (e, picks): (EdgeId, &[EdgeId]),
    resting: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FarEdge>, InsertError> {
    let tol = body.resolution().approx().mm();
    let faces = faces_of(body, e);
    let ([f0, f1], Some(ed)) = (faces.as_slice(), body.edge(e)) else {
        return Ok(None);
    };
    let (faces, ends) = ([*f0, *f1], [ed.start().point(), ed.end().point()]);
    let EdgeShape::Curve { curve, .. } = ed.shape() else {
        return Ok(None);
    };
    budget.charge(1)?;
    // a net about an axis is read at the edge alone. No blend keeps its far edge as a net
    // ([`setup`]); one that rests on its foot was built on the plane and cylinder its faces are
    // proved to be ([`crate::flat`], row PF8422)
    let mut round_nets = None;
    let wedge = match wedge(body, e, faces, budget, stop)? {
        Some(wedge) => wedge,
        None if matches!(curve, Curve::Circle(_)) => {
            let mid = match body.edge(e).map(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve { interval, .. }) => interval.mid(),
                _ => return Ok(None),
            };
            let rd = match read(body, e, mid, budget, stop) {
                Ok(rd) => rd,
                Err(crate::TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Ok(None),
            };
            let [a, b] = rd.faces;
            let (Some(n0), Some(n1)) = (
                crate::chain::outward(body, a, rd.n[0]),
                crate::chain::outward(body, b, rd.n[1]),
            ) else {
                return Ok(None);
            };
            round_nets = Some([(a, n0), (b, n1)]);
            let turn = scx_num::fmath::atan2(n0.cross(n1).length(), n0.dot(n1));
            if !(turn > DIR_TOL && turn < core::f64::consts::PI - DIR_TOL) {
                return Ok(None);
            }
            core::f64::consts::PI - turn
        }
        None => return Ok(None),
    };
    let (c, size) = (
        [scx_num::fmath::cos(wedge), scx_num::fmath::sin(wedge)],
        ask.size.scale().mm(),
    );
    let into = [Vec2::new(1.0, 0.0), Vec2::new(c[0], c[1])];
    let Some(back) = reaches(ask, wedge, faces, into) else {
        return Ok(None);
    };
    let spine = match curve {
        Curve::Circle(c) => Spine::Turned {
            o: c.frame().origin(),
            a: c.frame().z().into(),
        },
        _ => match line_edge(body, e).and_then(|(l, _)| unit(&l)) {
            Some(du) => Spine::Straight { du },
            None => return Ok(None),
        },
    };
    let reach = {
        let far = ends
            .iter()
            .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
            .fold(0.0, f64::max);
        scx_num::tol::zone_reach_3d(body.resolution().zone(), far).mm()
    };
    let mut beyond = None;
    let mut partly = Vec::new();
    for (f, d) in faces.into_iter().zip(back) {
        // (one it comes to within the zone, where that is asked)
        let d = if resting { d + 2.0 * tol + reach } else { d };
        let flat = match (spine, body.face(f).map(scx_brep::Face::surface)) {
            // (a net beside a straight edge as its corners' plane; [`decided`] holds it to that)
            (_, Some(Surface::Plane(_))) | (Spine::Straight { .. }, Some(Surface::Nurbs(_))) => {
                true
            }
            (Spine::Turned { .. }, Some(Surface::Cylinder(_))) => false,
            (Spine::Turned { a, .. }, Some(Surface::Nurbs(_))) => {
                let normal = round_nets.and_then(|on| on.into_iter().find(|(g, _)| *g == f));
                match normal.map(|(_, n)| n.dot(a).abs()) {
                    Some(up) if up >= 1.0 - DIR_TOL => true,
                    Some(up) if up <= DIR_TOL => false,
                    _ => continue,
                }
            }
            _ => continue,
        };
        // (arithmetic on lines and circles: a unit for each sixteen)
        let around = face_edges(body, f);
        budget.charge(around.len() as u64 / 16)?;
        for x in around {
            if x == e || picks.contains(&x) {
                continue;
            }
            // how far in it stands at least
            let near_by;
            // whether it reaches as far as the pick's start and its end, of a straight one
            let mut reaches = [true; 2];
            let found = match spine {
                Spine::Straight { du } => {
                    let Some((m, at)) = line_edge(body, x) else {
                        continue;
                    };
                    let Some(dm) = unit(&m) else {
                        continue;
                    };
                    // how far in it stands at each end of the edge, and whether it spans it
                    let slope = dm.dot(du);
                    if !(slope.abs() > DIR_TOL) {
                        continue;
                    }
                    let across = |p: Point3| {
                        let q = m.origin() + dm * ((p - m.origin()).dot(du) / slope);
                        (q - p).length()
                    };
                    let near = across(ends[0]).min(across(ends[1]));
                    near_by = near;
                    let slanted = du.cross(dm).length() > DIR_TOL;
                    let along = |p: Point3| (p - ends[0]).dot(du);
                    let [a, b] = at.map(along);
                    let length = along(ends[1]);
                    let below = a.min(b) <= length.min(0.0) + tol;
                    let above = a.max(b) >= length.max(0.0) - tol;
                    reaches = if length < 0.0 {
                        [above, below]
                    } else {
                        [below, above]
                    };
                    let spans = below && above;
                    (near > tol && near < d - tol).then_some((slanted, spans))
                }
                Spine::Turned { o, a } => {
                    let Some(EdgeShape::Curve {
                        curve: Curve::Circle(k),
                        interval: over,
                    }) = body.edge(x).map(scx_brep::Edge::shape)
                    else {
                        continue;
                    };
                    let Curve::Circle(own) = curve else {
                        continue;
                    };
                    let (za, off): (Vec3, Vec3) = (k.frame().z().into(), k.frame().origin() - o);
                    let up = off.dot(a);
                    // how far beside the axis its centre stands: a circle all in the band but not
                    // about the axis is at another distance at each place, as a slanted line
                    let beside = (off - a * up).length();
                    let eccentric = beside > tol;
                    if za.cross(a).length() > DIR_TOL || eccentric && !flat {
                        continue;
                    }
                    let near = if flat {
                        let apart = (k.radius().mm() - own.radius().mm()).abs();
                        if eccentric && !(apart + beside < d - tol) {
                            continue;
                        }
                        apart - beside
                    } else {
                        up.abs()
                    };
                    near_by = near;
                    // (a circle in one piece spans every arc about its axis)
                    let whole = body.edge(x).is_some_and(|x| x.start().id() == x.end().id());
                    // and an arc about it one it covers, as the outline reads it ([`rims_of_face`])
                    let rho = k.radius().mm();
                    let turn = || turn_to_cover(body, e, (k.frame().origin(), a), rho);
                    if !(near > tol && near < d - tol) {
                        None
                    } else if whole || eccentric || !(rho > tol) {
                        Some((eccentric, whole))
                    } else if let Some((r0, run)) = turn() {
                        let arc = arc_about(o, a, r0, k, *over);
                        let hair = tol / rho;
                        let on = |[from, to]: [f64; 2]| to > hair && from < run.1.abs() - hair;
                        if along_turn(run, arc).into_iter().any(on) {
                            partly.push(x);
                        }
                        Some((false, arc_covers(arc, run, hair)))
                    } else {
                        Some((false, false))
                    }
                }
            };
            let Some((slanted, spans)) = found else {
                continue;
            };
            // (an outer edge that ends on the pick's own end faces is passed all along too: row PF9129)
            let alike = !spans
                && matches!(spine, Spine::Straight { .. })
                && if slanted {
                    runs_all_along(body, (e, x), f, reaches)
                } else {
                    ends_alike(body, e, x, f)
                };
            if !(spans
                || alike
                || !slanted
                    && joined_rim(body, (e, f), (x, spine), size, (ends, tol), budget, stop)?)
            {
                continue;
            }
            let sharp = |x: EdgeId, bend: Bend, budget: &mut Budget| {
                crate::plan::character(body, x, size, budget, stop)
                    .map(|c| c == crate::plan::Character::Sharp(bend))
                    .map_err(InsertError::Plan)
            };
            if !sharp(e, Bend::Convex, budget)? {
                return Ok(None);
            }
            let found = |outer: bool| FarEdge {
                edge: x,
                slanted,
                outer,
            };
            if !alike && sharp(x, Bend::Concave, budget)? {
                return Ok(Some(found(false)));
            }
            // an outer edge past one face gives way to a foot past the other; a rail within the zone
            // of one rests on it and does not pass it
            let rests = d - near_by <= reach;
            // (one along the pick is the one a ball can rest on: it comes before one at a slant)
            let first = beyond.is_none_or(|b: FarEdge| b.slanted && !slanted);
            if first && !rests && sharp(x, Bend::Convex, budget)? {
                beyond = Some(found(true));
            }
        }
    }
    // a foot along a part of an open arc is passed there, and said to be: the first that is one, a
    // pocket's lip or a smooth joint beside it is not
    if !partly.is_empty() {
        let mut sharp = |x: EdgeId, bend: Bend| {
            crate::plan::character(body, x, size, budget, stop)
                .map(|c| c == crate::plan::Character::Sharp(bend))
                .map_err(InsertError::Plan)
        };
        if sharp(e, Bend::Convex)? {
            for x in partly {
                if sharp(x, Bend::Concave)? {
                    return Ok(Some(FarEdge {
                        edge: x,
                        slanted: true,
                        outer: false,
                    }));
                }
            }
        }
    }
    Ok(beyond)
}

/// The asked edges whose blends pass a foot ([`foot_beside`]) and did not keep it: rolled past,
/// which is said ([`NotHonoured::EdgeRolledPast`]) where [`EdgeOverflow::KeepEdges`] is asked.
/// Whether a pick kept its foot is what its own build decided ([`keep`]), not what still stands on the
/// foot's curve after: a piece of a longer foot, or another arc of its circle, stands whichever
/// way the pick went. A chamfer never keeps an outer far edge, a round does where its ball rests on it
/// (rows `PF9129`, `PF9256`), and no blend keeps a slanted foot.
/// Edges picked themselves are not kept, and under [`WallFoot::CutUnder`], a pick, no foot is.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: [`foot_beside`] per asked edge; what was kept is read only where one is found
pub(crate) fn feet_passed(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    made: &[MadeFace],
    warned: &[Warning],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, InsertError> {
    let mut passed = Vec::new();
    if opts.edge_overflow != EdgeOverflow::KeepEdges {
        return Ok(passed);
    }
    let picks: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let asked = |x: EdgeId| picks.contains(&x);
    for ask in asks {
        for &e in &ask.edges {
            let Some(foot) = foot_beside(body, ask, (e, &picks), budget, stop)? else {
                continue;
            };
            if !foot.outer && opts.wall_foot == WallFoot::CutUnder {
                continue;
            }
            // the pick itself, or the one edge it was joined into: with others not asked, or with
            // another pick that names the blend of both, this one having none of its own (two
            // pieces parted by an opening, row PF8894)
            let alone = made.iter().any(|m| m.edge == e);
            // or the larger round of a flat corner's two picks, in the smaller one's place (row PF13149)
            let corner = warned.iter().find_map(|w| match (w.entity, w.kind) {
                (
                    Entity::Edge(x),
                    WarningKind::PickNotHonoured {
                        why: NotHonoured::CornerAtLarger { by, .. },
                    },
                ) if x == e => Some(by),
                _ => None,
            });
            let own = |x: EdgeId| {
                x == e || corner == Some(x) || !(asked(x) && alone) && one_curve(body, x, e)
            };
            // a round names the edge its ball rests on, a chamfer the edge its distance stops at
            let rests = made.iter().any(|m| {
                own(m.edge)
                    && matches!(&m.blend, MadeBlend::OnEdge(on)
                        if on.rim == foot.edge
                            || runs_on(body, &on.rim_curve, [0.0, 1.0, 2.0], foot.edge))
            });
            let stops = warned.iter().any(|w| {
                matches!((w.entity, w.kind), (
                    Entity::Edge(x),
                    WarningKind::PickNotHonoured {
                        why: NotHonoured::DistanceStopsAtEdge { edge },
                    },
                ) if own(x) && (edge == foot.edge || one_curve(body, edge, foot.edge)))
            });
            if foot.slanted || !(rests || stops) {
                passed.push(e);
            }
        }
    }
    Ok(passed)
}

/// Whether the edges `x` and `y` of `body` run on one line or one circle.
pub(crate) fn one_curve(body: &Brep, x: EdgeId, y: EdgeId) -> bool {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(x).map(scx_brep::Edge::shape) else {
        return false;
    };
    let third = (interval.max() - interval.min()) / 3.0;
    runs_on(
        body,
        curve,
        [0.0, 1.0, 2.0].map(|k| interval.min() + k * third),
        y,
    )
}

/// Whether the points of `curve` at three parameters `at` stand on the line or the circle of edge `y`.
fn runs_on(body: &Brep, curve: &Curve, at: [f64; 3], y: EdgeId) -> bool {
    let tol = body.resolution().approx().mm();
    let on = at.map(|t| curve.point(t));
    if let Some(EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    }) = body.edge(y).map(scx_brep::Edge::shape)
    {
        let a = Vec3::from(c.frame().z());
        return on.iter().all(|&p| {
            let d = p - c.frame().origin();
            let up = d.dot(a);
            up.abs() <= tol && ((d - a * up).length() - c.radius().mm()).abs() <= tol
        });
    }
    let Some((l, _)) = line_edge(body, y) else {
        return false;
    };
    unit(&l).is_some_and(|d| {
        on.iter()
            .all(|&p| (p - l.origin()).cross(d).length() <= tol)
    })
}

/// A pick that would keep its foot alone ([`decided`]), and how far its blend reaches from the edge.
#[derive(Debug, Clone, Copy)]
pub(crate) struct KeptPick {
    pub(crate) edge: EdgeId,
    /// The face it does not pass.
    face: FaceId,
    /// How far from the edge the blend ends there, and on the other face, at the foot.
    back: [f64; 2],
}

impl KeptPick {
    fn of(t: &Touch) -> Self {
        Self {
            edge: t.edge,
            face: t.kept,
            back: [t.f, t.q].map(|x| x.distance(t.p)),
        }
    }
}

/// How many pieces a whole turn is read in ([`Taking::read`]).
const TURN_PIECES: f64 = 48.0;

/// A convex solid by its corners, with the directions of its edges and the normals of its sides.
struct Hull {
    points: Vec<Point3>,
    lines: Vec<Vec3>,
    normals: Vec<Vec3>,
}

impl Hull {
    /// The box from `lo` to `hi`.
    fn of_box(lo: Point3, hi: Point3) -> Self {
        let at = [
            lo,
            Point3::new(hi.x, lo.y, lo.z),
            Point3::new(hi.x, hi.y, lo.z),
            Point3::new(lo.x, hi.y, lo.z),
        ];
        Self::prism(&at, Vec3::Z, &[[0.0, hi.z - lo.z]; 4])
    }

    /// The section `at` moved along the unit `u`, each of its points from the first to the second
    /// of its places in `run`.
    fn prism(at: &[Point3], u: Vec3, run: &[[f64; 2]]) -> Self {
        let end = |k: usize| -> Vec<Point3> {
            let on = |(p, r): (&Point3, &[f64; 2])| *p + u * if k == 0 { r[0] } else { r[1] };
            at.iter().zip(run).map(on).collect()
        };
        let pairs = |p: &[Point3]| -> Vec<Vec3> {
            let after = |k: usize| p.iter().skip(k + 1);
            p.iter()
                .enumerate()
                .flat_map(|(k, a)| after(k).map(move |b| *b - *a))
                .collect()
        };
        let (from, to) = (end(0), end(1));
        let mut normals: Vec<Vec3> = pairs(at).into_iter().map(|d| u.cross(d)).collect();
        let mut lines = vec![u];
        for cap in [&from, &to] {
            let sides = pairs(cap);
            if let [a, b, ..] = sides[..] {
                normals.push(a.cross(b));
            }
            lines.extend(sides);
        }
        normals.push(u);
        Self {
            points: from.into_iter().chain(to).collect(),
            lines,
            normals,
        }
    }

    /// How far apart the two are along the direction that parts them best: below zero where they
    /// overlap, zero where they touch, and never more than their distance.
    fn apart(&self, other: &Self) -> f64 {
        let along = |n: Vec3| {
            let span = |h: &Self| {
                h.points
                    .iter()
                    .map(|p| (*p - Point3::ORIGIN).dot(n))
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
                        [lo.min(x), hi.max(x)]
                    })
            };
            let ([a0, a1], [b0, b1]) = (span(self), span(other));
            (b0 - a1).max(a0 - b1)
        };
        let across = |a: &Vec3| other.lines.iter().map(|b| a.cross(*b)).collect::<Vec<_>>();
        [Vec3::X, Vec3::Y, Vec3::Z]
            .into_iter()
            .chain(self.normals.iter().copied())
            .chain(other.normals.iter().copied())
            .chain(self.lines.iter().flat_map(across))
            .filter_map(|n| n.normalized().map(|n| along(*n)))
            .fold(f64::NEG_INFINITY, f64::max)
    }
}

/// About an axis: its origin and direction, the section's points by radius and height, and the turn
/// ([`arc_about`]) from the unit radial with them, `None` for all the way round.
struct Turning {
    axis: (Point3, Vec3),
    section: Vec<Point2>,
    turn: Option<(Vec3, (f64, f64))>,
}

/// An estimate of the material a pick may take or add, for planning alone ([`with_room`]): convex
/// pieces, and for one about an axis its section too. They hold all of it between faces straight
/// across the edge where it ends at planes; past an end at a curved face, and beside faces curved
/// across the edge ([`Taking::around`]), how far it goes is guessed from the size.
struct Taking {
    pieces: Vec<Hull>,
    turning: Option<Turning>,
}

impl Taking {
    /// The blend of `e` that reaches `back` along each of its two `faces`, between the edge and where
    /// it touches them, to the planes the edge ends at; `None` where a face is not straight across
    /// the edge. With `foot` only the line it ends on, on the second face.
    fn read(
        body: &Brep,
        e: EdgeId,
        (faces, back): ([FaceId; 2], [f64; 2]),
        foot: bool,
        convex: bool,
    ) -> Option<Self> {
        let ed = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = ed.shape() else {
            return None;
        };
        let ends = [
            (ed.start().id(), ed.start().point()),
            (ed.end().id(), ed.end().point()),
        ];
        let straight = line_edge(body, e).and_then(|(l, _)| unit(&l));
        let ruled = faces.iter().all(|f| {
            matches!(
                (straight, body.face(*f).map(scx_brep::Face::surface)),
                (_, Some(Surface::Plane(_)))
                    | (Some(_), Some(Surface::Nurbs(_)))
                    | (None, Some(Surface::Cylinder(_) | Surface::Cone(_)))
            )
        });
        if !ruled {
            return None;
        }
        // the section at the point `p`, square to the unit `t`
        let section = |p: Point3, t: Vec3| -> Option<Vec<Point3>> {
            // (beside a net on no plane the section is not one all along: read as beside a wall
            // curved across the edge)
            let n0 = outward_beside(body, faces[0], p, straight)?.ok()?;
            let n1 = outward_beside(body, faces[1], p, straight)?.ok()?;
            let into = |n: Vec3, other: Vec3| {
                let d = *n.cross(t).normalized()?;
                Some(if (d.dot(other) < 0.0) == convex {
                    d
                } else {
                    -d
                })
            };
            let (c0, c1) = (p + into(n0, n1)? * back[0], p + into(n1, n0)? * back[1]);
            Some(if foot { vec![c1] } else { vec![p, c0, c1] })
        };
        let onward = |k: usize, at: &[Point3], out: Vec3| {
            let (v, p) = if k == 0 { ends[0] } else { ends[1] };
            runs_past(body, (v, p), &faces, at, out, back[0].max(back[1]))
        };
        if let Some(du) = straight {
            let [a, b] = ends.map(|(_, p)| p);
            let u = if (b - a).dot(du) > 0.0 { du } else { -du };
            let at = section(a, u)?;
            let there: Vec<Point3> = at.iter().map(|p| *p + (b - a)).collect();
            let length = (b - a).dot(u);
            let run: Vec<[f64; 2]> = onward(0, &at, -u)
                .into_iter()
                .zip(onward(1, &there, u))
                .map(|(from, to)| [-from, length + to])
                .collect();
            return Some(Self {
                pieces: vec![Hull::prism(&at, u, &run)],
                turning: None,
            });
        }
        let Curve::Circle(c) = curve else {
            return None;
        };
        let (o, a) = (c.frame().origin(), Vec3::from(c.frame().z()));
        // the turn, on past an open arc's two ends to the planes there
        let (mut from, mut sweep) = (interval.min(), interval.length());
        if let Some((_, (_, way))) = open_turn(body, e, (o, a)) {
            let past = |(v, p): (VertexId, Point3), sense: f64| -> Option<f64> {
                let at = section(p, a.cross(*(p - o).normalized()?))?;
                let reach = back[0].max(back[1]);
                let past = turns_past(body, (v, p), &faces, &at, ((o, a), sense), reach);
                Some(past.into_iter().fold(0.0, f64::max))
            };
            let before = past(ends[0], -way.signum())?;
            sweep = (before + sweep + past(ends[1], way.signum())?).min(core::f64::consts::TAU);
            from -= before;
        }
        let count = (sweep / (core::f64::consts::TAU / TURN_PIECES))
            .ceil()
            .max(1.0);
        let half = 0.5 * sweep / count;
        let mut pieces = Vec::new();
        let mut flat = Vec::new();
        let mut k = 0.0;
        while k < count {
            let p = curve.point(from + (2.0 * k + 1.0) * half);
            let radial = *(p - o).normalized()?;
            let t = {
                let t = a.cross(radial);
                let on = curve.point(from + (2.0 * k + 2.0) * half) - p;
                if on.dot(t) > 0.0 { t } else { -t }
            };
            let at = section(p, t)?;
            let out = |q: &Point3| (*q - o).dot(radial);
            if flat.is_empty() {
                flat = at
                    .iter()
                    .map(|q| Point2::new(out(q), (*q - o).dot(a)))
                    .collect();
            }
            // the arc of each point lies between it and its chord
            let within = |q: &Point3| *q - radial * (out(q) * (1.0 - scx_num::fmath::cos(half)));
            let all: Vec<Point3> = at.iter().copied().chain(at.iter().map(within)).collect();
            let wide = at.iter().map(|q| out(q).abs()).fold(0.0, f64::max)
                * scx_num::fmath::sin(half)
                / scx_num::fmath::cos(half);
            let run = vec![[-wide, wide]; all.len()];
            pieces.push(Hull::prism(&all, t, &run));
            k += 1.0;
        }
        Some(Self {
            pieces,
            turning: Some(Turning {
                axis: (o, a),
                section: flat,
                turn: open_turn(body, e, (o, a)),
            }),
        })
    }

    /// All within `reach` of the box of `e`.
    fn around(body: &Brep, e: EdgeId, reach: f64) -> Option<Self> {
        let b = body.edge(e)?.bounding_box()?;
        let out = Vec3::new(reach, reach, reach);
        Some(Self {
            pieces: vec![Hull::of_box(b.min() - out, b.max() + out)],
            turning: None,
        })
    }

    /// How far apart the two are, as [`Hull::apart`]. Two about one axis whose turns share an angle
    /// are as far apart as their sections.
    fn apart(&self, other: &Self) -> f64 {
        if let (Some(x), Some(y)) = (&self.turning, &other.turning)
            && let Some(apart) = x.apart(y)
        {
            return apart;
        }
        let from = |a: &Hull| {
            other
                .pieces
                .iter()
                .map(|b| a.apart(b))
                .fold(f64::INFINITY, f64::min)
        };
        self.pieces.iter().map(from).fold(f64::INFINITY, f64::min)
    }
}

impl Turning {
    /// How far apart the sections of the two are where they turn about one axis and share an angle.
    fn apart(&self, other: &Self) -> Option<f64> {
        let ((o, a), (p, b)) = (self.axis, other.axis);
        if a.cross(b).length() > DIR_TOL || (p - o).cross(a).length() > CURVE_TOL {
            return None;
        }
        if let (Some((r0, (s, w))), Some((r1, (x, v)))) = (self.turn, other.turn) {
            let tau = core::f64::consts::TAU;
            // the other's start and sweep from this one's radial, about this one's axis
            let sign = a.dot(b).signum();
            let x = scx_num::fmath::atan2(r1.dot(a.cross(r0)), r1.dot(r0)) + sign * x;
            let v = sign * v;
            let (s, w) = (s.min(s + w), w.abs());
            let (x, v) = (x.min(x + v), v.abs());
            let after = |d: f64| d - tau * (d / tau).floor();
            if after(x - s) >= w && after(s - x) >= v {
                return None;
            }
        }
        let flat = |t: &Self, up: f64, turned: f64| {
            let at: Vec<Point3> = t
                .section
                .iter()
                .map(|q| Point3::new(q.x, 0.0, up + turned * q.y))
                .collect();
            Hull::prism(&at, Vec3::Y, &vec![[0.0, 1.0]; at.len()])
        };
        let (x, y) = (
            flat(self, 0.0, 1.0),
            flat(other, (p - o).dot(a), a.dot(b).signum()),
        );
        Some(x.apart(&y))
    }
}

/// How far the blend between `faces` that ends at the vertex `v`, at `p`, runs on past it along the
/// unit `out`, for each point of its section `at` there: to the plane it ends at, short of the
/// vertex where that leans back; to the farthest of several, and on by `reach`, a guess, at a curved
/// one.
fn runs_past(
    body: &Brep,
    (v, p): (VertexId, Point3),
    faces: &[FaceId],
    at: &[Point3],
    out: Vec3,
    reach: f64,
) -> Vec<f64> {
    let to = |q: Point3, n: Vec3| (n.dot(out).abs() > DIR_TOL).then(|| (p - q).dot(n) / out.dot(n));
    past_end(body, (v, p), faces, at, &to, &|_| reach)
}

/// As [`runs_past`] for a blend about the axis `(o, a)`, right-handed about it with `sense` above
/// zero: the angle each point of the section turns on by, along its own circle.
fn turns_past(
    body: &Brep,
    (v, p): (VertexId, Point3),
    faces: &[FaceId],
    at: &[Point3],
    ((o, a), sense): ((Point3, Vec3), f64),
    reach: f64,
) -> Vec<f64> {
    let to = |q: Point3, n: Vec3| turn_to_plane(q, ((o, a), sense), (p, n));
    let guess = |q: Point3| {
        let rho = (q - o).cross(a).length();
        (reach / rho).min(core::f64::consts::PI)
    };
    past_end(body, (v, p), faces, at, &to, &guess)
}

/// The angle `q` turns about the axis `(o, a)` the way of `sense`, or back where that is nearer
/// (below zero), to the plane through `p` square to `n`; half a turn, more than it can need, where
/// its circle does not reach the plane. `None` for a plane square to the axis, or `q` on the axis.
fn turn_to_plane(
    q: Point3,
    ((o, a), sense): ((Point3, Vec3), f64),
    (p, n): (Point3, Vec3),
) -> Option<f64> {
    use core::f64::consts::{PI, TAU};
    let d = q - o;
    let out = d - a * d.dot(a);
    let ahead = a.cross(out) * sense.signum();
    let (x, y) = (n.dot(out), n.dot(ahead));
    let far = (x * x + y * y).sqrt();
    if !(far > DIR_TOL * out.length()) {
        return None;
    }
    let cos = n.dot(p - (q - out)) / far;
    if cos.abs() > 1.0 {
        return Some(PI);
    }
    let (mid, half) = (scx_num::fmath::atan2(y, x), scx_num::fmath::acos(cos));
    let near = |t: f64| t - TAU * (t / TAU).round();
    let [s, t] = [near(mid - half), near(mid + half)];
    Some(if s.abs() < t.abs() { s } else { t })
}

/// For each point of `at` the farthest that `to` says it is from the planes at the vertex `v`, at
/// `p`, but for `faces`, by their normals, or `curved` for a face that is none; zero where nothing
/// ends it.
fn past_end(
    body: &Brep,
    (v, p): (VertexId, Point3),
    faces: &[FaceId],
    at: &[Point3],
    to: &dyn Fn(Point3, Vec3) -> Option<f64>,
    curved: &dyn Fn(Point3) -> f64,
) -> Vec<f64> {
    let mut past: Vec<Option<f64>> = vec![None; at.len()];
    for f in faces_at(body, v) {
        if faces.contains(&f) {
            continue;
        }
        let plane = matches!(
            body.face(f).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        );
        let normal = crate::cliff::outward_at(body, f, p).filter(|_| plane);
        for (x, q) in past.iter_mut().zip(at) {
            let far = match normal {
                Some(n) => to(*q, n),
                None if plane => None,
                None => Some(curved(*q)),
            };
            if let Some(far) = far {
                *x = Some(x.map_or(far, |x| x.max(far)));
            }
        }
    }
    past.into_iter().map(|x| x.unwrap_or(0.0)).collect()
}

/// Whether each of `kept`, the picks that would keep a wall's foot alone, has room for it beside every
/// other pick of `asks`: read on `body` before anything is cut (`insert::feet_in_turns`). A pick
/// stands in the way of a kept foot where what the two take overlaps ([`Taking`]), or where it
/// reaches the foot: there it would run out over the kept blend. Nothing else does, however near on
/// one face. The kept reach as far as was decided, any other pick as far as asked.
///
/// A planning estimate, not a proof that the cuts are independent: it picks the route, and each turn
/// is then built and checked on the body it is given. Where how far a pick reaches cannot be read
/// at all (no wedge at its edge), the answer is no: the request goes as a whole, its feet rolled past
/// and said.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: each pick's solid once, then each kept one with each pick, by arithmetic on their corners
pub(crate) fn with_room(
    body: &Brep,
    kept: &[KeptPick],
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    if kept.is_empty() {
        return Ok(true);
    }
    let tol = body.resolution().approx().mm();
    // each pick's own solid, and as it is held against a foot: a hair short, since a blend that ends on
    // the foot, or keeps it from the other side, does not run over it
    let short = |back: [f64; 2]| back.map(|d| d - 2.0 * tol);
    let mut asked: Vec<(EdgeId, Option<[Taking; 2]>)> = Vec::new();
    for ask in asks {
        for &e in &ask.edges {
            let bend = crate::plan::character(body, e, ask.size.scale().mm(), budget, stop)
                .map_err(InsertError::Plan)?;
            let open = match faces_of(body, e).as_slice() {
                &[f0, f1] => wedge(body, e, [f0, f1], budget, stop)?.map(|w| ([f0, f1], w)),
                _ => None,
            };
            let read = || {
                let crate::plan::Character::Sharp(bend) = bend else {
                    return None;
                };
                let ([f0, f1], wedge) = open?;
                let into = [
                    Vec2::new(1.0, 0.0),
                    Vec2::new(scx_num::fmath::cos(wedge), scx_num::fmath::sin(wedge)),
                ];
                let back = reaches(ask, wedge, [f0, f1], into)?;
                let own =
                    |back| Taking::read(body, e, ([f0, f1], back), false, bend == Bend::Convex);
                Some([own(back)?, own(short(back))?])
            };
            // a size that varies, offsets, or a side curved across the edge: a box twice as wide as
            // the blend is between flat sides at that wedge (a ball on a curved side touches it
            // farther along than on a flat one)
            let wide = || {
                let ([f0, f1], wedge) = open?;
                let scale = ask.size.scale().mm();
                let (c, s) = (scx_num::fmath::cos(wedge), scx_num::fmath::sin(wedge));
                let back = match &ask.size {
                    crate::Size::Law(_) => scale / scx_num::fmath::sin(0.5 * wedge),
                    crate::Size::Chamfer(Chamfer::Offsets { .. }) => 2.0 * scale / s,
                    _ => {
                        let into = [Vec2::new(1.0, 0.0), Vec2::new(c, s)];
                        let [a, b] = reaches(ask, wedge, [f0, f1], into)?;
                        a.max(b)
                    }
                };
                let own = || Taking::around(body, e, 2.0 * back.max(scale));
                Some([own()?, own()?])
            };
            asked.push((e, read().or_else(wide)));
        }
    }
    // each kept pick's own solid and its foot
    let own = |k: &KeptPick, back: [f64; 2], foot: bool| {
        let other = faces_of(body, k.edge).into_iter().find(|f| *f != k.face)?;
        Taking::read(body, k.edge, ([k.face, other], back), foot, true)
    };
    let both = |k: &KeptPick| Some([own(k, k.back, false)?, own(k, short(k.back), false)?]);
    let mut held: Vec<(EdgeId, [Taking; 2], Taking)> = Vec::new();
    for k in kept {
        let Some((solids, foot)) = both(k).zip(own(k, k.back, true)) else {
            return Ok(false);
        };
        held.push((k.edge, solids, foot));
    }
    for (e, [solid, _], foot) in &held {
        for (x, as_asked) in asked.iter().filter(|(x, _)| x != e) {
            budget.charge(1)?;
            let as_kept = held.iter().find(|(o, _, _)| o == x).map(|(_, s, _)| s);
            let clear = as_kept.or(as_asked.as_ref()).is_some_and(|[other, short]| {
                solid.apart(other) >= -0.1 * tol && foot.apart(short) > tol
            });
            if !clear {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether the line through `contact` along the unit `dir` stays on the planar `face` over the
/// span `[lo, hi]` of the straight edge along it (the pin's `contact_on_face`): no other edge of
/// the face crosses that stretch at a slant inside its ends (an edge that meets it only at an
/// end, or that crosses it square, a notch's or an opening's side, does not count). A slanted edge crossing the
/// stretch (the face narrowing across the round, as a wedge's top does) gives [`Beside::Crossed`]. A
/// curved edge is told by [`curved_beside`] (the pin takes no face with one, row `PF9623`). Of several edges
/// that are not clear one that crosses tells, whatever their order: no ball is kept over the whole edge then,
/// a boss in the band or not. A
/// line past the whole of the face passes ([`stretch_in_face`], [`rests_on`]). An edge the face shares with a flat side that
/// closes `e` (`closing`, [`closing_edges`]) does not count either: the round ends on that side (row `PF9311`).
/// So does one along an edge of the
/// face where `ends_there` allows it: a chamfer that uses its kept side up exactly.
#[allow(clippy::too_many_arguments)]
fn contact_on_face(
    body: &Brep,
    face: FaceId,
    (e, r): (EdgeId, f64),
    (contact, dir): (Point3, Vec3),
    [lo, hi]: [f64; 2],
    (ends_there, closing): (bool, &BTreeSet<EdgeId>),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Beside, InsertError> {
    // from the line back to the picked edge, square to it
    let Some(back) = body.edge(e).map(|x| {
        let back = x.start().point() - contact;
        back - dir * back.dot(dir)
    }) else {
        return Ok(Beside::Left);
    };
    let along = |p: Point3| (p - contact).dot(dir);
    let across = |v: Vec3| v - dir * v.dot(dir);
    let mut found = Beside::Clear;
    for x in face_edges(body, face) {
        if x == e {
            continue;
        }
        stop.check()?;
        budget.charge(curve_size(body, x))?;
        let Some((l, [p, q])) = line_edge_within(body, x, tol) else {
            // (a curved edge: row PF9623)
            match curved_beside(
                body,
                (x, r),
                (contact, dir),
                (back, [lo, hi]),
                tol,
                budget,
                stop,
            )? {
                Beside::Crossed => return Ok(Beside::Crossed),
                Beside::Left => found = Beside::Left,
                Beside::Clear => {}
            }
            continue;
        };
        // an edge square to the line only cuts the round where the face does: the round is
        // trimmed there by the faces beyond it, as at its ends
        if unit(&l).is_some_and(|u| u.dot(dir).abs() <= DIR_TOL) {
            continue;
        }
        // nor does one on a side that closes the edge: the round ends on that side's plane
        if closing.contains(&x) {
            continue;
        }
        let (wp, wq) = (across(p - contact), across(q - contact));
        let (sp, sq) = (wp.length(), wq.length());
        let meets = if sp <= tol && sq <= tol {
            // along the line: it overlaps the stretch where its span does
            let (u, v) = (along(p), along(q));
            !ends_there && u.max(v) > lo + tol && u.min(v) < hi - tol
        } else if wp.dot(wq) <= 0.0 || sp <= tol || sq <= tol {
            // the crossing's parameter along the edge, then along the line
            let denom = sp + sq;
            let f = if denom > 0.0 { sp / denom } else { 0.0 };
            let t = along(p) + (along(q) - along(p)) * f;
            t > lo + tol && t < hi - tol
        } else {
            false
        };
        if meets {
            return Ok(Beside::Crossed);
        }
    }
    Ok(found)
}

/// How the edges of the kept face stand to the contact line of a round kept along a straight edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Beside {
    /// None crosses it inside its ends.
    Clear,
    /// A straight edge crosses it at a slant, or a curved one is not shown clear of it.
    Crossed,
    /// A curved edge that does not turn away from the material (a boss's foot) stands in the band between
    /// it and the picked edge: not this round's to keep.
    Left,
}

/// How deep [`within_strip`] halves a curve.
const STRIP_HALVINGS: u32 = 24;

/// How many pieces of a curve [`within_strip`] reads before it leaves it untold. Halving down to one place
/// takes about two a level.
const STRIP_PIECES: u32 = 512;

/// How the curved edge `x` of the kept face stands to the contact line through `contact` along the unit
/// `dir` over `[lo, hi]`, `back` from it to the picked edge (row `PF9623`): clear of the line, and where
/// the outline does not turn away from the material there, clear of the whole band.
#[allow(clippy::too_many_arguments)]
fn curved_beside(
    body: &Brep,
    (x, r): (EdgeId, f64),
    line: (Point3, Vec3),
    (back, span): (Vec3, [f64; 2]),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Beside, InsertError> {
    let width = back.length();
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(x).map(scx_brep::Edge::shape) else {
        return Ok(Beside::Crossed);
    };
    if width.is_nan() || width <= tol {
        return Ok(Beside::Crossed);
    }
    let across = back * (1.0 / width);
    let over = [interval.min(), interval.max()];
    if within_strip(
        curve,
        over,
        (line, across),
        (span, [0.0, 0.0]),
        tol,
        budget,
        stop,
    )? {
        return Ok(Beside::Crossed);
    }
    if within_strip(
        curve,
        over,
        (line, across),
        (span, [0.0, width]),
        tol,
        budget,
        stop,
    )? && !crate::plan::convex(body, x, r, budget, stop).map_err(InsertError::Plan)?
    {
        return Ok(Beside::Left);
    }
    Ok(Beside::Clear)
}

/// Whether some of `curve` over `[a, b]` is not shown to keep off the strip `lo` to `hi` along the unit
/// `dir` from `at`, less `tol` at each end, and `near` to `far` along the unit `across`, with `tol` more on
/// each side. By enclosures, halved where one does not tell; a piece still not told is on it, and so is a
/// curve not told in [`STRIP_PIECES`] of them.
///
/// # Errors
///
/// A spent budget or a stop: each piece read is charged and polled.
fn within_strip(
    curve: &Curve,
    over: [f64; 2],
    ((at, dir), across): ((Point3, Vec3), Vec3),
    ([lo, hi], [near, far]): ([f64; 2], [f64; 2]),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let mut read = 0;
    let mut todo = vec![(over, STRIP_HALVINGS)];
    while let Some(([a, b], halvings)) = todo.pop() {
        if read >= STRIP_PIECES {
            return Ok(true);
        }
        stop.check()?;
        budget.charge(1)?;
        read += 1;
        let x = curve.enclose_over(a, b);
        let (u, v) = (along(x, at, dir), along(x, at, across));
        if u.hi <= lo + tol || u.lo >= hi - tol || v.hi < near - tol || v.lo > far + tol {
            continue;
        }
        let m = 0.5 * (a + b);
        if halvings == 0 || !(a < m && m < b) {
            return Ok(true);
        }
        // a point of it well inside tells at once
        let p = curve.point(m) - at;
        let (pu, pv) = (p.dot(dir), p.dot(across));
        if pu > lo + 2.0 * tol && pu < hi - 2.0 * tol && pv >= near && pv <= far {
            return Ok(true);
        }
        todo.push(([m, b], halvings - 1));
        todo.push(([a, m], halvings - 1));
    }
    Ok(false)
}

/// Whether every edge of `face` is a line within `tol`.
fn outline_straight(body: &Brep, face: FaceId, tol: f64) -> bool {
    face_edges(body, face)
        .into_iter()
        .all(|x| line_edge_within(body, x, tol).is_some())
}

/// Whether the line through `contact` along the unit `dir` meets, on `face`, a straight edge that leaves the picked
/// edge's end `at` and that `face` shares with `side`; or that edge ends short of the line on the `other` side
/// closing the picked edge (row `PF9770`: a window whose sides meet over a triangle). The two sides then bound
/// the round up to where they meet, and nothing of it is left past that.
fn runs_to(
    body: &Brep,
    (face, side, other): (FaceId, FaceId, Option<FaceId>),
    (contact, dir): (Point3, Vec3),
    at: Point3,
    tol: f64,
) -> bool {
    let across = |p: Point3| {
        let v = p - contact;
        v - dir * v.dot(dir)
    };
    let meets = |p: Point3, x: EdgeId| {
        (body.edge(x).into_iter().flat_map(scx_brep::Edge::ends))
            .filter(|w| body.vertex(*w).is_some_and(|w| w.point() == p))
            .any(|w| other.is_some_and(|g| faces_at(body, w).contains(&g)))
    };
    face_edges(body, face).into_iter().any(|x| {
        faces_of(body, x).contains(&side)
            && line_edge(body, x).is_some_and(|(_, [p, q])| {
                let near = |p: Point3| p.distance(at) <= tol;
                let end = if near(p) { q } else { p };
                let far = across(end);
                (near(p) || near(q))
                    && (far.length() <= tol || far.dot(across(at)) < 0.0 || meets(end, x))
            })
    })
}

/// How much finer than the body's zone a net is asked to lie on its plane to go on in another side's
/// ([`Boundary::goes_on`]): two that are held at half the zone each would leave nothing for the rest.
const FINE: f64 = 0.0625;

/// The plane a flat face lies on, kept with a point of it: a corner of the body, or another plane's point, need not
/// lie on it, and [`Flat::off`] says how far off it stands.
#[derive(Debug, Clone, Copy)]
struct Flat {
    /// A point of the plane, and enclosed its unit normal.
    at: Point3,
    normal: Vec3<Ivl>,
    /// How far the face may stand off the plane.
    stray: f64,
}

/// `x`, or `None` where it is not finite: a number that says nothing decides nothing.
fn finite(x: Ivl) -> Option<Ivl> {
    x.is_finite().then_some(x)
}

/// The length of `v`, enclosed.
fn length_over(v: Vec3<Ivl>) -> Option<Ivl> {
    finite((v.x.square() + v.y.square() + v.z.square()).sqrt())
}

impl Flat {
    /// The plane through `at` square to `n`, which need not be a unit; `None` where `n` has no direction.
    fn new(at: Point3, n: Vec3<Ivl>, stray: f64) -> Option<Self> {
        let length = length_over(n)?;
        let normal = n.map(|c| c / length);
        length.is_positive().then_some(Self { at, normal, stray })
    }

    /// The face `f`: a plane as its points are evaluated, or a net proved flat to [`FINE`] of `tol` about the plane
    /// through its corner `corner`, the normal to `toward`'s side. `None` for any other.
    ///
    /// # Errors
    ///
    /// A spent budget: a net's points are charged.
    fn of(
        body: &Brep,
        f: FaceId,
        (corner, toward): (Point3, Vec3),
        tol: f64,
        budget: &mut Budget,
    ) -> Result<Option<Self>, InsertError> {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        Ok(match face.surface() {
            Surface::Plane(p) => {
                // (its points are the origin and so much of the frame's x and y, to which the stored z is square but
                // for its rounding)
                let [x, y] = [p.frame().x(), p.frame().y()].map(|d| (*d).map(Ivl::from));
                Self::new(p.frame().origin(), x.cross(y), 0.0)
            }
            Surface::Nurbs(net) => {
                let read = net.points().points().len() + face.uses().count();
                budget.charge(u64::try_from(read).unwrap_or(u64::MAX))?;
                let stray = FINE * tol;
                match crate::own_plane::of_net(body, f, corner, None, toward, stray) {
                    Some(OwnPlane::On { at, normal }) => {
                        Self::new(at, normal.map(Ivl::from), stray)
                    }
                    _ => None,
                }
            }
            _ => None,
        })
    }

    /// The most the face may stand from `x`, across its plane. `None` where that is no finite number.
    fn off(&self, x: Point3<Ivl>) -> Option<Ivl> {
        let from = x - self.at.map(Ivl::from);
        let off = finite(from.dot(self.normal))?;
        finite(Ivl::from(off.mag()) + Ivl::from(self.stray))
    }
}

/// How many numbers reading `x`'s curve for a line takes: a net curve's poles, else one.
fn curve_size(body: &Brep, x: EdgeId) -> u64 {
    match body.edge(x).map(scx_brep::Edge::shape) {
        Some(EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        }) => u64::try_from(n.points().len()).unwrap_or(u64::MAX),
        _ => 1,
    }
}

/// Points, enclosed, that `curve` over `over` lies between (in the hull of), from the numbers it is stored as: a line's
/// two ends, or a net curve's poles where every weight is above 0. `None` for another kind, and for a net curve read past
/// its knots, where its end piece goes on out of its poles' hull.
///
/// # Errors
///
/// A spent budget or a stop: each point is charged and polled.
fn hull_points(
    curve: &Curve,
    over: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Point3<Ivl>>>, InsertError> {
    let mut found = Vec::new();
    let mut add = |x: Point3<Ivl>| {
        stop.check()?;
        budget.charge(1)?;
        found.push(x);
        Ok::<_, InsertError>(())
    };
    match curve {
        Curve::Line(l) => {
            for t in [over.min(), over.max()] {
                add(l.point_over(Ivl::from(t)))?;
            }
        }
        Curve::Nurbs(n) => {
            let knots = n.domain();
            if !(knots.min() <= over.min() && over.max() <= knots.max()) {
                return Ok(None);
            }
            let pole = |h: &[f64; 3], w: f64| {
                let [x, y, z] = h.map(|c| Ivl::from(c) / Ivl::from(w));
                Point3::new(x, y, z)
            };
            if let (Some(h), Some(w)) = (n.weighted_points(), n.weights()) {
                for (h, w) in h.iter().zip(w) {
                    // (at a weight not above 0 the poles hold nothing)
                    if w.is_nan() || *w <= 0.0 {
                        return Ok(None);
                    }
                    add(pole(h, *w))?;
                }
            } else {
                for p in n.points() {
                    let [x, y, z] = p.map(Ivl::from);
                    add(Point3::new(x, y, z))?;
                }
            }
        }
        _ => return Ok(None),
    }
    Ok(Some(found))
}

/// Points that the edge `x` lies between: its curve's ([`hull_points`]) and its two vertices, which the curve need not
/// reach. `None` for an edge whose curve has none.
///
/// # Errors
///
/// A spent budget or a stop.
fn edge_points(
    body: &Brep,
    x: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Point3<Ivl>>>, InsertError> {
    let Some(edge) = body.edge(x) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let mut points = hull_points(curve, *interval, budget, stop)?;
    if let Some(points) = &mut points {
        points.extend([edge.start(), edge.end()].map(|v| v.point().map(Ivl::from)));
    }
    Ok(points)
}

/// How many points are measured between two looks at the stop.
const BATCH: usize = 256;

/// Where a blend may be, against a side that closes its edge and the kept face.
#[derive(Debug, Clone, Copy)]
struct Room {
    /// A point of the picked edge, and how far from it the blend may be.
    at: Point3<Ivl>,
    around: Ivl,
    /// How far off the kept face's plane it may be.
    deep: Ivl,
}

/// A side that closes the picked edge, the kept face, and the room of the blend: what an edge of that face that goes
/// on from the side's own is measured against.
#[derive(Debug, Clone, Copy)]
struct Boundary {
    side: Flat,
    top: Flat,
    room: Room,
}

impl Boundary {
    /// The `side` and the kept face `top` with the room of a blend that stays within `reach` of the picked edge, which
    /// lies between `edge` and runs along `dir`. Where the side leans out the blend runs on past the edge's end,
    /// until it has come across the side: by the side's distance from its sections over the sine between side and edge.
    /// `None` where a number is not finite.
    ///
    /// # Errors
    ///
    /// A stop.
    fn new(
        [side, top]: [Flat; 2],
        edge: &[Point3<Ivl>],
        (dir, reach): (Vec3, f64),
        tol: f64,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let Some(&at) = edge.first() else {
            return Ok(None);
        };
        // (`reach` comes rounded by far less than the 2^-20 of it added, and the edge is straight within `CURVE_TOL`)
        let reach = Ivl::from(reach) * Ivl::from(1.0 + 1.0 / f64::from(1_u32 << 20))
            + Ivl::from(2.0 * CURVE_TOL);
        let (mut long, mut high, mut near) = (0.0_f64, 0.0_f64, f64::INFINITY);
        for batch in edge.chunks(BATCH) {
            stop.check()?;
            for p in batch {
                let read = || Some([length_over(*p - at)?, top.off(*p)?, side.off(*p)?]);
                let Some([l, h, n]) = read() else {
                    return Ok(None);
                };
                (long, high, near) = (long.max(l.hi), high.max(h.hi), near.min(n.hi));
            }
        }
        let dir = dir.map(Ivl::from);
        let mag = |x: Ivl| Some(Ivl::from(finite(x)?.mag()));
        let room = || {
            let steep = Ivl::from(finite(side.normal.dot(dir))?.mig());
            let past = finite((reach + Ivl::from(near) + Ivl::from(tol)) / steep)?;
            let around = finite(reach + Ivl::from(long) + past)?;
            let deep = finite(reach + Ivl::from(high) + mag(top.normal.dot(dir))? * past)?;
            Some(Room { at, around, deep })
        };
        Ok(room().map(|room| Self { side, top, room }))
    }

    /// Whether an edge that lies between the points `edge` ([`edge_points`]), on the flat face `beyond`, goes on in this
    /// side within `tol`: all of it along the line where the side's plane meets the kept face's, and the face beyond
    /// wherever the blend may be. Whatever may add up is added, and on doubt it doesn't.
    ///
    /// Let `n`, `t` and `m` be the unit normals of side, kept face and face beyond, `x` a point of the edge, `S`, `H` and
    /// `B` its distances from the three, and `q` any point of the face beyond in the blend's room. The way from `x` to
    /// `q` has three parts square to each other. Along `m` it is `B`. Along `m x t` it is no longer than from `x` to
    /// `q`. Along the third, down the face beyond, it changes the height by its length times `|m x t|`; the height
    /// changes by no more than `deep + H`, of which the part along `m` makes up `B |m.t|`; so that part is no longer
    /// than `(deep + H + B |m.t|) / |m x t|`. Each part takes `q` off the side by its length times its slope to `n`, which
    /// is at most 1, `|n.(m x t)| / |m x t|` and `|n x m|`. Measured level with the kept face that is `1 / |n x t|` as
    /// far; and on that face, `x` is off the line by `S` and `|n.t| H` over the same. No other way is left from `x` to `q`.
    ///
    /// Every sum here is convex in `x`, so it is largest at one of `edge`. All that is rounded is enclosed.
    ///
    /// # Errors
    ///
    /// A stop: polled every [`BATCH`] points. They are paid for where they are read.
    fn goes_on(
        &self,
        edge: &[Point3<Ivl>],
        beyond: &Flat,
        tol: f64,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let [side, top, next] = [self.side.normal, self.top.normal, beyond.normal];
        let mag = |x: Ivl| Some(Ivl::from(finite(x)?.mag()));
        let slopes = || {
            let (lean, level) = (length_over(next.cross(top))?, next.cross(top));
            Some([
                length_over(side.cross(top))?,
                mag(side.dot(top))?,
                lean,
                mag(next.dot(top))?,
                length_over(next.cross(side))?,
                mag(finite(side.dot(level))? / lean)?,
            ])
        };
        let Some([sin, cos, lean, dip, turn, veer]) = slopes() else {
            return Ok(false);
        };
        let off = |x: Point3<Ivl>| {
            let [s, h, b] = [self.side.off(x)?, self.top.off(x)?, beyond.off(x)?];
            let down = finite((self.room.deep + h + b * dip) / lean)?;
            let along = finite(self.room.around + length_over(x - self.room.at)?)?;
            finite((s + b + turn * down + veer * along + cos * h) / sin)
        };
        for batch in edge.chunks(BATCH) {
            stop.check()?;
            if !batch.iter().all(|x| off(*x).is_some_and(|o| o.hi <= tol)) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// The edges of `face`, sorted, that close the picked edge `e` along `dir`: those on a side of `closing`
/// ([`closing_sides`]), and those that go on from one of them, corner to corner, in the same side drawn as another face
/// ([`Boundary::goes_on`]). A side drawn in pieces ends a round as one does; one that runs on after a gap is another.
/// `up` is the face's unit normal and `reach` how far from `e` the blend goes.
///
/// Each piece is measured against the closing side itself, never the piece before it nor the corner they share, so no
/// errors add up.
///
/// # Errors
///
/// A spent budget or a stop: each edge read is charged and polled, each point of its curve too ([`hull_points`]), and
/// each edge tried again at a corner. A point's charge pays for the three times it is gone over at most.
fn closing_edges(
    body: &Brep,
    (face, e): (FaceId, EdgeId),
    (dir, up, reach): (Vec3, Vec3, f64),
    closing: &[Option<FaceId>; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    let mut found = BTreeSet::new();
    if closing.iter().all(Option::is_none) {
        return Ok(found);
    }
    // the face's edges by their corners
    let mut at_corner: Vec<(VertexId, EdgeId)> = Vec::new();
    let mut on: Vec<(EdgeId, FaceId)> = Vec::new();
    for x in face_edges(body, face) {
        stop.check()?;
        budget.charge(1)?;
        at_corner.extend(
            body.edge(x)
                .into_iter()
                .flat_map(scx_brep::Edge::ends)
                .map(|v| (v, x)),
        );
        let beyond = faces_of(body, x);
        on.extend(
            (closing.iter().flatten())
                .filter(|g| beyond.contains(g))
                .map(|g| (x, *g)),
        );
    }
    at_corner.sort_unstable();
    found.extend(on.iter().map(|(x, _)| *x));
    // what each closing side makes with the face, read once, where something is first measured against it
    let mut sides: Vec<(FaceId, Option<Boundary>)> = Vec::new();
    for &(y, g) in &on {
        for from in body.edge(y).into_iter().flat_map(scx_brep::Edge::ends) {
            // out of the side at this corner, and on from piece to piece
            let mut corner = from;
            while let Some(joint) = body.vertex(corner).map(scx_brep::Vertex::point) {
                let mut next = None;
                let first = at_corner.partition_point(|(v, _)| *v < corner);
                let here = at_corner.get(first..).unwrap_or(&[]);
                for &(_, x) in here.iter().take_while(|(v, _)| *v == corner) {
                    stop.check()?;
                    budget.charge(1)?;
                    if found.contains(&x) {
                        continue;
                    }
                    let Some(edge) = edge_points(body, x, budget, stop)? else {
                        continue;
                    };
                    let known = sides.iter().find(|(known, _)| *known == g);
                    let side =
                        if let Some((_, side)) = known {
                            *side
                        } else {
                            let flats = Flat::of(body, g, (joint, dir), tol, budget)?
                                .zip(Flat::of(body, face, (joint, up), tol, budget)?);
                            let picked = edge_points(body, e, budget, stop)?;
                            let side = if let (Some((side, top)), Some(picked)) = (flats, picked) {
                                Boundary::new([side, top], &picked, (dir, reach), tol, stop)?
                            } else {
                                None
                            };
                            sides.push((g, side));
                            side
                        };
                    let Some(side) = side else { break };
                    let beyond = faces_of(body, x).into_iter().find(|f| *f != face);
                    let Some(beyond) = beyond else { continue };
                    // (first with nothing said against the face beyond, which may take a net's whole reading)
                    if side.goes_on(&edge, &side.side, 2.0 * tol, stop)?
                        && let Some(beyond) = Flat::of(body, beyond, (joint, dir), tol, budget)?
                        && side.goes_on(&edge, &beyond, tol, stop)?
                    {
                        next = Some(x);
                        break;
                    }
                }
                let Some(x) = next else { break };
                found.insert(x);
                let other = (body.edge(x).into_iter())
                    .flat_map(scx_brep::Edge::ends)
                    .find(|v| *v != corner);
                let Some(other) = other else { break };
                corner = other;
            }
        }
    }
    Ok(found)
}

/// Whether a ball on the line through `contact` along the unit `dir`, over the span `[lo, hi]` of the picked edge `e`,
/// rests on the planar `face` as far as the round goes: some of the line lies on it ([`stretch_in_face`]), or the flat
/// sides that close `e` (`closing`, [`closing_edges`]) bound the face all round but for `e`, as on a triangular top.
/// They meet short of the line then and end the round there.
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::too_many_arguments)]
fn rests_on(
    body: &Brep,
    (face, e): (FaceId, EdgeId),
    line: (Point3, Vec3),
    span: [f64; 2],
    closing: &BTreeSet<EdgeId>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    Ok(face_edges(body, face)
        .into_iter()
        .all(|x| x == e || closing.contains(&x))
        || stretch_in_face(body, (face, e), line, span, true, tol, budget, stop)?)
}

/// Whether some of the stretch `[lo, hi]` of the line through `contact` along the unit `dir` lies in
/// the planar `face`, on which `e` runs along it: between two neighbouring places where the face's edges end or
/// a straight one crosses the line, an even number of its edges stands between it and `e`. A curved edge is one that keeps
/// off the line ([`curved_beside`]); one not told ([`odd_between`]) is not shown to leave the stretch in the face.
///
/// `crossed` is whether a straight edge's crossing parts the line too. A foot is asked without: on a tapering top it is
/// kept only where the ball rests half way between two corners, so a wedge on a floor is rounded into the floor though
/// the ball rests on the top's wide end (row `PF5459`).
///
/// # Errors
///
/// A spent budget or a stop: each edge, by its curve's poles, each stretch and each edge beside a stretch is charged and
/// polled.
#[allow(clippy::too_many_arguments)]
fn stretch_in_face(
    body: &Brep,
    (face, e): (FaceId, EdgeId),
    (contact, dir): (Point3, Vec3),
    [lo, hi]: [f64; 2],
    crossed: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    stop.check()?;
    budget.charge(curve_size(body, e))?;
    let Some((l, _)) = line_edge(body, e) else {
        return Ok(false);
    };
    let back = l.origin() - contact;
    let back = back - dir * back.dot(dir);
    let width = back.length();
    if width.is_nan() || width <= tol {
        return Ok(false);
    }
    let back = back * (1.0 / width);
    // each edge with how far it goes along the line; a straight one's ends too, along the line and from the contact
    // back toward `e`
    let mut edges: Vec<([f64; 2], Between<'_>)> = Vec::new();
    // where edges end or a straight one crosses the line. Two curved ones that meet are told apart nowhere near their
    // joint, where a rounding of either's end would count both or neither
    let mut cuts: Vec<f64> = vec![lo, hi];
    for x in face_edges(body, face) {
        stop.check()?;
        budget.charge(curve_size(body, x))?;
        if x == e {
            continue;
        }
        if let Some((_, at)) = line_edge(body, x) {
            let [(t0, s0), (t1, s1)] =
                at.map(|p| ((p - contact).dot(dir), (p - contact).dot(back)));
            cuts.extend([t0, t1]);
            if crossed && (s0 < 0.0) != (s1 < 0.0) {
                cuts.push(t0 + (t1 - t0) * (s0 / (s0 - s1)));
            }
            edges.push((
                [t0.min(t1), t0.max(t1)],
                Between::Line([(t0, s0), (t1, s1)]),
            ));
        } else if let Some(edge) = body.edge(x)
            && let EdgeShape::Curve { curve, interval } = edge.shape()
        {
            let over = [interval.min(), interval.max()];
            cuts.extend([edge.start(), edge.end()].map(|v| (v.point() - contact).dot(dir)));
            let whole = along(curve.enclose_over(over[0], over[1]), contact, dir);
            // (one with no box is read at every place)
            let told = whole.lo <= whole.hi;
            let whole = if told {
                [whole.lo, whole.hi]
            } else {
                [f64::NEG_INFINITY, f64::INFINITY]
            };
            edges.push((whole, Between::Curve(curve, over)));
        }
    }
    cuts.retain(|t| *t >= lo && *t <= hi);
    cuts.sort_by(f64::total_cmp);
    edges.sort_by(|(a, _), (b, _)| a[0].total_cmp(&b[0]));
    let mut ahead = edges.into_iter().peekable();
    // the edges that go past the place read
    let mut here: Vec<(f64, Between<'_>)> = Vec::new();
    for w in cuts.windows(2) {
        let &[a, b] = w else { continue };
        if b - a <= tol {
            continue;
        }
        stop.check()?;
        budget.charge(1)?;
        let t = f64::midpoint(a, b);
        while let Some(([_, to], x)) = ahead.next_if(|([from, _], _)| *from <= t) {
            here.push((to, x));
        }
        here.retain(|(to, _)| *to >= t);
        let mut odd = Some(true);
        let mut flip = |has: Option<bool>| odd = odd.zip(has).map(|(was, has)| was != has);
        for (_, x) in &here {
            stop.check()?;
            budget.charge(1)?;
            match x {
                Between::Line([(t0, s0), (t1, s1)]) => {
                    if (*t0 <= t) != (*t1 <= t) {
                        let s = s0 + (s1 - s0) * ((t - t0) / (t1 - t0));
                        // (an edge the contact runs along, a side used up exactly, is not between)
                        flip(Some(s > tol && s < width - tol));
                    }
                }
                Between::Curve(curve, over) => {
                    let at = contact + dir * t;
                    flip(odd_between(
                        curve,
                        *over,
                        (at, dir),
                        (back, width),
                        budget,
                        stop,
                    )?);
                }
            }
        }
        // begun at true, an even number leaves it so
        if odd == Some(true) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// An edge of the kept face as [`stretch_in_face`] counts it.
enum Between<'a> {
    /// A straight one, its ends along the contact line and from it back toward the picked edge.
    Line([(f64, f64); 2]),
    /// A curved one, over its interval.
    Curve(&'a Curve, [f64; 2]),
}

/// Whether `curve` over `[a, b]` crosses an odd number of times the segment from `at` that goes `width` along the
/// unit `across`, square to the unit `dir`. By enclosures, halved where a piece may pass an end of the segment;
/// `None` where one is not told in [`STRIP_HALVINGS`] or the curve in [`STRIP_PIECES`].
///
/// # Errors
///
/// A spent budget or a stop: each piece read is charged and polled.
fn odd_between(
    curve: &Curve,
    over: [f64; 2],
    (at, dir): (Point3, Vec3),
    (across, width): (Vec3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, InsertError> {
    let ahead = |x: f64| (curve.point(x) - at).dot(dir) > 0.0;
    let mut odd = false;
    let mut read = 0;
    let mut todo = vec![(over, STRIP_HALVINGS)];
    while let Some(([a, b], halvings)) = todo.pop() {
        if read >= STRIP_PIECES {
            return Ok(None);
        }
        stop.check()?;
        budget.charge(1)?;
        read += 1;
        let x = curve.enclose_over(a, b);
        let (u, v) = (along(x, at, dir), along(x, at, across));
        if u.hi < 0.0 || u.lo > 0.0 || v.hi < 0.0 || v.lo > width {
            continue;
        }
        if v.lo > 0.0 && v.hi < width {
            odd ^= ahead(a) != ahead(b);
            continue;
        }
        let m = 0.5 * (a + b);
        if halvings == 0 || !(a < m && m < b) {
            return Ok(None);
        }
        todo.push(([m, b], halvings - 1));
        todo.push(([a, m], halvings - 1));
    }
    Ok(Some(odd))
}

/// How far the points of `x` are from `at` along `d`.
fn along(x: Point3<Ivl>, at: Point3, d: Vec3) -> Ivl {
    (x.x - Ivl::from(at.x)) * Ivl::from(d.x)
        + (x.y - Ivl::from(at.y)) * Ivl::from(d.y)
        + (x.z - Ivl::from(at.z)) * Ivl::from(d.z)
}

/// Refuses the ball of radius `r` about a closed rim `e` whose contact circle on the planar
/// `kept` face (radius `f.x` about the axis `(o, a)`) runs off that face over a smooth edge
/// (row PF6114: a hole's rim beside an earlier round of the block's edge). Past the edge the
/// ball would have to roll on the face beyond, which a torus about the axis does not touch:
/// trimmed there, it would meet that face at a crease and be tangent to nothing. A sharp edge
/// is the cliff overflow's, trimmed at its crease; a smooth edge onto the same plane only
/// splits the face, so the face past it is read in its place.
///
/// An edge is taken for sharp only where that is proved over all of it that may lie in the swept
/// band ([`open_in_band`]): one can be smooth where the contact crosses it and sharp at its
/// middle, or the other way round. Two planes' edge has one angle, read once by
/// [`crate::chain::smooth_at`], whose line is 1e-9; any other edge is sharp where its fold is
/// past [`crate::join_gap::behind`], the least the ball resolves. An edge is ruled out only by
/// an enclosure of its trimmed curve; its vertices, which may lie off the curve's ends within
/// their accuracy, only size the refusal.
///
/// Where every such edge is a line or a circle and every face beyond a cylinder or a sphere
/// (one curvature all along) curving tighter toward the ball than its radius, no ball rolls
/// there ([`InsertError::TooLarge`]). The size named is the largest whose contact stays on the
/// flat, not the largest ball there may be: a smaller one can roll on (row PF6888). With `w`
/// from the rim to the nearest such edge and `h` the height of the wall the ball passes it is
/// `(w^2 + h^2) / 2h` for a ball through the wall's far edge (`w >= h`), else `w`, the ball
/// touching both faces. Any other, and an edge not proved sharp nor read smooth, is a roll-over
/// this round does not make ([`RollWhy::Rollover`]), named at that edge.
///
/// # Errors
///
/// The refusal; a spent budget or a stop.
#[allow(clippy::too_many_arguments)] // the round's section, each read
fn contact_stays(
    body: &Brep,
    plan: &Plan,
    (e, kept): (EdgeId, FaceId),
    (o, a): (Point3, Vec3),
    [p, f, q]: [Point2; 3],
    sect: &Sect,
    cut: Cut,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    // a chamfer's fold is read at its own distance, as a ball's at its radius
    let r = cut.scale();
    let res = body.resolution();
    let tol = res.zone().mm();
    let outward = f.x > p.x;
    // a contact within the zone of an edge is on it, not past it
    let (rho, outer) = if outward {
        (f.x - tol, true)
    } else {
        (f.x + tol, false)
    };
    let unmade = |x: EdgeId, face: FaceId| InsertError::Unrolled {
        overflow: Box::new(plan.overflows().first().copied().unwrap_or(Overflow::Off {
            chain: 0,
            edge: e,
            face,
        })),
        why: RollWhy::Rollover { edge: x },
    };
    // the edge nearest the rim, where all are ones the size is named for: how far it is, the
    // edge and the face it bounds
    let mut nearest: Option<(f64, EdgeId, FaceId)> = None;
    // the least fold the ball resolves: one less turns it by no more than the zone
    let fold = crate::join_gap::behind(r, tol, crate::chain::TANGENCY_TOL);
    let mut other: Option<(EdgeId, FaceId)> = None;
    let mut faces = vec![kept];
    let mut next = 0;
    while let Some(&face) = faces.get(next) {
        next += 1;
        for x in face_edges(body, face) {
            if x == e {
                continue;
            }
            budget.charge(1)?;
            // an edge collapsed to a point bounds nothing
            let Some(EdgeShape::Curve { curve, interval }) =
                body.edge(x).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            // clear of the band as its curve runs, not as its vertices stand: they may lie off
            // the curve's ends by their accuracy, more than the edge is short of the contact
            if clear_of(
                from_axis(curve, (interval.min(), interval.max()), (o, a)),
                (rho, outer),
            ) {
                continue;
            }
            // an edge of one face bounds no face beyond
            let Some(beyond) = faces_of(body, x).into_iter().find(|g| *g != face) else {
                continue;
            };
            let surface = body.face(beyond).map(scx_brep::Face::surface);
            let onto_plane = matches!(surface, Some(Surface::Plane(_)));
            // two planes meet at one angle all along their line: one reading speaks for it
            if onto_plane && reads_smooth(body, x, interval.mid(), budget, stop)? == Some(false) {
                continue;
            }
            // where its faces' normals cannot be read along pcurves nothing proves it sharp
            let sides = if onto_plane {
                None
            } else {
                crate::wedge::Sides::of(body, x).ok()
            };
            let Some(Open { t, inside }) = open_in_band(
                curve,
                interval,
                sides.as_ref(),
                (o, a),
                (rho, outer),
                fold,
                budget,
                stop,
            )?
            else {
                continue;
            };
            let smooth = reads_smooth(body, x, t, budget, stop)? == Some(true);
            if smooth && onto_plane {
                if !faces.contains(&beyond) {
                    faces.push(beyond);
                }
                continue;
            }
            // the plane and a cylinder it runs on into touch along a line, alike all along it, so
            // the one place speaks for the edge
            let one_curvature = matches!(surface, Some(Surface::Cylinder(_) | Surface::Sphere(_)));
            let exact = matches!(curve, Curve::Line(_) | Curve::Circle(_));
            let named = inside && smooth && one_curvature && exact;
            // (a chamfer rolls on nothing: its foot's circle is on the flat or not)
            let no_ball = named
                && (matches!(cut, Cut::Chord(_)) || tighter(body, x, beyond, t, r, budget, stop)?);
            // how far off the edge stands sizes the refusal alone, from its vertices
            let far = if no_ball {
                reach(body, x, (o, a))
            } else {
                None
            };
            let Some([lo, hi, ..]) = far else {
                other = other.or(Some((x, face)));
                continue;
            };
            // the vertices may stand past the contact where the curve does not: the point
            // proved in the band is on the curve
            let seen = from_axis(curve, (t, t), (o, a)).sqrt();
            let w = if outer {
                lo.min(seen.hi) - p.x
            } else {
                p.x - hi.max(seen.lo)
            };
            if nearest.is_none_or(|n| w < n.0) {
                nearest = Some((w, x, face));
            }
        }
    }
    if let Some((x, face)) = other {
        return Err(unmade(x, face));
    }
    let Some((w, x, face)) = nearest else {
        return Ok(());
    };
    let h = (q.y - p.y).abs();
    let fits = if w >= h && matches!(cut, Cut::Ball(_)) {
        (w * w + h * h) / (2.0 * h)
    } else {
        w
    };
    Err(InsertError::too_large_at(
        e,
        fits,
        Some(crate::FitSite {
            face,
            at: if outer {
                foot_of(body, x, o + a * (sect.lift(p) - o).dot(a), budget, stop)?
            } else {
                None
            },
            from: None,
        }),
    ))
}

/// Whether edge `x`'s faces run on into each other at its parameter `t`
/// ([`crate::chain::smooth_at`]); `None` where that is not read.
///
/// # Errors
///
/// A spent budget or a stop.
fn reads_smooth(
    body: &Brep,
    x: EdgeId,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, InsertError> {
    match crate::chain::smooth_at(body, x, t, budget, stop) {
        Ok(smooth) => Ok(Some(smooth)),
        Err(crate::TraceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(crate::TraceError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Whether face `beyond` edge `x` curves tighter toward a ball of radius `r` than the ball at
/// the edge's parameter `t`: the ball inside it, no room to touch it.
///
/// # Errors
///
/// A spent budget or a stop.
fn tighter(
    body: &Brep,
    x: EdgeId,
    beyond: FaceId,
    t: f64,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(surface) = body.face(beyond).map(scx_brep::Face::surface) else {
        return Ok(false);
    };
    let rd = match read(body, x, t, budget, stop) {
        Ok(rd) => rd,
        Err(crate::TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(false),
    };
    Ok((0..2).any(|k| {
        let (Some(&g), Some(&uv), Some(&n)) = (rd.faces.get(k), rd.uv.get(k), rd.n.get(k)) else {
            return false;
        };
        g == beyond
            && r * crate::trace::curvature_toward(surface, uv, -n) > 1.0 + crate::trace::FOCAL
    }))
}

/// The point of edge `x` nearest `to`, where it is read.
///
/// # Errors
///
/// A spent budget or a stop.
fn foot_of(
    body: &Brep,
    x: EdgeId,
    to: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, InsertError> {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(x).map(scx_brep::Edge::shape) else {
        return Ok(None);
    };
    match crate::foot::on_curve(curve.invert_within(to, Some(interval), budget, stop)) {
        Ok(i) => Ok(Some(i.foot().point)),
        Err(crate::foot::Footless::Unread(_)) => Ok(None),
        Err(e) => Err(e.into()),
    }
}

/// A place of an edge in the band a contact circle sweeps, where the edge is not proved sharp
/// ([`open_in_band`]).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Open {
    /// The edge's parameter there.
    t: f64,
    /// Whether its point is proved in the band; else the search ended before it was decided.
    inside: bool,
}

/// The most pieces [`open_in_band`] reads of one edge.
const BAND_PIECES: usize = 1 << 14;

/// The first place found where edge `x`, `curve` over `interval`, may lie within `rho` of the
/// axis `(o, a)` (`outer`), or past `rho` from it, and is not proved sharp; `None` where every
/// piece of it is proved clear of that band or sharp all along.
///
/// The edge is halved until each piece is one or the other. Clear: its distance from the axis
/// enclosed ([`from_axis`]). Sharp: the angle between its faces, enclosed over the piece from
/// their normals ([`crate::wedge::Sides::sharp_over`]), stands off a straight angle by the fold
/// a round of `r` resolves, [`crate::join_gap::behind`]. `sides` is `None` for an edge no such
/// proof is asked of. A piece whose middle is proved in the band and is not sharp there ends the
/// search at once: no halving would prove it. So does one that cannot be halved, or the last of
/// [`BAND_PIECES`]: what is not proved is open.
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::too_many_arguments)] // the edge and the band, each read
fn open_in_band(
    curve: &Curve,
    interval: &Extent1d,
    sides: Option<&crate::wedge::Sides<'_>>,
    (o, a): (Point3, Vec3),
    (rho, outer): (f64, bool),
    fold: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Open>, InsertError> {
    let rho2 = Ivl::from(rho).square();
    let within = |d2: Ivl| {
        if outer {
            d2.hi < rho2.lo
        } else {
            d2.lo > rho2.hi
        }
    };
    let mut stack = vec![(interval.min(), interval.max())];
    let mut read = 0_usize;
    while let Some((lo, hi)) = stack.pop() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        read += 1;
        if clear_of(from_axis(curve, (lo, hi), (o, a)), (rho, outer)) {
            continue;
        }
        let mut sharp = |lo: f64, hi: f64| match sides {
            Some(s) => match s.sharp_over(lo, hi, fold, budget) {
                Ok(sharp) => Ok(sharp),
                Err(crate::TraceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
                Err(crate::TraceError::Stopped) => Err(InsertError::Stopped),
                Err(_) => Ok(false),
            },
            None => Ok(false),
        };
        if sharp(lo, hi)? {
            continue;
        }
        let t = 0.5 * (lo + hi);
        let inside = within(from_axis(curve, (t, t), (o, a)));
        let halves = lo < t && t < hi && read < BAND_PIECES;
        if !halves || (inside && !sharp(t, t)?) {
            return Ok(Some(Open { t, inside }));
        }
        stack.push((t, hi));
        stack.push((lo, t));
    }
    Ok(None)
}

/// Whether every distance from the axis whose square `d2` holds is clear of the band within
/// `rho` of it (`outer`), or past `rho` from it.
fn clear_of(d2: Ivl, (rho, outer): (f64, bool)) -> bool {
    let rho2 = Ivl::from(rho).square();
    if outer {
        d2.lo >= rho2.hi
    } else {
        d2.hi <= rho2.lo
    }
}

/// The square of the distance of `curve`'s points over `[lo, hi]` from the axis `(o, a)`,
/// enclosed: from their box, met with the mean value form about the middle, whose width falls
/// with the piece's square where the curve runs round the axis.
fn from_axis(curve: &Curve, (lo, hi): (f64, f64), (o, a): (Point3, Vec3)) -> Ivl {
    let lift = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let (oi, ai) = (lift(o.to_vec()), lift(a));
    let square_to = |p: Point3<Ivl>| {
        let d = Vec3::new(p.x - oi.x, p.y - oi.y, p.z - oi.z);
        let along = d.dot(ai);
        Vec3::new(d.x - ai.x * along, d.y - ai.y * along, d.z - ai.z * along)
    };
    let squared = |q: Vec3<Ivl>| q.x.square() + q.y.square() + q.z.square();
    if lo >= hi {
        return squared(square_to(curve.point_over(Ivl::from(lo))));
    }
    let jet = curve.enclose_jet_over(lo, hi);
    let q = square_to(jet.point);
    let boxed = squared(q);
    // the rate of `|q|^2` is `2 q . c'`, `q` being square to the axis
    let m = 0.5 * (lo + hi);
    let rate = q.dot(jet.d[0]) * Ivl::from(2.0);
    let mean = squared(square_to(curve.point_over(Ivl::from(m))))
        + rate * (Ivl::new(lo, hi) - Ivl::from(m));
    let (l, h) = (boxed.lo.max(mean.lo), boxed.hi.min(mean.hi));
    if l <= h { Ivl::new(l, h) } else { boxed }
}

/// Whether `plan`'s lone round touches a face's far edge and keeps it (module docs:
/// **Decided**); `false` where it rolls past. The band check ([`crate::band_cut`]) is not read
/// for a kept round: as the pin's, it reads the kept round's rails, which do not run past the
/// face. With it what the points tried on a net decided, for the plan to carry to [`keep`]
/// ([`Plan::with_net_sampled`]).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn decided(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(bool, Option<bool>), InsertError> {
    Ok(match settled(body, plan, asks, opts, budget, cx)? {
        Some(Settled::Kept { sampled, .. }) => (true, sampled.then_some(true)),
        Some(Settled::Past { by, .. }) => (false, matches!(by, PastBy::Points).then_some(false)),
        None => (false, None),
    })
}

/// The lone pick of `plan` as it keeps its far edge ([`decided`]), or `None` where it does not.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn kept_pick(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<KeptPick>, InsertError> {
    Ok(match settled(body, plan, asks, opts, budget, cx)? {
        Some(Settled::Kept { touch, .. }) => Some(KeptPick::of(&touch)),
        _ => None,
    })
}

/// [`taken`] with a net told neither on nor off its plane decided.
enum Settled {
    /// The round keeps the rim its ball touches; `sampled` where points tried on a net say so.
    Kept { touch: Box<Touch>, sampled: bool },
    /// The round rolls past the rim of this edge's round and says so.
    Past {
        edge: EdgeId,
        far: EdgeId,
        by: PastBy,
    },
}

/// What has a round roll past.
#[derive(Clone, Copy)]
enum PastBy {
    /// Read, and owing no proof: a net proved off its plane; no ball that keeps one far edge and fits the
    /// other face; an end on a curved face with no plane there; or an edge of the kept face not clear of the
    /// ball's line (row PF9623). That last is no proof of a crossing: a curved edge is taken for one as well
    /// where its enclosures do not show it clear ([`Beside::Crossed`]). The warning says only what rolled.
    Proof,
    /// The points tried on a net told neither way (the sampled arm).
    Points,
    /// A net told neither way and no point tried for it, so that the choice owes its proof.
    Untold,
}

/// [`taken`], a net proved neither on nor off its plane (row `PF7782`) decided at the site's one
/// fork: Sample by the points tried; Prove rolls past. The plan carries what the points decided
/// to the second call of a blend, which asks the site no more.
fn settled(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Settled>, InsertError> {
    let (t, seen) = match taken(body, plan, asks, opts, cx.promotes(), budget, cx.stop)? {
        Some(Taken::Kept(touch)) => {
            let sampled = false;
            return Ok(Some(Settled::Kept { touch, sampled }));
        }
        Some(Taken::Past { edge, far }) => {
            let by = PastBy::Proof;
            return Ok(Some(Settled::Past { edge, far, by }));
        }
        Some(Taken::Untold(t, seen)) => (t, seen),
        None => return Ok(None),
    };
    let decided = |sampled, keeps| {
        if keeps {
            return Some(Settled::Kept { touch: t, sampled });
        }
        let by = if sampled {
            PastBy::Points
        } else {
            PastBy::Untold
        };
        Some(Settled::Past {
            edge: t.edge,
            far: t.far,
            by,
        })
    };
    if let Some(keeps) = plan.net_sampled() {
        return Ok(decided(true, keeps));
    }
    let (keeps, sampled) = on_own_plane(seen, cx)?;
    Ok(decided(sampled, keeps))
}

/// Whether nets proved neither on nor off the planes their faces' corners span are taken for those
/// planes, and whether points decided it: the one place that asks the site
/// [`DecisionSite::NetOwnPlane`], for a round's far edge ([`settled`]) and for the step face at its
/// end (row `PF7720`). `seen`: every point tried on them is on its plane.
///
/// # Errors
///
/// None of its own (the fork's arms return a `Result`).
pub(crate) fn on_own_plane(seen: bool, cx: &mut Cx<'_>) -> Result<(bool, bool), InsertError> {
    let asked = cx.fork_decision(
        DecisionSite::NetOwnPlane,
        seen,
        |_, _| Ok::<_, InsertError>(false),
        |_, lic, seen| sampled::keeps(lic, seen),
    )?;
    let sampled = asked.is_sampled();
    Ok((cx.settle(asked, None), sampled))
}

/// What the round is taken for, read once and with nothing noted; `None` where the outline does
/// not take it.
fn taken(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Taken>, InsertError> {
    if opts.edge_overflow != EdgeOverflow::KeepEdges {
        return Ok(None);
    }
    let Some((edge, cut)) = lone_cut(body, plan, asks, budget, stop)? else {
        return Ok(None);
    };
    // an angle typed is kept: such a chamfer rolls past ([`angle_past`])
    if matches!(cut, Cut::Chord(Chamfer::DistanceAngle { .. })) {
        return Ok(None);
    }
    budget.charge(1)?;
    let cut = match cut {
        Cut::Width(w) => match kept_width(body, plan, (edge, w), promotes, budget, stop)? {
            Some(r) => Cut::Ball(r),
            None => return Ok(None),
        },
        cut => cut,
    };
    let Some(t) = touch(body, Some(plan), edge, cut, promotes, budget, stop)? else {
        return Ok(None);
    };
    let r = cut.scale();
    Ok((!cut_under(body, opts, t.far(), r, budget, stop)?).then_some(t))
}

/// The radius of the ball that keeps the foot the round of chord width `w` on edge `e` runs past,
/// and its width (row `PF7858`): it touches the kept face at `F` and passes through the foot
/// `Q`, `|F Q| = w`. With `t` from the edge to `Q` and `W` the wedge there, `Q` stands
/// `t sin W` off the kept face, so `r = w^2 / (2 t sin W)`. `None` where the round of that width
/// reaches no foot.
///
/// # Errors
///
/// A spent budget or a stop.
fn kept_width(
    body: &Brep,
    plan: &Plan,
    (e, w): (EdgeId, f64),
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let Ok(faces) = <[FaceId; 2]>::try_from(faces_of(body, e)) else {
        return Ok(None);
    };
    let Some(wedge) = wedge(body, e, faces, budget, stop)? else {
        return Ok(None);
    };
    // the round of that width in the open edge
    let r = 0.5 * w / scx_num::fmath::cos(0.5 * wedge);
    let Some(t) = touch(body, Some(plan), e, Cut::Ball(r), promotes, budget, stop)? else {
        return Ok(None);
    };
    // (a net off its plane has the round itself roll past, asked at that size)
    let t = match t {
        Taken::Kept(t) | Taken::Untold(t, _) => t,
        Taken::Past { .. } => return Ok(Some(r)),
    };
    if crate::plan::convex(body, t.far, r, budget, stop).map_err(InsertError::Plan)? {
        return Ok(None);
    }
    let off = t.q.distance(t.p) * scx_num::fmath::sin(wedge);
    let r = 0.5 * w * w / off;
    Ok(r.is_finite().then_some(r))
}

/// Whether the blend asked is cut under the foot `far` of a wall it reaches
/// ([`WallFoot::CutUnder`], a pick of its own, not the default): that edge is not kept then. A
/// convex far edge is no wall's foot.
fn cut_under(
    body: &Brep,
    opts: &BlendOptions,
    far: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    Ok(opts.wall_foot == WallFoot::CutUnder
        && !crate::plan::convex(body, far, size, budget, stop).map_err(InsertError::Plan)?)
}

/// The refusal of a lone round that would pass a rim of its face where the rim is to be kept and
/// that face is a net not proved a plane (module docs: **Not taken here**, row `PF7881`):
/// [`RollWhy::FarEdge`] naming the rim. `None` for any other plan. Read where [`keep`] takes
/// nothing; the routed path would roll the ball past the rim.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: on a lone round off its face, a net, only: that net's proof as a plane, the convexity
// of the face's edges parallel to the round's, and one station of the ball
pub(crate) fn curved_side(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let stop = cx.stop;
    if opts.edge_overflow != EdgeOverflow::KeepEdges {
        return Ok(None);
    }
    let (Some((e, r)), [overflow @ Overflow::Off { face, .. }]) =
        (lone(body, plan, asks, budget, stop)?, plan.overflows())
    else {
        return Ok(None);
    };
    budget.charge(1)?;
    let (Some((l, ends)), Some(acc)) = (
        line_edge(body, e),
        Accuracy::new(body.resolution().approx()),
    ) else {
        return Ok(None);
    };
    let Some(du) = unit(&l) else {
        return Ok(None);
    };
    let net = matches!(
        body.face(*face).map(scx_brep::Face::surface),
        Some(Surface::Nurbs(_))
    );
    if !net || crate::flat::proved_plane(body, *face, acc, budget, stop)?.is_some() {
        return Ok(None);
    }
    // only which edges are rims is read here, not where: any frame square to the edge serves
    let [p, _] = ends;
    let Some(frame) = Frame::toward_first(p, du, &[Vec3::X, Vec3::Y, Vec3::Z]) else {
        return Ok(None);
    };
    let sect = Sect {
        frame,
        circle: false,
    };
    let tol = body.resolution().zone().mm();
    let spine = Spine::Straight { du };
    let rims = rims_of_face(body, e, ends, *face, spine, &sect, r, tol, budget, stop)?;
    if rims.is_empty() {
        return Ok(None);
    }
    let [p, q] = ends;
    let read = extruded_foot(
        body,
        e,
        *face,
        (du, (q - p).length()),
        r,
        asks,
        budget,
        stop,
    )?;
    // a rim the ball is proved short of is not passed: the face is left by a cut in it
    let short = |rim: EdgeId| {
        read.value
            .as_ref()
            .and_then(|f| short_of(body, *face, [e, rim], f, tol))
            == Some(true)
    };
    let passed = rims.iter().find(|&&(rim, ..)| !short(rim));
    // the refusal withdrawn rests on the ball's reading
    if passed.is_none()
        && let Some(owed) = read.retried
    {
        cx.scratch.owe(owed, None);
    }
    Ok(passed.map(|&(edge, ..)| InsertError::Unrolled {
        overflow: Box::new(*overflow),
        why: RollWhy::FarEdge { edge },
    }))
}

/// What the outline takes a round for ([`touch`]).
enum Taken {
    /// The ball touches the rim: the round keeps it.
    Kept(Box<Touch>),
    /// It would, were each face the plane its corners span, but a net is proved off that plane
    /// (row `PF7782`): the round rolls past, as beside any curved face, and says so.
    Past {
        /// The round's edge.
        edge: EdgeId,
        /// The rim.
        far: EdgeId,
    },
    /// The same with a net proved neither on nor off its plane: the ball that touches the rim if
    /// it is on it, and whether every point tried on such nets is ([`OwnPlane::Untold`]).
    Untold(Box<Touch>, bool),
}

/// The axis across a net that is an extrusion along `du`, and the step along it: two rows of points of
/// equal weight, each point of one the other's moved by one vector, the same to the last bit, that
/// is along `du` within [`DIR_TOL`]; and the row a regular curve, running one way throughout. A
/// station then stands for all: the surface is one curve moved, its normal the same all along.
///
/// Rows each moved along `du` by other lengths do not serve, however little they lean: over a short
/// knot span a change of place too small to see turns the section by any angle.
fn extruded(s: &Surface, du: Vec3) -> Option<(ParamAxis, Vec3)> {
    let Surface::Nurbs(n) = s else { return None };
    if n.weights().is_some() {
        return None;
    }
    let p = n.points();
    let (axis, count) = match (p.nrows(), p.ncols()) {
        (2, c) if c > 2 => (ParamAxis::V, c),
        (r, 2) if r > 2 => (ParamAxis::U, r),
        _ => return None,
    };
    let row = |k: usize| -> Option<Vec<Point3>> {
        (0..count)
            .map(|j| {
                let q = if axis == ParamAxis::V {
                    p.get(k, j)
                } else {
                    p.get(j, k)
                }?;
                Some(Point3::new(q[0], q[1], q[2]))
            })
            .collect()
    };
    let (a, b) = (row(0)?, row(1)?);
    // the two halves of a rounded difference are one pair for one exact difference
    let step = |a: &Point3, b: &Point3| {
        [(b.x, a.x), (b.y, a.y), (b.z, a.z)].map(|(b, a)| scx_num::eft::two_sum(b, -a))
    };
    let mut steps = a.iter().zip(&b).map(|(a, b)| step(a, b));
    let first = steps.next()?;
    if !steps.all(|s| s == first) {
        return None;
    }
    let by = Vec3::new(first[0].0, first[1].0, first[2].0);
    if !(by.length() > 0.0 && by.cross(du).length() <= DIR_TOL * by.length()) {
        return None;
    }
    let chord = *a.last()? - *a.first()?;
    a.windows(2)
        .all(|w| matches!(w, [p, q] if (*q - *p).dot(chord) > 0.0))
        .then_some((axis, by))
}

/// The ball of the lone round on an edge at the edge's middle, by its foot on the side's surface in
/// and past the side's trim.
struct Foot {
    /// Its parameters on the side's surface.
    uv: Point2,
    /// The axis across that surface, and its step along the edge ([`extruded`]).
    across: ParamAxis,
    by: Vec3,
    /// The other face's plane, by a point and its unit normal.
    plane: (Point3, Vec3),
    /// Which side of the surface's normal, and of the plane's, the ball is on, and its radius.
    sides: [f64; 2],
    r: f64,
    /// How far the ball read here is, at most, from one that touches both.
    apart: f64,
    /// How much the side nears the plane over the edge's length.
    leans: f64,
}

impl Foot {
    /// The parameter across the side.
    fn over(&self, q: Point2) -> f64 {
        if self.across == ParamAxis::V {
            q.y
        } else {
            q.x
        }
    }

    /// How far off its place beside the plane the ball stands that touches the side `s` at a point of
    /// `at`: `0` for one that touches both.
    fn stands(&self, s: &Surface, at: Extent2d) -> Option<Ivl> {
        let (o, n) = self.plane;
        let dot =
            |a: [Ivl; 3]| a[0] * Ivl::from(n.x) + a[1] * Ivl::from(n.y) + a[2] * Ivl::from(n.z);
        let m = s.normal_direction_over(at)?;
        let long = (m.x.square() + m.y.square() + m.z.square()).sqrt();
        if !(long.lo > 0.0) {
            return None;
        }
        Some(
            s.range_along(n, at)? - dot([o.x, o.y, o.z].map(Ivl::from))
                + dot([m.x, m.y, m.z]) / long * Ivl::from(self.sides[0] * self.r)
                - Ivl::from(self.sides[1] * self.r),
        )
    }

    /// Whether the ball is proved short of the rim that lies in the box `rim` of the side `s`, all
    /// along the edge: its foot is more than `tol` from the rim square to the edge, and every ball
    /// that touches the side on the rim stands the same way off the plane by more than `tol` and
    /// than this one may be wrong. The foot moves along the edge without a break, so it would have to
    /// pass one of those to pass the rim.
    fn short_of(&self, s: &Surface, rim: Extent2d, tol: f64) -> Option<bool> {
        let point = |q: Point2| Extent2d::from_bounds(q.x, q.y, q.x, q.y);
        // the rim's own points, wherever along the edge a sheared net has them
        let (here, there) = (self.stands(s, point(self.uv)?)?, self.stands(s, rim)?);
        if !(there.mig() > tol + self.apart + here.mag()) {
            return Some(false);
        }
        // square to the step the side is the same at every parameter along it
        let beside = if self.across == ParamAxis::V {
            Extent2d::from_bounds(self.uv.x, rim.y_min(), self.uv.x, rim.y_max())
        } else {
            Extent2d::from_bounds(rim.x_min(), self.uv.y, rim.x_max(), self.uv.y)
        }?;
        let (p, q) = (s.box_over(point(self.uv)?)?, s.box_over(beside)?);
        let (p, q) = ((p.min(), p.max()), (q.min(), q.max()));
        let d = [
            Ivl::new(p.0.x, p.1.x) - Ivl::new(q.0.x, q.1.x),
            Ivl::new(p.0.y, p.1.y) - Ivl::new(q.0.y, q.1.y),
            Ivl::new(p.0.z, p.1.z) - Ivl::new(q.0.z, q.1.z),
        ];
        let b = [self.by.x, self.by.y, self.by.z].map(Ivl::from);
        let square = [
            d[1] * b[2] - d[2] * b[1],
            d[2] * b[0] - d[0] * b[2],
            d[0] * b[1] - d[1] * b[0],
        ];
        let long = (b[0].square() + b[1].square() + b[2].square()).sqrt();
        let off = (square[0].square() + square[1].square() + square[2].square()).sqrt() / long;
        Some(off.lo > tol + self.apart + self.leans)
    }
}

/// The [`Foot`] on `face` of the lone round of radius `r` on `e`, which runs along `du` for
/// `length`, with what its reading owes. `None` unless `face` is an extrusion along the edge
/// ([`extruded`]) and the other face a plane, or where no such ball is solved.
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::too_many_arguments)]
fn extruded_foot(
    body: &Brep,
    e: EdgeId,
    face: FaceId,
    (du, length): (Vec3, f64),
    r: f64,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<Foot>>, InsertError> {
    let none = Ok(Retried::clean(None));
    let [ask] = asks else { return none };
    let (Some(s), Some(Surface::Plane(top))) = (
        body.face(face).map(scx_brep::Face::surface),
        faces_of(body, e)
            .into_iter()
            .find(|f| *f != face)
            .and_then(|f| body.face(f))
            .map(scx_brep::Face::surface),
    ) else {
        return none;
    };
    let Some((across, by)) = extruded(s, du) else {
        return none;
    };
    let tol = body.resolution().approx();
    let read = match crate::trace::contact(body, e, &ask.size, ask.section, tol, budget, stop) {
        Ok(read) => read,
        Err(crate::TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
        // no ball read: nothing is proved of its foot
        Err(_) => return none,
    };
    let foot = read.value.and_then(|c| {
        let k = c.faces.iter().position(|&f| f == face)?;
        let (uv, at) = (*c.station.uv().get(k)?, *c.station.feet().get(1 - k)?);
        let (o, n): (Point3, Vec3) = (top.frame().origin(), top.frame().z().into());
        let (p, m) = (
            s.point(uv),
            s.normal(uv, [scx_nurbs::Approach::Above; 2])?.as_vec(),
        );
        let (apart, sides) = [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]]
            .map(|w| (((p + m * (r * w[0])) - (at + n * (r * w[1]))).length(), w))
            .into_iter()
            .min_by(|a, b| a.0.total_cmp(&b.0))?;
        Some(Foot {
            uv,
            across,
            by,
            plane: (o, n),
            sides,
            r,
            apart: apart + (at - o).dot(n).abs(),
            leans: by.dot(n).abs() / by.length() * length,
        })
    });
    Ok(Retried {
        value: foot,
        retried: read.retried,
    })
}

/// Whether the foot `f` on `face` is between the edge and the rim of `[edge, rim]`, and
/// [`Foot::short_of`] that rim over all of its trimmed length.
fn short_of(body: &Brep, face: FaceId, [e, rim]: [EdgeId; 2], f: &Foot, tol: f64) -> Option<bool> {
    let on = body.face(face)?;
    // the parameters on the net of an edge of the face, all of it
    let over = |x: EdgeId| {
        let u = on.uses().find(|u| u.record().edge == x)?;
        let (EdgeShape::Curve { interval, .. }, UseGeom::Pcurve { curve, .. }) =
            (body.edge(x)?.shape(), u.geom())
        else {
            return None;
        };
        let q = curve.enclose_over(interval.min(), interval.max());
        Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi)
    };
    let (edge, rim) = (over(e)?, over(rim)?);
    let ((e0, e1), (r0, r1)) = (
        (f.over(edge.min()), f.over(edge.max())),
        (f.over(rim.min()), f.over(rim.max())),
    );
    let w = f.over(f.uv);
    if !((e1 < w && w < r0) || (r1 < w && w < e0)) {
        return Some(false);
    }
    // (the enclosure of a rim on the net's own border goes a rounding past it)
    f.short_of(on.surface(), crate::flat::clipped(on.surface(), rim)?, tol)
}

impl Taken {
    /// The rim the ball touches, or would.
    fn far(&self) -> EdgeId {
        match self {
            Self::Kept(t) | Self::Untold(t, _) => t.far,
            Self::Past { far, .. } => *far,
        }
    }
}

/// The edge and radius of `plan`'s round where it is a lone constant circular convex round off
/// a face (the pin's `edges.len() == 1`, its session's one solver, a `ConstantRadius` solver of
/// a `Circular` section); `None` otherwise.
///
/// # Errors
///
/// A spent budget or a stop.
fn lone(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(EdgeId, f64)>, InsertError> {
    Ok(match lone_cut(body, plan, asks, budget, stop)? {
        Some((edge, Cut::Ball(r))) => Some((edge, r)),
        _ => None,
    })
}

/// What a lone blend cuts its edge with.
#[derive(Debug, Clone, Copy)]
enum Cut {
    /// A ball of this radius.
    Ball(f64),
    /// A chamfer.
    Chord(Chamfer),
    /// A ball whose feet stand this far apart. At a foot it keeps both: the ball that is tangent to
    /// the kept face and passes through the foot that far from where it touches ([`decided`]).
    Width(f64),
}

impl Cut {
    /// The length its edges are read at: the radius, or the chamfer's largest distance.
    fn scale(self) -> f64 {
        match self {
            Self::Ball(r) => r,
            Self::Chord(c) => crate::Size::Chamfer(c).scale().mm(),
            Self::Width(w) => w,
        }
    }
}

/// [`lone`], or the edge of a lone convex chamfer off a face (row `PF7858`).
///
/// # Errors
///
/// A spent budget or a stop.
fn lone_cut(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(EdgeId, Cut)>, InsertError> {
    let ([ask], [planned], [Overflow::Off { chain: 0, edge, .. }]) =
        (asks, plan.chains(), plan.overflows())
    else {
        return Ok(None);
    };
    if ask.edges.len() != 1
        || planned.bend() != Bend::Convex
        || planned.chain().links().len() != 1
        || planned.ask() != 0
    {
        return Ok(None);
    }
    let cut = match (&ask.size, ask.section) {
        (crate::Size::Radius(r), Section::Circle) => Cut::Ball(r.mm()),
        (crate::Size::ChordWidth(w), Section::Circle) => Cut::Width(w.mm()),
        // the chord between a ball's feet is an equal chamfer
        (crate::Size::Radius(_), Section::Chord) => {
            let Ok(faces) = <[FaceId; 2]>::try_from(faces_of(body, *edge)) else {
                return Ok(None);
            };
            let into = [Vec2::new(1.0, 0.0); 2];
            let Some([d, _]) = wedge(body, *edge, faces, budget, stop)?
                .and_then(|wedge| reaches(ask, wedge, faces, into))
            else {
                return Ok(None);
            };
            Cut::Chord(Chamfer::Equal(Length::from_mm(d)))
        }
        (crate::Size::Chamfer(c), Section::Chord) => Cut::Chord(*c),
        _ => return Ok(None),
    };
    Ok(Some((*edge, cut)))
}

/// How far back along each face of `faces` the chamfer `c` reaches, `into` the unit directions
/// from the edge into them; `None` for offsets, which name no distance along a face.
fn setbacks(c: Chamfer, faces: [FaceId; 2], into: [Vec2; 2]) -> Option<[f64; 2]> {
    let on = |along: FaceId, own: f64, other: f64| {
        if faces[0] == along {
            [own, other]
        } else {
            [other, own]
        }
    };
    match c {
        Chamfer::Equal(d) => Some([d.mm(); 2]),
        Chamfer::Distances {
            first,
            second,
            along,
        } => Some(on(along, first.mm(), second.mm())),
        Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        } => {
            // the triangle on the edge: the wedge there, `angle` at the foot on `along`
            let [a, b] = into;
            let wedge = scx_num::fmath::atan2(a.cross(b).abs(), a.dot(b));
            let far = scx_num::fmath::sin(wedge + angle);
            let other = distance.mm() * scx_num::fmath::sin(angle) / far;
            (far > 0.0 && other.is_finite()).then(|| on(along, distance.mm(), other))
        }
        Chamfer::Offsets { .. } => None,
    }
}

/// A chamfer reaching `back` along the sides, where it passes the rim of one of them alone: that
/// rim's side, how far in it stands, and the chamfer's foot on the other side (inside its own
/// rim).
fn chord_past(sides: &[SideAt; 2], e: Point2, back: [f64; 2], tol: f64) -> Option<PastRim> {
    let [s0, s1] = sides;
    let past = |s: &SideAt, d: f64| s.rim.filter(|(_, at)| *at < d - tol);
    let (off, (rim, at), kept, d) = match (past(s0, back[0]), past(s1, back[1])) {
        (Some(rim), None) => (0, rim, s1, back[1]),
        (None, Some(rim)) => (1, rim, s0, back[0]),
        _ => return None,
    };
    Some(PastRim {
        off,
        rim,
        at,
        foot: e + kept.along * d,
    })
}

/// The side to roll off where a blend reaching `back` along the sides passes a rim of both (row
/// `PF14278`): the one whose rim is a wall's foot, the other's an outer edge, both by their edges. `None`
/// where not both are passed, or both are feet or outer edges: no one of them is to be kept before the other.
///
/// # Errors
///
/// A spent budget or a stop.
fn foot_of_two(
    body: &Brep,
    s: &Setup,
    sides: &[SideAt; 2],
    (back, r): ([f64; 2], f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(usize, EdgeId)>, InsertError> {
    let mut edges = [None, None];
    for (((slot, side), d), face) in edges.iter_mut().zip(sides).zip(back).zip(s.rd.faces) {
        let Some((rim, _)) = side.rim.filter(|(_, at)| *at < d - s.tol) else {
            return Ok(None);
        };
        *slot = far_of(body, face, rim, &s.sect, s.spine, s.tol);
    }
    let [Some(x0), Some(x1)] = edges else {
        return Ok(None);
    };
    let mut outer =
        |x: EdgeId| crate::plan::convex(body, x, r, budget, stop).map_err(InsertError::Plan);
    Ok(match (outer(x0)?, outer(x1)?) {
        (false, true) => Some((0, x1)),
        (true, false) => Some((1, x0)),
        _ => None,
    })
}

/// The refusal `refused` of a lone chamfer that runs past the foot of one of its faces (no wall: the floor
/// that face stands on) and past the outer edge of the other, so far that nothing of what it is cut from
/// would be left above that floor (row `PF14278`): too large, naming the width at which the cut comes to
/// the far wall's own foot, less [`crate::plan::FIT_MARGIN`]. Any other refusal comes back as it is.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn nothing_left(
    body: &Brep,
    asks: &[BlendAsk],
    refused: InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<InsertError, InsertError> {
    let (InsertError::IntoMaterial { edge, across, .. }, [ask]) = (&refused, asks) else {
        return Ok(refused);
    };
    let (&[e], crate::Size::Chamfer(c)) = (ask.edges.as_slice(), &ask.size) else {
        return Ok(refused);
    };
    if e != *edge {
        return Ok(refused);
    }
    let (across, d) = (*across, ask.size.scale().mm());
    budget.charge(1)?;
    let Some(s) = setup(body, None, e, d, budget, stop)? else {
        return Ok(refused);
    };
    let [r0, r1] = &s.rims;
    let Some((at, sides, _)) = sides_at(s.lines, s.c2, [r0, r1], s.tol) else {
        return Ok(refused);
    };
    let Some(back) = setbacks(*c, s.rd.faces, [sides[0].along, sides[1].along]) else {
        return Ok(refused);
    };
    let Some((off, top)) = foot_of_two(body, &s, &sides, (back, d), budget, stop)? else {
        return Ok(refused);
    };
    let (Some(leave), Some(side), Some(&face), Some(&below)) = (
        sides.get(off),
        sides.get(1 - off),
        s.rd.faces.get(1 - off),
        s.rd.faces.get(off),
    ) else {
        return Ok(refused);
    };
    let (Some((q, _)), Some((t, _))) = (leave.rim, side.rim) else {
        return Ok(refused);
    };
    if far_of(body, below, q, &s.sect, s.spine, s.tol) != Some(across) {
        return Ok(refused);
    }
    let Some(wall) = faces_of(body, top).into_iter().find(|g| *g != face) else {
        return Ok(refused);
    };
    let Some(ends) = body.edge(top).map(|x| [x.start().point(), x.end().point()]) else {
        return Ok(refused);
    };
    // the far wall's own foot, nearest the edge it goes down from
    let feet = rims_of_face(
        body, top, ends, wall, s.spine, &s.sect, d, s.tol, budget, stop,
    )?;
    let Some(z) =
        (feet.into_iter().map(|x| x.1)).min_by(|a, b| a.distance(t).total_cmp(&b.distance(t)))
    else {
        return Ok(refused);
    };
    // the section's place of `z` along the two sides, in the chamfer's distances: the cut that comes to it
    // is as many times the one asked as they add up to
    let [u, v] = [sides[0].along, sides[1].along];
    let (w, det) = (z - at, u.cross(v));
    let share = w.cross(v) / det / back[0] + u.cross(w) / det / back[1];
    let fits = d * share - crate::plan::FIT_MARGIN * body.resolution().approx().mm();
    Ok(if share <= 1.0 && fits > 0.0 {
        InsertError::too_large(e, fits)
    } else {
        refused
    })
}

/// A kept face a blend uses up, and the wall across it ([`topped`]).
struct UsedUp {
    topped: Topped,
    /// The wall, where it is a net: how it stands to the plane its corners span.
    net: Option<(FaceId, OwnPlane)>,
    /// How far that net is from the plane.
    off: f64,
}

/// Where the cut from `f`, past the far edge `top` of the kept face at `t`, to the foot `q` crosses the
/// wall that goes down from that edge (row `PF14278`), `centre` the ball's, `None` a chamfer's. `None`
/// where that wall is not straight along the blend, or the cut does not cross it between the two.
fn topped(
    body: &Brep,
    s: &Setup,
    (kept, top): (FaceId, EdgeId),
    [t, f, q]: [Point2; 3],
    ball: Option<(Point2, f64)>,
) -> Option<UsedUp> {
    let wall = faces_of(body, top).into_iter().find(|g| *g != kept)?;
    let at = s.sect.lift(t);
    let mut net = None;
    let mut off = 0.0;
    let n = match (s.spine, body.face(wall)?.surface()) {
        (Spine::Straight { du }, Surface::Plane(p)) => {
            let n: Vec3 = p.frame().z().into();
            (n.dot(du).abs() <= DIR_TOL).then_some(s.sect.vec(n))?
        }
        (Spine::Straight { du }, Surface::Nurbs(_)) => {
            let out = at - s.rd.p;
            let held = body.resolution().approx().mm();
            let own = crate::own_plane::of_net(body, wall, at, Some(du), out, held)?;
            let (on, n) = own.plane();
            off = stands_off(body, wall, on, n);
            net = Some((wall, own));
            s.sect.vec(n)
        }
        (Spine::Turned { a, .. }, Surface::Plane(p)) => {
            let n: Vec3 = p.frame().z().into();
            (n.cross(a).length() <= DIR_TOL).then_some(Point2::new(0.0, 1.0))?
        }
        (Spine::Turned { o, a }, Surface::Cylinder(c)) => {
            let z: Vec3 = c.frame().z().into();
            let d = c.frame().origin() - o;
            let about = z.cross(a).length() <= DIR_TOL && (d - a * d.dot(a)).length() <= s.tol;
            about.then_some(Point2::new(1.0, 0.0))?
        }
        _ => return None,
    };
    let n = *Vec2::new(n.x, n.y).normalized()?;
    let line = Line2 {
        n,
        c: n.dot(t.to_vec()),
    };
    let way = q - f;
    let (from, to) = (line.signed(f), line.signed(q));
    let x = match ball {
        None => f + way * (from / (from - to)),
        // of the two places the ball's circle crosses the wall's line, the one between `F` and `Q`
        Some((c, r)) => {
            let h = line.signed(c);
            let w = (r * r - h * h).sqrt();
            let (foot, d) = (line.foot(c), line.n.perp());
            let between = |x: &Point2| {
                let u = (*x - f).dot(way);
                u > 0.0 && u < way.dot(way) && way.cross(*x - f) * way.cross(c - f) <= 0.0
            };
            [foot + d * w, foot - d * w].into_iter().find(between)?
        }
    };
    // `F` past the wall and `Q` before it
    let crosses = from * to < 0.0 && x.x.is_finite() && x.y.is_finite();
    crosses.then_some(UsedUp {
        topped: Topped { t, x },
        net,
        off,
    })
}

/// [`chord_past`]'s answer.
#[derive(Debug, Clone, Copy)]
struct PastRim {
    off: usize,
    rim: Point2,
    at: f64,
    foot: Point2,
}

/// The largest distance of `plan`'s lone chamfer of a distance and an angle whose foot on the
/// face across is still on that face, where the one asked passes that face's sharp far edge;
/// `None` for any other plan (row `PF7858`, the owner's D134: a typed angle never changes in
/// silence). Such a chamfer rolls past the edge at its angle, and is named by an
/// [`NotHonoured::EdgeRolledPast`] warning; where it is not built so, it is refused naming that
/// distance.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: on a lone chamfer of a distance and an angle wider than its face only: its section
pub(crate) fn angle_past(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(EdgeId, f64)>, InsertError> {
    if opts.edge_overflow != EdgeOverflow::KeepEdges {
        return Ok(None);
    }
    let Some((e, Cut::Chord(c @ Chamfer::DistanceAngle { distance, .. }))) =
        lone_cut(body, plan, asks, budget, stop)?
    else {
        return Ok(None);
    };
    budget.charge(1)?;
    let Some(s) = setup(body, Some(plan), e, distance.mm(), budget, stop)?.filter(|s| !s.uncut)
    else {
        return Ok(None);
    };
    let [r0, r1] = &s.rims;
    let Some((at, sides, _)) = sides_at(s.lines, s.c2, [r0, r1], s.tol) else {
        return Ok(None);
    };
    let Some(back) = setbacks(c, s.rd.faces, [sides[0].along, sides[1].along]) else {
        return Ok(None);
    };
    let Some(past) = chord_past(&sides, at, back, s.tol) else {
        return Ok(None);
    };
    let (off, passed) = if past.off == 0 {
        (s.rd.faces[0], back[0])
    } else {
        (s.rd.faces[1], back[1])
    };
    // (at an outer far edge every chamfer rolls past, as asked: nothing to say)
    let Some(far) = far_of(body, off, past.rim, &s.sect, s.spine, s.tol) else {
        return Ok(None);
    };
    if crate::plan::convex(body, far, distance.mm(), budget, stop).map_err(InsertError::Plan)?
        || cut_under(body, opts, far, distance.mm(), budget, stop)?
    {
        return Ok(None);
    }
    Ok(Some((e, distance.mm() * past.at / passed)))
}

/// The keep-edge blend of `plan`, where it is one (module docs) and the edge kept is a foot, or
/// is not, as `foot` asks; `None` leaves the plan to the routed path (rolled past).
///
/// # Errors
///
/// [`InsertError::KeptEdge`] where the decided round's region or its Boolean does not finish;
/// a spent budget or a stop.
pub(crate) fn keep(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    foot: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Kept>, InsertError> {
    let t = match settled(body, plan, asks, opts, budget, cx)? {
        Some(Settled::Kept { touch, .. }) => *touch,
        Some(Settled::Past { edge, far, by }) => {
            // said once, where that kind of far edge is asked for
            let scale =
                lone_cut(body, plan, asks, budget, cx.stop)?.map_or(0.0, |(_, cut)| cut.scale());
            let outer = crate::plan::convex(body, far, scale, budget, cx.stop);
            if foot == outer.map_err(InsertError::Plan)? {
                return Ok(None);
            }
            if matches!(by, PastBy::Untold) {
                cx.scratch.rest_on(Owed::NetPlaneUntold);
            }
            rolled_past(edge, cx);
            return Ok(None);
        }
        None => {
            cx.stop.check()?;
            return Ok(None);
        }
    };
    let (e, r) = (t.edge, t.r);
    if foot == crate::plan::convex(body, t.far, r, budget, cx.stop).map_err(InsertError::Plan)? {
        return Ok(None);
    }
    // a round kept on an outer edge may run over a wall's foot (row PF8174, nets with promotion off); one
    // that rests on a foot stops there, as on exact faces ([`crate::insert`] asks for it first)
    if !foot {
        crate::insert::kept_over_foot(body, plan, asks, (e, &t.nets), budget, cx)?;
    }
    cut_out(body, (body, None), &t, budget, cx).map(Some)
}

/// The ball of `plan`'s lone round that keeps an outer far edge ([`decided`], [`keep`]), for a request of
/// several edges that cuts it with others ([`crate::kept_first`]); `None` where the round rolls past,
/// or ends on a wall's foot. What is read owes what [`keep`]'s reading does.
///
/// # Errors
///
/// The refusals of [`decided`] and of a round over a wall's foot; a spent budget or a stop.
pub(crate) fn outer_kept(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Box<Touch>>, InsertError> {
    let convex = |far: EdgeId, size: f64, budget: &mut Budget, stop: &Stop| {
        crate::plan::convex(body, far, size, budget, stop).map_err(InsertError::Plan)
    };
    match settled(body, plan, asks, opts, budget, cx)? {
        Some(Settled::Kept { touch: t, .. }) => {
            if !convex(t.far, t.r, budget, cx.stop)? {
                return Ok(None);
            }
            crate::insert::kept_over_foot(body, plan, asks, (t.edge, &t.nets), budget, cx)?;
            Ok(Some(t))
        }
        Some(Settled::Past {
            far,
            by: PastBy::Untold,
            ..
        }) => {
            let size =
                lone_cut(body, plan, asks, budget, cx.stop)?.map_or(0.0, |(_, cut)| cut.scale());
            if convex(far, size, budget, cx.stop)? {
                cx.scratch.rest_on(Owed::NetPlaneUntold);
            }
            Ok(None)
        }
        _ => {
            cx.stop.check()?;
            Ok(None)
        }
    }
}

/// The lone blend of `asks` as wide as the bar it goes round, to the resolution, with a boss's foot on
/// the bar's axis as the far edge of the end's flat (row `PF9277`): the ball touching the wall stands
/// still on the axis, so no plan has a station of it, and none is needed to read that it keeps the
/// foot ([`touch`]). A chamfer as wide is the same. `None` where the blend is no such one.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn still(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Still>, InsertError> {
    let [ask] = asks else { return Ok(None) };
    let &[edge] = ask.edges.as_slice() else {
        return Ok(None);
    };
    let cut = match (&ask.size, ask.section) {
        (crate::Size::Radius(r), Section::Circle) => Cut::Ball(r.mm()),
        (crate::Size::Chamfer(c @ Chamfer::Equal(_)), Section::Chord) => Cut::Chord(*c),
        _ => return Ok(None),
    };
    let zone = body.resolution().zone().mm();
    let as_wide = match body.edge(edge).map(scx_brep::Edge::shape) {
        Some(EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        }) => (c.radius().mm() - cut.scale()).abs() <= zone,
        _ => false,
    };
    if !as_wide || opts.edge_overflow != EdgeOverflow::KeepEdges || opts.wall_foot != WallFoot::Stop
    {
        return Ok(None);
    }
    budget.charge(1)?;
    if crate::plan::character(body, edge, cut.scale(), budget, stop).map_err(InsertError::Plan)?
        != crate::plan::Character::Sharp(Bend::Convex)
    {
        return Ok(None);
    }
    Ok(match touch(body, None, edge, cut, false, budget, stop)? {
        Some(Taken::Kept(touch)) => Some(Still(touch)),
        _ => None,
    })
}

/// A blend that keeps a foot with its ball standing still ([`still`]).
pub(crate) struct Still(Box<Touch>);

impl Still {
    /// The pick, as it keeps its foot.
    pub(crate) fn pick(&self) -> KeptPick {
        KeptPick::of(&self.0)
    }

    /// The blend, built.
    ///
    /// # Errors
    ///
    /// As [`keep`]'s.
    pub(crate) fn built(
        &self,
        body: &Brep,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Kept, InsertError> {
        cut_out(body, (body, None), &self.0, budget, cx)
    }
}

/// `at` less the region of the blend `t`, read on `body`, which keeps a far edge: `at` is `body`, or what
/// the edits given made of it (other kept rounds of the request cut first, row `PF7336`). The strip and the
/// Booleans are on `budget`.
///
/// # Errors
///
/// As [`keep`]'s.
pub(crate) fn cut_out(
    body: &Brep,
    (at, so_far): (&Brep, Option<&scx_brep::Changes>),
    t: &Touch,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Kept, InsertError> {
    let (e, r) = (t.edge, t.r);
    let res = cx.doc.resolution();
    let unmade = || InsertError::KeptEdge {
        chain: 0,
        cause: CreaseError::NoRound,
    };
    let built = region(body, (at, so_far), t, res, budget, cx)?;
    let def_res = Resolution::new(res.approx() * 2.0).ok_or_else(unmade)?;
    let (done, changes, rounds, round) = built;
    // what the Boolean states of the edges it made is of the planes the faces were read as
    let done = if t.carried > 0.0 {
        crate::carried_end::restated(done, &changes, t.carried, None, *cx.doc).ok_or(
            InsertError::KeptEdge {
                chain: 0,
                cause: CreaseError::NoRound,
            },
        )?
    } else {
        done
    };
    // a region that opened other air (a closed hollow, or past a sealed cavity's walls):
    // refused as the room check refuses a round built on its faces (row PF5554)
    if let Some(refused) = crate::room::opened(body, (at, so_far), (e, 0), Some(r), &done, &changes)
    {
        return Err(refused);
    }
    let blend = if t.chord {
        MadeBlend::Rolled(chord_blend(body, t, def_res).ok_or_else(unmade)?)
    } else {
        let (support, _) = crate::on_edge::kept_support(t, def_res).ok_or_else(unmade)?;
        let Some(EdgeShape::Curve { curve, .. }) = body.edge(t.far).map(scx_brep::Edge::shape)
        else {
            return Err(unmade());
        };
        MadeBlend::OnEdge(EdgeRoll {
            support,
            rim: t.far,
            rim_curve: curve.clone(),
            spine: t.spine.clone(),
            size: Size::Constant(Length::from_mm(r)),
            section: Section::Circle,
            round: Some(round),
        })
    };
    let made: Vec<MadeFace> = changes
        .faces
        .created
        .iter()
        .filter(|(face, _)| rounds.contains(face))
        .map(|(face, _)| MadeFace {
            wedge: None,
            face: *face,
            edge: e,
            chain: 0,
            ask: 0,
            blend: blend.clone(),
        })
        .collect();
    if made.is_empty() {
        return Err(unmade());
    }
    if t.past_both {
        rolled_past(e, cx);
    }
    // the distance along the face passed is not the one asked: said, with the edge it stops at
    if t.chord {
        cx.scratch.note_warning(Warning {
            entity: Entity::Edge(e),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::DistanceStopsAtEdge { edge: t.far },
            },
        });
    }
    Ok((done, changes, made, Vec::new()))
}

/// The definition of a chamfer kept at a face's far edge (row `PF7858`): the chamfer of two
/// distances between the kept face and the one it passes, its rail there that edge.
fn chord_blend(body: &Brep, t: &Touch, res: Resolution) -> Option<Blend> {
    let (kept, _) = crate::on_edge::kept_support(t, res)?;
    let on = body.face(t.off)?.surface();
    let (off, _) = crate::on_edge::support_at(t, on, t.off_side?, t.q, res)?;
    Blend::new(
        [kept, off],
        t.spine.clone(),
        Size::Setbacks([t.f, t.q].map(|x| Length::from_mm(x.distance(t.p)))),
        Section::Chord,
    )
    .ok()
}

/// The rolled-past round of `plan` on an open circular arc (row `PF5931`, module docs:
/// **Rolled past**), where it is one; `None` leaves the plan to the routed path.
///
/// # Errors
///
/// [`InsertError::Crease`] where the region or its Boolean does not finish; a spent budget or
/// a stop.
pub(crate) fn roll_past(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Kept>, InsertError> {
    let Some((e, r)) = lone(body, plan, asks, budget, cx.stop)? else {
        return Ok(None);
    };
    // an open circular arc only, before any charge (a closed rim keeps its own route)
    let open_arc = body.edge(e).is_some_and(|x| {
        x.start().id() != x.end().id()
            && matches!(
                x.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
    });
    if !open_arc {
        return Ok(None);
    }
    budget.charge(1)?;
    let Some(t) = rolled(body, plan, e, r, opts.edge_overflow, budget, cx.stop)? else {
        cx.stop.check()?;
        return Ok(None);
    };
    let res = cx.doc.resolution();
    let refused = |cause: CreaseError| InsertError::Crease { chain: 0, cause };
    let (done, changes, rounds, _) = region(body, (body, None), &t, res, budget, cx)?;
    if let Some(refused) = crate::room::opened(body, (body, None), (e, 0), Some(r), &done, &changes)
    {
        return Err(refused);
    }
    let def_res = Resolution::new(res.approx() * 2.0).ok_or(InsertError::Full)?;
    let blend = rolled_blend(body, &t, def_res).ok_or_else(|| refused(CreaseError::NoRound))?;
    let made: Vec<MadeFace> = changes
        .faces
        .created
        .iter()
        .filter(|(face, _)| rounds.contains(face))
        .map(|(face, _)| MadeFace {
            wedge: None,
            face: *face,
            edge: e,
            chain: 0,
            ask: 0,
            blend: MadeBlend::Rolled(blend.clone()),
        })
        .collect();
    if made.is_empty() {
        return Err(refused(CreaseError::NoRound));
    }
    // asked to keep the far edge, the round rolled past it: the pick is named (row `PF5959`)
    if opts.edge_overflow == EdgeOverflow::KeepEdges {
        rolled_past(e, cx);
    }
    Ok(Some((done, changes, made, Vec::new())))
}

/// Notes that the round of edge `e`, asked to keep the far edge, rolls past it.
fn rolled_past(e: EdgeId, cx: &mut Cx<'_>) {
    cx.scratch.note_warning(Warning {
        entity: Entity::Edge(e),
        kind: WarningKind::PickNotHonoured {
            why: NotHonoured::EdgeRolledPast,
        },
    });
}

/// The rolled-past round's definition (row `PF5931`): the ball rolling between the kept face
/// and the face it rolls off, both continued, its rails the circles of its feet `F` and `W`.
fn rolled_blend(body: &Brep, t: &Touch, res: Resolution) -> Option<Blend> {
    let Curve::Circle(c) = &t.spine else {
        return None;
    };
    let (kept, _) = crate::on_edge::kept_support(t, res)?;
    let s_off = body.face(t.off)?.surface().clone();
    let a: Vec3 = t.sect.frame.y().into();
    let o = t.sect.frame.origin();
    let x0: Vec3 = c.frame().x().into();
    let RolledPast { w, off_side, .. } = t.rolled?;
    let fr = Frame::new(o + a * w.y, a, x0)?;
    let rail = Curve::Circle(scx_curve::Circle::new(fr, Length::from_mm(w.x), c.sense()).ok()?);
    let off = Support::new(
        Arc::new(s_off.clone()),
        off_side,
        pcurve_of(&rail, &s_off, t.over, res).ok()?,
    );
    Blend::new(
        [kept, off],
        t.spine.clone(),
        Size::Constant(Length::from_mm(t.r)),
        Section::Circle,
    )
    .ok()
}

/// A lone round's section, read for both overflow laws (module docs): the edge, its faces'
/// lines and the ball's centre on their continuations, and each face's rims.
struct Setup {
    tol: f64,
    closed: bool,
    ends: Vec<FaceId>,
    /// At each end of a straight edge, the plane the round ends on in place of a curved end
    /// face: the ledge's point and its normal into the round
    /// ([`crate::free_cap::ledge_plane`]).
    ledges: [Option<(Point3, Vec3)>; 2],
    /// Whether an end stands on a curved face no plane is read for, so that no region is cut there: it
    /// runs past both ends ([`open_ends`]), or the far edge is not kept.
    uncut: bool,
    spine: Spine,
    spine_curve: Curve,
    over: Extent1d,
    rd: crate::chain::Reading,
    sides: [Side; 2],
    sect: Sect,
    p: Point2,
    lines: [Line2; 2],
    offsets: [f64; 2],
    cylinder: [Option<f64>; 2],
    /// How far the two faces' own nets are from the planes the region is swept on, together;
    /// infinite where one is not enclosed.
    read: f64,
    c2: Point2,
    ends3: [Point3; 2],
    rims: [Vec<Point2>; 2],
    /// Those of `rims` that run as far as the picked edge.
    whole: [Vec<Point2>; 2],
    /// The nets among the round's two faces and its ends, each with how it stands to the plane
    /// its own corners span, which the section is read on (row `PF7782`).
    nets: Vec<(FaceId, OwnPlane)>,
}

/// [`crate::carried_end::departs`] of `face`, infinite where its net is not enclosed.
fn stands_off(body: &Brep, face: FaceId, at: Point3, n: Vec3) -> f64 {
    let f = body.face(face);
    f.and_then(|f| crate::carried_end::departs(f, at, n))
        .unwrap_or(f64::INFINITY)
}

/// The outward unit normal of face `f` at its vertex `v` at `p`; `None` where it is not read there, as at a
/// net's vertex whose two trims end apart or that a crease passes ([`crate::corner::net_normal_at`]).
pub(crate) fn outward_at(body: &Brep, f: FaceId, (v, p): (VertexId, Point3)) -> Option<Vec3> {
    let face = body.face(f)?;
    if !matches!(face.surface(), Surface::Nurbs(_)) {
        return crate::cliff::outward_at(body, f, p);
    }
    let natural = crate::corner::net_normal_at(face, face.surface(), v)?;
    crate::chain::outward(body, f, natural)
}

/// The section of the round of radius `r` on convex edge `e` where the outline reads one
/// (module docs: **Decided**, **Open arcs**); `None` where it does not.
///
/// # Errors
///
/// A spent budget or a stop.
fn setup(
    body: &Brep,
    plan: Option<&Plan>,
    e: EdgeId,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Setup>, InsertError> {
    // the body's tolerance, as the pin's `target.tolerance()`
    let tol = body.resolution().zone().mm();
    let Some(ed) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(None);
    };
    let (vs, ve) = (ed.start().id(), ed.end().id());
    let closed = vs == ve;
    let faces = faces_of(body, e);
    let [fa, fb] = faces.as_slice() else {
        return Ok(None);
    };
    // the round's ends are cut by planes, as the cliff overflow's are: every other face at the
    // edge's ends is planar; here one such face at each end of an open edge (a vertex of
    // three edges), the end the region is cut by. An open arc's ends are one face of any
    // surface instead (row `PF4981`, module docs: **Open arcs**): its region is turned whole
    // and that face cuts it.
    let arc = matches!(curve, Curve::Circle(_));
    let mut ends: Vec<FaceId> = Vec::new();
    let mut ledges = [None, None];
    let mut uncut = false;
    let mut nets: Vec<(FaceId, OwnPlane)> = Vec::new();
    // how near its plane a net is held: half the zone the section is read to
    let held = body.resolution().approx().mm();
    let chord = ed.end().point() - ed.start().point();
    if !closed {
        let at = [(ed.start(), chord), (ed.end(), -chord)];
        for ((v, ledge), (vertex, inward)) in [vs, ve].into_iter().zip(&mut ledges).zip(at) {
            let others: Vec<FaceId> = faces_at(body, v)
                .into_iter()
                .filter(|f| f != fa && f != fb)
                .collect();
            let square = !arc && crate::side_trim::runs_on(body, e, v);
            let g = match others.as_slice() {
                [g] => g,
                // the picked edge stored in pieces, its own two faces going on past the vertex
                [] if square && plan.is_some_and(Plan::stops) => fa,
                _ => return Ok(None),
            };
            // the edge runs on smoothly past its end: the round ends there on its whole section, square to
            // the edge, whatever the side past it does (rows PF9250, PF9187; Brett D166). On that
            // side's plane it would run on over a side turned in, and pass the edge's other end beside one
            // turned out
            if square {
                *ledge = Some((vertex.point(), inward));
            } else if !arc
                && !matches!(
                    body.face(*g).map(scx_brep::Face::surface),
                    Some(Surface::Plane(_))
                )
            {
                // a curved end face the round ends beside, on the plane tangent to it
                // through the vertex (rows PF6133, PF6378): cut by that plane, as the free
                // cap and the crease trim cut a round there, so the end is one law whether
                // the round fits its face or keeps the far edge
                let own = crate::own_plane::of_net(body, *g, vertex.point(), None, inward, held);
                let on = |own: &OwnPlane| matches!(own, OwnPlane::On { .. });
                if !own.as_ref().is_some_and(on) {
                    *ledge = plan.and_then(|plan| crate::free_cap::ledge_plane(body, plan, v, e));
                }
                // a net end: the plane its own corners span through the vertex (row PF7782)
                if ledge.is_none()
                    && let Some(own) = own
                    && !matches!(own, OwnPlane::Off { .. })
                {
                    *ledge = Some(own.plane());
                    nets.push((*g, own));
                }
                uncut |= ledge.is_none();
            }
            ends.push(*g);
        }
        if arc && !matches!(ends.as_slice(), [g0, g1] if g0 == g1) {
            return Ok(None);
        }
    }
    // the section at the edge's start: straight (a line edge) or turned (a circle, closed or
    // an open arc turned whole)
    let p3 = ed.start().point();
    let (spine, spine_curve, over) = if let Curve::Circle(c) = curve {
        let (o, a): (Point3, Vec3) = (c.frame().origin(), c.frame().z().into());
        (Spine::Turned { o, a }, curve.clone(), *interval)
    } else {
        let Some((l, [_, p_end])) = line_edge(body, e) else {
            return Ok(None);
        };
        let Some(du) = unit(&l) else {
            return Ok(None);
        };
        let length = (p_end - p3).dot(du);
        let over = match curve {
            Curve::Line(_) => Some(*interval),
            _ => Extent1d::new(0.0, length).filter(|x| x.length() > 0.0),
        };
        let (Some(over), Ok(line)) = (over, Line::new(p3, du)) else {
            return Ok(None);
        };
        let spine_curve = match curve {
            Curve::Line(_) => curve.clone(),
            _ => Curve::Line(line),
        };
        (Spine::Straight { du }, spine_curve, over)
    };
    let Ok(mut rd) = read(body, e, interval.min(), budget, stop) else {
        return Ok(None);
    };
    let Ok((sides, _)) = decide_sides(body, e, &rd, r) else {
        return Ok(None);
    };
    // a net along a straight edge: the section is read on the plane the edge and the face's own
    // corners span, whatever the net's normal at the edge's start (row PF7782); a net whose
    // corners span no plane has no section here, and the outline does not take the round
    if let Spine::Straight { du } = spine {
        for (face, n) in rd.faces.iter().zip(&mut rd.n) {
            if !matches!(
                body.face(*face).map(scx_brep::Face::surface),
                Some(Surface::Nurbs(_))
            ) {
                continue;
            }
            let Some(own) = crate::own_plane::of_net(body, *face, p3, Some(du), *n, held) else {
                return Ok(None);
            };
            *n = own.plane().1;
            nets.push((*face, own));
        }
    }
    let sect = match spine {
        Spine::Straight { du } => {
            let x = rd.n[0] - du * rd.n[0].dot(du);
            let Some(frame) = Frame::new(p3, du, x) else {
                return Ok(None);
            };
            Sect {
                frame,
                circle: false,
            }
        }
        Spine::Turned { o, a } => {
            let d = p3 - o;
            let Some(radial) = (d - a * d.dot(a)).normalized() else {
                return Ok(None);
            };
            let Some(frame) = Frame::new(o, radial.cross(a), *radial) else {
                return Ok(None);
            };
            Sect {
                frame,
                circle: true,
            }
        }
    };
    // each face's line in the section: a plane along the edge (straight), a plane square to
    // the axis or a coaxial cylinder (turned)
    let p = sect.flat(rd.p);
    let mut lines = [Line2 {
        n: Vec2::new(0.0, 0.0),
        c: 0.0,
    }; 2];
    let mut offsets = [0.0; 2];
    let mut cylinder = [None, None];
    let mut off_own: f64 = 0.0;
    for (k, ((face, n), side)) in rd.faces.iter().zip(rd.n).zip(sides).enumerate() {
        let Some(s) = body.face(*face).map(scx_brep::Face::surface) else {
            return Ok(None);
        };
        let Some(n) = n.normalized().map(|x| *x) else {
            return Ok(None);
        };
        let takes = match (spine, s) {
            (Spine::Straight { du }, Surface::Plane(_) | Surface::Nurbs(_)) => {
                n.dot(du).abs() <= DIR_TOL
            }
            (Spine::Turned { a, .. }, Surface::Plane(_)) => n.cross(a).length() <= DIR_TOL,
            (Spine::Turned { o, a }, Surface::Cylinder(cy)) => {
                let za: Vec3 = cy.frame().z().into();
                let d = cy.frame().origin() - o;
                let coaxial = za.cross(a).length() <= DIR_TOL && (d - a * d.dot(a)).length() <= tol;
                if coaxial && let Some(c) = cylinder.get_mut(k) {
                    *c = Some(cy.radius().mm());
                }
                coaxial
            }
            _ => false,
        };
        if !takes {
            return Ok(None);
        }
        let n2 = sect.vec(n);
        let Some(n2) = Vec2::new(n2.x, n2.y).normalized().map(|x| *x) else {
            return Ok(None);
        };
        // a net's own distance is from the plane the region is swept on, along the edge
        // (row PF7157)
        if let Spine::Straight { .. } = spine {
            let (x, y): (Vec3, Vec3) = (sect.frame.x().into(), sect.frame.y().into());
            off_own += stands_off(body, *face, sect.lift(p), x * n2.x + y * n2.y);
        }
        let d = side.sign() * r;
        if let (Some(l), Some(o)) = (lines.get_mut(k), offsets.get_mut(k)) {
            *l = Line2 {
                n: n2,
                c: n2.dot(p.to_vec()),
            };
            *o = d;
        }
    }
    // the ball's centre on the faces' continuations: where their offsets' lines meet
    let shifted = |l: Line2, n: Vec3, d: f64| Line2 {
        n: l.n,
        c: l.n.dot(sect.flat(rd.p + n * d).to_vec()),
    };
    let [l0, l1] = lines;
    let [d0, d1] = offsets;
    let Some(c2) = shifted(l0, rd.n[0], d0).meet(&shifted(l1, rd.n[1], d1)) else {
        return Ok(None);
    };
    let ends3 = [ed.start().point(), ed.end().point()];
    let mut rims = [Vec::new(), Vec::new()];
    let mut whole = [Vec::new(), Vec::new()];
    for ((slot, whole), face) in rims.iter_mut().zip(&mut whole).zip(rd.faces) {
        let found = rims_of_face(body, e, ends3, face, spine, &sect, r, tol, budget, stop)?;
        whole.extend(found.iter().filter(|x| x.2).map(|x| x.1));
        *slot = found.into_iter().map(|x| x.1).collect();
    }
    Ok(Some(Setup {
        tol,
        closed,
        ends,
        ledges,
        uncut,
        spine,
        spine_curve,
        over,
        rd,
        sides,
        sect,
        p,
        lines,
        offsets,
        cylinder,
        read: off_own,
        c2,
        ends3,
        rims,
        whole,
        nets,
    }))
}

/// The foot kept by a blend wider than both its faces ([`foot_and_top`]).
struct FootAndTop {
    /// The side kept, the foot, the ball's centre and where it touches the kept face's plane past that
    /// face's far edge (a chamfer's second is that place too).
    at: (usize, Point2, Point2, Point2),
    wall: UsedUp,
}

/// The blend `cut` that passes the rims of both its faces, one a wall's foot and the other an outer edge
/// (row `PF14278`, Brett's D134): it keeps the foot and goes on past the outer edge as if that face ran on.
/// A chamfer then runs from its own distance along that face to the foot, a round is the ball that touches
/// the face's plane and passes through the foot. Both are what the blend just as wide as the face makes,
/// carried on, so the body does not jump where the width passes the face's. `None` for any other blend, or
/// where the wall beyond that edge is not one the cut is read on ([`topped`]).
///
/// # Errors
///
/// A spent budget or a stop.
// perf: two edges' convexity, only for a blend that passes a rim on both faces
fn foot_and_top(
    body: &Brep,
    s: &Setup,
    cut: Cut,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FootAndTop>, InsertError> {
    let r = cut.scale();
    let [r0, r1] = &s.rims;
    let Some((e, sides, _)) = sides_at(s.lines, s.c2, [r0, r1], s.tol) else {
        return Ok(None);
    };
    let back = match cut {
        Cut::Width(_) => return Ok(None),
        // the ball that keeps the foot may still rest on the other face ([`decide`])
        Cut::Ball(_) => {
            let [w0, w1] = &s.whole;
            let kept = |rims| decide(s.lines, s.c2, r, rims, s.tol).is_some();
            if kept([r0, r1]) || kept([w0, w1]) {
                return Ok(None);
            }
            s.lines.map(|l| l.foot(s.c2).distance(e))
        }
        Cut::Chord(c) => match setbacks(c, s.rd.faces, [sides[0].along, sides[1].along]) {
            Some(back) => back,
            None => return Ok(None),
        },
    };
    let Some((off, top)) = foot_of_two(body, s, &sides, (back, r), budget, stop)? else {
        return Ok(None);
    };
    let kk = 1 - off;
    let (Some(leave), Some(side), Some(&face), Some(&far)) = (
        sides.get(off),
        sides.get(kk),
        s.rd.faces.get(kk),
        back.get(kk),
    ) else {
        return Ok(None);
    };
    let (Some((q, _)), Some((t, _))) = (leave.rim, side.rim) else {
        return Ok(None);
    };
    let (c, f, ball) = if matches!(cut, Cut::Chord(_)) {
        let f = e + side.along * far;
        (f, f, None)
    } else {
        let on = SideAt { rim: None, ..*side };
        let Some(c) = tangent_through_rim(&on, leave, q, e, s.c2, r, s.tol) else {
            return Ok(None);
        };
        (c, on.line.foot(c), Some((c, r)))
    };
    Ok(
        topped(body, s, (face, top), [t, f, q], ball).map(|wall| FootAndTop {
            at: (kk, q, c, f),
            wall,
        }),
    )
}

/// The ball of the round of radius `r` on convex edge `e` touching a rim, where the pin's
/// outline takes it (module docs: **Decided**), as the edge roll's touch; `None` where it does
/// not. `promotes` ([`Cx::promotes`]) is whether a NURBS end face may cut the strip as its
/// plane ([`crate::on_edge::end_cut`]).
///
/// # Errors
///
/// [`RollWhy::FarEdge`] naming the rim where the ball is decided along a straight edge and the nets
/// among its faces and ends are together farther from their planes than the body's resolution;
/// a spent budget or a stop.
fn touch(
    body: &Brep,
    plan: Option<&Plan>,
    e: EdgeId,
    cut: Cut,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Taken>, InsertError> {
    let r = cut.scale();
    let Some(read) = setup(body, plan, e, r, budget, stop)? else {
        return Ok(None);
    };
    // a blend wider than both its faces, one of which ends at a foot: the foot is kept and the other
    // face, used up, rolled past (row PF14278)
    let used_up = foot_and_top(body, &read, cut, budget, stop)?;
    let Setup {
        tol,
        closed,
        ends,
        ledges,
        uncut,
        spine,
        spine_curve,
        over,
        rd,
        sides,
        sect,
        p,
        lines,
        offsets,
        cylinder,
        read,
        c2,
        ends3,
        rims,
        whole,
        mut nets,
    } = read;
    // a net end wall whose turn from the edge is not read
    let mut unread = None;
    let [r0, r1] = &rims;
    // the ball held on one far edge has passed the other's
    let mut past_both = false;
    // the side kept, the rim on the other, the ball's centre and the foot on the side kept (a
    // chamfer has no ball: its foot stands in for the centre)
    // (a chamfer keeps a foot only, module docs)
    let mut foot_only = matches!(cut, Cut::Chord(_));
    let (kk, q, c, f) = match cut {
        _ if let Some(x) = &used_up => x.at,
        // read as its ball before it comes here ([`decided`])
        Cut::Width(_) => return Ok(None),
        Cut::Ball(_) => {
            // however little past the side: a foot and an outer edge are kept alike (row PF8630)
            let mut outline = decide(lines, c2, r, [r0, r1], tol);
            if outline.is_none() {
                // no one ball keeps an edge and fits the other face. Where that face's far edge is
                // the shorter one, between sides that lean in, the ball is held on the longer edge and
                // passes the shorter (the pin's body, row PF9311), and says so
                let [w0, w1] = &whole;
                outline = decide(lines, c2, r, [w0, w1], tol);
                past_both = outline.is_some();
            }
            let Some(outline) = outline else {
                // rolled past, and said
                return Ok(first_passed(lines, c2, [r0, r1], tol)
                    .and_then(|(k, q)| far_of(body, *rd.faces.get(k)?, q, &sect, spine, tol))
                    .map(|far| Taken::Past { edge: e, far }));
            };
            let (kk, q) = match outline.touches {
                [Some(q), None] => (1, q),
                [None, Some(q)] => (0, q),
                _ => return Ok(None),
            };
            let Some(line) = lines.get(kk) else {
                return Ok(None);
            };
            let (c, f) = (outline.centre, line.foot(outline.centre));
            let (c, f) = match (spine, cylinder.get(kk)) {
                (Spine::Turned { .. }, Some(Some(_))) => still_ball(c, f, q, tol).unwrap_or((c, f)),
                _ => (c, f),
            };
            (kk, q, c, f)
        }
        Cut::Chord(chamfer) => {
            let Some((at, sides, _)) = sides_at(lines, c2, [r0, r1], tol) else {
                return Ok(None);
            };
            let into = [sides[0].along, sides[1].along];
            let Some(past) = setbacks(chamfer, rd.faces, into)
                .and_then(|back| chord_past(&sides, at, back, tol))
            else {
                return Ok(None);
            };
            (1 - past.off, past.rim, past.foot, past.foot)
        }
    };
    let ball = matches!(cut, Cut::Ball(_));
    let mut topped = None;
    let mut read = read;
    if let Some(x) = used_up {
        read += x.wall.off;
        nets.extend(x.wall.net);
        topped = Some(x.wall.topped);
        // (nor does it keep the outer edge, which it says)
        (foot_only, past_both) = (true, true);
    }
    // where the region ends on the kept face: the blend's foot there, or the face's far edge
    let end = topped.map_or(f, |x| x.t);
    let ko = 1 - kk;
    let (Some(&kept), Some(&off), Some(&side_k), Some(&d_off), Some([n_kept, n_off])) = (
        rd.faces.get(kk),
        rd.faces.get(ko),
        sides.get(kk),
        offsets.get(ko),
        rd.n.get(kk).zip(rd.n.get(ko)).map(|(k, o)| [*k, *o]),
    ) else {
        return Ok(None);
    };
    // the flat faces that close a straight edge
    let mut closing = [None, None];
    // and the kept face's edges on them
    let mut closed_by = BTreeSet::new();
    // the contact along a straight edge: a point of it, its direction and the edge's span
    let mut line = None;
    // an edge of the kept face that crosses it, or is not shown clear of it; or a boss in the band
    let (mut crossed, mut left) = (false, false);
    match spine {
        // along a straight edge, the ball's contact line on the kept face stays on that face
        // over the whole edge
        Spine::Straight { du } => {
            let along = |x: Point3| x.to_vec().dot(du);
            let [a0, a1] = ends3.map(along);
            let contact = sect.lift(end);
            let c0 = along(contact);
            let span = [a0.min(a1) - c0, a0.max(a1) - c0];
            // (between curved ends the run past them reads the kept face instead, [`open_ends`])
            closing = closing_sides(body, e, du);
            // no point of the blend is deeper below the kept face than its corners are from the edge
            let reach = (q - p).length().max((end - p).length());
            closed_by = closing_edges(
                body,
                (kept, e),
                (du, n_kept, reach),
                &closing,
                tol,
                budget,
                stop,
            )?;
            let stands = |ends_there: bool, budget: &mut Budget| {
                contact_on_face(
                    body,
                    kept,
                    (e, r),
                    (contact, du),
                    span,
                    (ends_there, &closed_by),
                    tol,
                    budget,
                    stop,
                )
            };
            let mut beside = stands(!ball || topped.is_some(), budget)?;
            // a round that keeps a foot may use its kept face up exactly, as a chamfer may (row PF14278)
            let on_rim = |rims: &Vec<Point2>| rims.iter().any(|x| x.distance(f) <= tol);
            if beside == Beside::Crossed
                && ball
                && topped.is_none()
                && rims.get(kk).is_some_and(on_rim)
                && let Some(far) = far_of(body, off, q, &sect, spine, tol)
                && !crate::plan::convex(body, far, r, budget, stop).map_err(InsertError::Plan)?
            {
                beside = stands(true, budget)?;
            }
            match beside {
                Beside::Clear => {}
                Beside::Left if !uncut => return Ok(None),
                Beside::Left => left = true,
                Beside::Crossed => crossed = true,
            }
            line = Some((contact, du, span));
        }
        // the round's arc from `F` to `Q` turned about the axis clear of it, its ball's centre
        // off it (row `PF6105`, the edge roll's fold test): a ring torus's ball never reaches
        // the axis, a spindle torus's does only past the round's own arc, which is then a
        // band of its apple (the pin asks for a ring torus here and rolls a spindle round past
        // instead, docs/12 `pin-keep-edges-spindle-rolls-past`)
        Spine::Turned { .. } if ball => {
            // (a ball whose centre is on the axis turns into itself: a band of a sphere, row PF9277)
            #[allow(clippy::float_cmp)] // set, not computed ([`still_ball`])
            let still = c.x == 0.0;
            if !(still || c.x > tol) || crate::on_edge::folds(c, f, q, r, tol) {
                return Ok(None);
            }
        }
        // a chamfer's cone keeps off the axis
        Spine::Turned { .. } => {
            if !(end.x > tol && q.x > tol) {
                return Ok(None);
            }
        }
    }
    // the foot's circle on a kept wall stays on it (on a kept flat face it is read below)
    if let Spine::Turned { o, a } = spine
        && matches!(cylinder.get(kk), Some(Some(_)))
        && !wall_holds(body, (e, kept), &ends, (o, a), [p.y, f.y], tol)
    {
        return Ok(None);
    }
    // the surface tangent to the ball along the rim turns the face's normal by less than a
    // right angle (the support's normal at the rim takes the same offset to the centre)
    let to = (c - q) * (1.0 / d_off);
    let want = {
        let (x, y): (Vec3, Vec3) = (sect.frame.x().into(), sect.frame.y().into());
        x * to.x + y * to.y
    };
    let turn = n_off.dot(want);
    if ball && (turn.is_nan() || turn <= 0.0) {
        return Ok(None);
    }
    if let (Spine::Turned { .. }, true) = (spine, ball) {
        // the wall's cylinder leaned into the cone through the rim along the line square to
        // `to` (the pin's `tangent_along_rim`): only a cylinder wall, the line not square to
        // the axis, and the cone's radius kept over the wall's height
        if let Some(Some(big)) = cylinder.get(ko) {
            let along = to.perp();
            if along.y.is_nan() || along.y.abs() <= EFF_ZERO {
                return Ok(None);
            }
            let slope = along.x / along.y;
            for h in [p.y, q.y] {
                let leaned = big + slope * (h - q.y);
                if leaned.is_nan() || leaned <= EFF_ZERO {
                    return Ok(None);
                }
            }
        } else {
            // the flat face the narrow one, a ring round a boss's foot (row PF7858): the wall
            // kept; past an outer edge of it the pin's round rolls, as does this
            foot_only = true;
        }
    }
    let Some(far) = far_of(body, off, q, &sect, spine, tol) else {
        return Ok(None);
    };
    let foot = !crate::plan::convex(body, far, r, budget, stop).map_err(InsertError::Plan)?;
    // a blend wide enough clears a tapering face altogether: it keeps no foot across it
    if foot
        && !uncut
        && let Some((contact, du, span)) = line
        && !stretch_in_face(
            body,
            (kept, e),
            (contact, du),
            span,
            false,
            tol,
            budget,
            stop,
        )?
    {
        return Ok(None);
    }
    if foot_only && !foot {
        return Ok(None);
    }
    // past a foot the blend rolls, and says so ([`feet_passed`])
    if foot && !uncut && line.is_some() && (crossed || !outline_straight(body, kept, tol)) {
        return Ok(None);
    }
    // no ball is kept over the whole edge: rolled past, and said (row PF9623)
    if crossed && !uncut {
        return Ok(Some(Taken::Past { edge: e, far }));
    }
    // nor where the kept face ends before the line its ball would rest on and no far edge there was read as passed
    // (`past_both` is one that was, and says so)
    if !foot
        && !uncut
        && !past_both
        && let Some((contact, du, span)) = line
        && !rests_on(
            body,
            (kept, e),
            (contact, du),
            span,
            &closed_by,
            tol,
            budget,
            stop,
        )?
    {
        return Ok(Some(Taken::Past { edge: e, far }));
    }
    let Some(onto) = faces_of(body, far).into_iter().find(|g| *g != off) else {
        return Ok(None);
    };
    let turn = if let (Spine::Turned { o, a }, false) = (spine, closed) {
        let Some(turn) = open_arc_clear(
            body,
            (e, far),
            [kept, off, onto],
            &ends,
            (o, a),
            ([p, end, q], None),
            (c, if ball { r } else { 0.0 }),
            foot,
            tol,
        ) else {
            return Ok(None);
        };
        turn
    } else {
        Turn::Full
    };
    // last, the round being one this takes: the wall a cylinder, so the kept face the plane
    // square to its axis (a chamfer may keep the wall instead, read above)
    if let (Spine::Turned { o, a }, true, None) =
        (spine, closed, cylinder.get(kk).copied().flatten())
    {
        // (the ball that stands still touches the wall: there is a plan)
        let Some(plan) = plan else {
            return Ok(None);
        };
        contact_stays(
            body,
            plan,
            (e, kept),
            (o, a),
            [p, end, q],
            &sect,
            cut,
            budget,
            stop,
        )?;
    }
    let mut run = None;
    let (length, cuts, swept, ended) = match spine {
        Spine::Straight { du } => {
            let length = (ends3[1] - ends3[0]).dot(du);
            if length.is_nan() || length <= tol {
                return Ok(None);
            }
            let rail = line;
            let Ok(line) = Line::new(ends3[0], du) else {
                return Ok(None);
            };
            let mut cuts: Vec<(EndCut, f64)> = Vec::new();
            let mut ended: f64 = 0.0;
            if uncut {
                let strip = open_ends::Strip {
                    corners: [p, end, q].map(|x| sect.lift(x)),
                    du,
                    length,
                };
                run = strip.run(body, (e, far), &ends, [kept, off, onto], tol, budget, stop)?;
                // past an outer edge the round then rolls, and says so as beside a net's end
                if run.is_none() {
                    return Ok((!foot && !left).then_some(Taken::Past { edge: e, far }));
                }
            }
            // (nothing cuts a region that runs past its ends)
            let cut_by = if uncut { &[][..] } else { &ends[..] };
            for (i, ((g, at), ledge)) in cut_by.iter().zip(ends3).zip(ledges).enumerate() {
                let cut = match ledge {
                    Some((o, n)) => crate::on_edge::plane_cut(o, n),
                    None => {
                        crate::on_edge::end_cut(body, *g, at, &line, tol, promotes, budget, stop)?
                    }
                };
                let Some(mut cut) = cut else {
                    return Ok(None);
                };
                // an end net cut by its plane: the round's crossing of it moves along the edge
                // (row PF7157)
                if let Some((at, n)) = ledge
                    && ![kept, off].contains(g)
                    && nets.iter().any(|(f, _)| f == g)
                {
                    ended = ended.max(stands_off(body, *g, at, n) / n.dot(du).abs());
                }
                // the strip lies behind the face where the part ends there, but before it where the
                // edge ends at a wall standing on the face rolled off, which goes on beneath it (a
                // leaning one at a foot kept, row PF7858), or at a side turned out past the edge (row
                // PF9250), never one that covers a station of it and holds neither; a ledge's
                // plane is turned to the strip already
                let into = if (at - ends3[0]).dot(du) > 0.0 {
                    -du
                } else {
                    du
                };
                let v = body.edge(e).and_then(|x| x.ends().get(i).copied());
                // (or at a side the far edge ends on, or that the contact line runs to: the strip lies
                // between the sides, row PF9311)
                let bounds = || {
                    closing.contains(&Some(*g))
                        && ((body.edge(far).into_iter())
                            .flat_map(scx_brep::Edge::ends)
                            .any(|w| faces_at(body, w).contains(g))
                            || rail.is_some_and(|(contact, du, _)| {
                                let other = closing.into_iter().flatten().find(|x| x != g);
                                runs_to(body, (kept, *g, other), (contact, du), at, tol)
                            }))
                };
                let past_end =
                    || bounds() || v.is_some_and(|v| crate::side_trim::clear(body, e, v));
                // (a flat net's plane is turned to the strip whatever the end is, so it is turned back
                // where a flat face would not be: a narrowing window's jamb leaves such a round refused
                // on either, row PF9251). A curved wall is cut by its tangent plane and is not turned
                let net = ledge.is_some()
                    && nets.iter().any(|(f, _)| f == g)
                    && v.is_some_and(|v| !crate::side_trim::runs_on(body, e, v));
                let out = if net {
                    v.and_then(|v| outward_at(body, *g, (v, at)))
                } else {
                    crate::cliff::outward_at(body, *g, at)
                };
                let beside = (ledge.is_none() || net) && (foot || past_end()) != net;
                // (a net whose side is not read is not taken for either)
                if beside && net && out.is_none() {
                    unread = Some(*g);
                }
                if beside && out.is_some_and(|n| n.dot(into) > 0.0) {
                    cut.front = !cut.front;
                }
                cuts.push((cut, (at - ends3[0]).dot(du)));
            }
            let v = [sect.lift(end), sect.lift(q)].map(|x| x - sect.frame.origin());
            // both ends planes square to the edge over the whole section: the region ends on
            // them as swept
            if cuts.iter().all(|(c, _)| c.square(du, v, tol)) {
                cuts.clear();
            }
            let Some(swept) = crate::on_edge::swept_past(&cuts, du, v, tol) else {
                return Ok(None);
            };
            (length, cuts, swept, ended)
        }
        Spine::Turned { .. } => (
            0.0,
            Vec::new(),
            Swept {
                reach: 0.0,
                past: 0.0,
            },
            0.0,
        ),
    };
    if nets
        .iter()
        .any(|(_, own)| matches!(own, OwnPlane::Off { .. }))
    {
        return Ok(Some(Taken::Past { edge: e, far }));
    }
    // the ball is decided on the planes and touches `far`: nets together too far from those to
    // build it on leave it unbuilt, and it is not rolled past that rim instead (row PF7157)
    let carried = read + ended;
    if carried > tol {
        return match plan.map(Plan::overflows) {
            Some([overflow]) => Err(InsertError::Unrolled {
                overflow: Box::new(*overflow),
                why: RollWhy::FarEdge { edge: far },
            }),
            _ => Ok(None),
        };
    }
    // the round kept would end on a plane not known to be its end's (row PF9250)
    if let Some(face) = unread {
        return Err(InsertError::KeptEdge {
            chain: 0,
            cause: CreaseError::SideUnread { face },
        });
    }
    // a net kept is rested on as the plane its corners span, which holds it
    let own = nets.iter().find(|(f, _)| *f == kept).map(|(_, own)| own);
    let kept_as = match own.map(OwnPlane::plane) {
        Some((at, normal)) => crate::own_plane::surface(at, normal),
        None => body.face(kept).map(|f| f.surface().clone()),
    };
    let Some(kept_as) = kept_as else {
        return Ok(None);
    };
    let supports = nets
        .iter()
        .filter(|(f, _)| *f == kept || *f == off)
        .map(|(f, own)| {
            let (at, normal) = own.plane();
            (*f, at, normal)
        })
        .collect();
    let touch = Box::new(Touch {
        edge: e,
        kept,
        kept_as,
        promoted: false,
        carried,
        nets: supports,
        off,
        onto,
        beside: None,
        drawn: Vec::new(),
        drawn_arcs: [None, None],
        far,
        turn,
        sect,
        spine: spine_curve,
        over,
        ends,
        length,
        run,
        cuts,
        reach: swept.reach,
        past: swept.past,
        arc_cuts: [None, None],
        arc_foot: Some(over),
        p,
        f,
        c,
        q,
        rolled: None,
        topped,
        r,
        kept_centre: None,
        past_both,
        kept_side: side_k,
        chord: !ball,
        off_side: sides.get(ko).copied(),
    });
    // whether a net is proved neither on nor off its plane, and all its points tried are on it
    let mut untold = nets.iter().filter_map(|(_, own)| match own {
        OwnPlane::Untold { seen, .. } => Some(*seen),
        OwnPlane::On { .. } | OwnPlane::Off { .. } => None,
    });
    Ok(Some(match untold.next() {
        None => Taken::Kept(touch),
        Some(first) => Taken::Untold(touch, first && untold.all(|seen| seen)),
    }))
}

/// The ball of a round as wide as the bar it goes round, to `tol`, kept at the foot `q` of a boss on
/// the bar's axis (row `PF9277`): its centre `c` is set on the axis and it is the ball that touches the
/// wall all round, at `f`, and passes through `q`. Its centre and that foot, where `c` is within
/// `tol` of the axis `x = 0`.
fn still_ball(c: Point2, f: Point2, q: Point2, tol: f64) -> Option<(Point2, Point2)> {
    let up = f.x * f.x - q.x * q.x;
    (c.x.abs() <= tol && q.x > tol && up > 0.0).then(|| {
        let y = q.y + (c.y - q.y).signum() * up.sqrt();
        (Point2::new(0.0, y), Point2::new(f.x, y))
    })
}

/// How far past the wall the region of a round rolled past by a hair closes, of its radius
/// (row `PF8630`).
const HAIR_PAST: f64 = 1e-3;

/// Whether the circle a chamfer ends on, on the cylinder `kept` about the axis `(o, a)`, stays on
/// that face: no edge of it but the chamfered `e`, its own seams and, for an open arc, those on
/// the faces `ends` it ends at ([`open_arc_clear`] judges them) reaches the heights between the rim
/// and the circle.
fn wall_holds(
    body: &Brep,
    (e, kept): (EdgeId, FaceId),
    ends: &[FaceId],
    axis: (Point3, Vec3),
    [rim, foot]: [f64; 2],
    tol: f64,
) -> bool {
    face_edges(body, kept).into_iter().all(|x| {
        x == e
            || faces_of(body, x).iter().all(|f| *f == kept)
            || faces_of(body, x).iter().any(|f| ends.contains(f))
            || reach(body, x, axis).is_some_and(|[_, _, z0, z1]| {
                if rim >= foot {
                    z1 <= foot + tol
                } else {
                    z0 >= foot - tol
                }
            })
    })
}

/// The rolled-past round of radius `r` on the open circular edge `e` (row `PF5931`, module
/// docs: **Rolled past**): the ball on the faces' continuations, its region `P F (arc) X Q`
/// turned whole, as an open arc's kept round's is. Under [`EdgeOverflow::KeepEdges`] only a
/// round the outline does not take ([`touch`]) rolls past. `None` where it is not one.
///
/// # Errors
///
/// A spent budget or a stop.
fn rolled(
    body: &Brep,
    plan: &Plan,
    e: EdgeId,
    r: f64,
    law: EdgeOverflow,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Touch>, InsertError> {
    let Some(Setup {
        tol,
        closed,
        ends,
        ledges: _,
        uncut: _,
        spine,
        spine_curve,
        over,
        rd,
        sides,
        sect,
        p,
        lines,
        offsets: _,
        cylinder,
        read: _,
        c2,
        ends3: _,
        rims,
        whole: _,
        // (none about an axis)
        nets: _,
    }) = setup(body, Some(plan), e, r, budget, stop)?
    else {
        return Ok(None);
    };
    // an open arc only: a closed rim rolls past in [`crate::overflow`]'s analytic roll
    let (Spine::Turned { o, a }, false) = (spine, closed) else {
        return Ok(None);
    };
    let [r0, r1] = &rims;
    // under KeepEdges, a round the outline takes ([`touch`], the pin's `fillet_outline`
    // whole: its decided ball, clear of the axis, ...) is kept, not rolled past; every other
    // rolls past, as the pin's does once its outline gives the round up (row `PF5959`; a
    // decided ball whose arc stays clear of the axis is taken, a spindle too, row `PF6105`)
    // perf: the outline's reading is taken a second time here (the keep route read it first)
    // (an arc has no end cut, so the promotion setting changes nothing there)
    if law == EdgeOverflow::KeepEdges
        && touch(body, Some(plan), e, Cut::Ball(r), true, budget, stop)?.is_some()
    {
        return Ok(None);
    }
    let Some((pe, [s0, s1], _)) = sides_at(lines, c2, [r0, r1], tol) else {
        return Ok(None);
    };
    // the face rolled off: the one whose rail runs past its nearest rim, exactly one
    let runs_past = |sd: &SideAt| {
        let reach = (sd.line.foot(c2) - pe).dot(sd.along);
        sd.rim.is_some_and(|(_, s)| s < reach - tol)
    };
    let (kk, ko, sk, so) = match [runs_past(&s0), runs_past(&s1)] {
        [true, false] => (1, 0, s1, s0),
        [false, true] => (0, 1, s0, s1),
        _ => return Ok(None),
    };
    let Some((q, _)) = so.rim else {
        return Ok(None);
    };
    // the ball's foot on the kept face lies on it, short of its own rim
    let f = sk.line.foot(c2);
    let sf = (f - pe).dot(sk.along);
    if !(sf > tol && sk.rim.is_none_or(|(_, limit)| sf <= limit + tol)) {
        return Ok(None);
    }
    let (Some(&kept), Some(&off), Some(&kept_side), Some(&off_side), Some(Some(_))) = (
        rd.faces.get(kk),
        rd.faces.get(ko),
        sides.get(kk),
        sides.get(ko),
        cylinder.get(ko),
    ) else {
        return Ok(None);
    };
    let Some(far) = far_of(body, off, q, &sect, spine, tol) else {
        return Ok(None);
    };
    let Some(onto) = faces_of(body, far).into_iter().find(|g| *g != off) else {
        return Ok(None);
    };
    // the face across: a plane square to the axis, its line through Q along the kept face's
    let Some(Surface::Plane(pl)) = body.face(onto).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    let n: Vec3 = pl.frame().z().into();
    if !(n.cross(a).length() <= DIR_TOL) {
        return Ok(None);
    }
    // X: where the ball's arc from F to its foot W on the face rolled off crosses that plane
    let w = so.line.foot(c2);
    let h = q.y - c2.y;
    let s2 = r * r - h * h;
    if !(s2 > tol * r) {
        return Ok(None);
    }
    let between = |x: Point2| {
        let turn = |u: Point2, v: Point2| (u - c2).cross(v - c2);
        let way = turn(f, w);
        turn(f, x) * way >= 0.0 && turn(x, w) * way >= 0.0
    };
    let hits: Vec<Point2> = [
        Point2::new(c2.x + s2.sqrt(), q.y),
        Point2::new(c2.x - s2.sqrt(), q.y),
    ]
    .into_iter()
    .filter(|x| between(*x))
    .collect();
    let [x] = hits.as_slice() else {
        return Ok(None);
    };
    let x = *x;
    // X on the face across, past Q the way the kept face runs from the edge
    let past = (x - q).dot(sk.along);
    // row PF8630: asked to roll past, a radius a hair over the wall leaves the rim by less than
    // the resolution (r 20.0078 past a wall of 20: 1.5e-6). The round is still the rolled one:
    // its region runs on down the arc to its foot `W` on the wall continued, below the face
    // across, and closes a little past the wall ([`RolledPast::past`])
    let hair = law == EdgeOverflow::RollPast && past > 0.0 && past <= tol;
    if !((hair || past > tol) && x.x > tol) {
        return Ok(None);
    }
    // (`W` past the wall is at `W`'s own angle about the centre, so the arc read there is the
    // region's, and nothing else of the part may reach the strip past the wall)
    let past = hair.then(|| (w.x - c2.x).signum() * HAIR_PAST * r);
    // too narrow to build: not this route's
    if past.is_some_and(|d| d.abs() <= 4.0 * tol) {
        return Ok(None);
    }
    let end = past.map_or(x, |d| Point2::new(w.x + d, w.y));
    if !(end.x > tol) {
        return Ok(None);
    }
    // the round a ring, horn or spindle torus (row `PF5959`: a spindle's apple band, the
    // ball's centre circle nearer the axis than the ball: the arc from F, above C, runs away
    // from the axis, so stays off it); a centre on the axis (a sphere) is not turned here
    if !(c2.x > tol) {
        return Ok(None);
    }
    if open_arc_clear(
        body,
        (e, far),
        [kept, off, onto],
        &ends,
        (o, a),
        ([p, f, q], Some(end)),
        (c2, r),
        false,
        tol,
    )
    .is_none()
    {
        return Ok(None);
    }
    let Some(kept_as) = body.face(kept).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    Ok(Some(Touch {
        edge: e,
        kept,
        kept_as,
        promoted: false,
        carried: 0.0,
        nets: Vec::new(),
        off,
        onto,
        beside: None,
        drawn: Vec::new(),
        drawn_arcs: [None, None],
        far,
        turn: Turn::Full,
        sect,
        spine: spine_curve,
        over,
        ends,
        length: 0.0,
        run: None,
        cuts: Vec::new(),
        reach: 0.0,
        past: 0.0,
        arc_cuts: [None, None],
        arc_foot: Some(over),
        p,
        f,
        c: c2,
        q,
        rolled: Some(RolledPast {
            x,
            w,
            off_side,
            past,
        }),
        topped: None,
        r,
        kept_centre: None,
        past_both: false,
        kept_side,
        chord: false,
        off_side: None,
    }))
}

/// Whether an open arc's region may be turned whole (row `PF4981`, module docs: **Open
/// arcs**): its two ends on one face `g` (`ends`), not the kept face, the face rolled off or
/// the face across; the face rolled off a strip between the edge and the far rim `far`, in one
/// piece or several, closed on `g` at both ends; and every face reaching the `(rho, z)` box of the section region
/// `P F (arc) Q` turned about the axis (its box, interior and rim, not proved clear of it),
/// and `g`, a cut into the solid the kept face, the face rolled off and the face across bound
/// turned about the axis: a face of the edge's own solid, a plane or cylinder ruled along the
/// axis with every edge inside that solid (review 1220zzIW: an outward tab, material carried on
/// past the wall, is not taken, since the region turned whole would cut it off; review
/// 1220zzJG: nor a face of another solid, which the region would cut too). Rolled past (row `PF5931`, [`rolled`]) the region is
/// `P F (arc) X Q` instead, the arc ending at `X` on the face across: `x` is `Some(X)`. With `foot` the
/// far rim is a wall's foot, the face across standing up from it.
///
/// The turn it is made by: whole, or, for a kept one, where something else of the body stands in the
/// way of that beside the arc's own run (row `PF7858`, a pad across the axis), from past one of the
/// arc's ends to past the other ([`own_run`]). Both take the same of the body. `None` where neither is
/// clear.
#[allow(clippy::too_many_arguments)]
fn open_arc_clear(
    body: &Brep,
    (e, far): (EdgeId, EdgeId),
    [kept, off, onto]: [FaceId; 3],
    ends: &[FaceId],
    (o, a): (Point3, Vec3),
    ([p, f, q], x): ([Point2; 3], Option<Point2>),
    (c, r): (Point2, f64),
    foot: bool,
    tol: f64,
) -> Option<Turn> {
    let [g, g1] = ends else {
        return None;
    };
    if g != g1 || [kept, off, onto].contains(g) {
        return None;
    }
    if face_edges(body, off)
        .into_iter()
        .any(|x| x != e && !piece_of(body, x, far, tol) && !faces_of(body, x).contains(g))
    {
        return None;
    }
    // the section region's box: P, F, Q (and X) and the ball's extremes on its arc from F to
    // its end (Q, or X)
    let (mut lo, mut hi) = (p, p);
    let mut take = |x: Point2| {
        lo = Point2::new(lo.x.min(x.x), lo.y.min(x.y));
        hi = Point2::new(hi.x.max(x.x), hi.y.max(x.y));
    };
    take(f);
    take(q);
    let end = x.unwrap_or(q);
    take(end);
    let ang = |x: Point2| scx_num::fmath::atan2(x.y - c.y, x.x - c.x);
    let (tf, tq) = (ang(f), ang(end));
    let wrap = |x: f64| {
        let t = core::f64::consts::TAU;
        x - t * (x / t).round()
    };
    let sweep = wrap(tq - tf);
    for k in 0..4 {
        let t = f64::from(k) * core::f64::consts::FRAC_PI_2;
        let along = wrap(t - tf) * sweep.signum();
        if along >= 0.0 && along <= sweep.abs() {
            take(Point2::new(
                c.x + r * scx_num::fmath::cos(t),
                c.y + r * scx_num::fmath::sin(t),
            ));
        }
    }
    // the section's lines and their material sides: the kept face's (P F, Q inside), the face
    // rolled off's (P Q, F inside) and the face across's (through Q, P inside)
    let through = |u: Point2, d: Vec2, inside: Point2| {
        let n = (*d.normalized()?).perp();
        let l = Line2 {
            n,
            c: n.dot(u.to_vec()),
        };
        let s = l.signed(inside);
        if s.is_nan() || s.abs() <= tol {
            return None;
        }
        Some(if s > 0.0 {
            Line2 {
                n: n * -1.0,
                c: -l.c,
            }
        } else {
            l
        })
    };
    let across = match body.face(onto).map(scx_brep::Face::surface) {
        Some(Surface::Plane(pl)) if Vec3::from(pl.frame().z()).cross(a).length() <= DIR_TOL => {
            Vec2::new(1.0, 0.0)
        }
        Some(Surface::Cylinder(cy)) if Vec3::from(cy.frame().z()).cross(a).length() <= DIR_TOL => {
            Vec2::new(0.0, 1.0)
        }
        _ => return None,
    };
    let (Some(lk), Some(lw), Some(la)) = (
        through(p, f - p, q),
        through(p, q - p, f),
        through(q, across, p),
    ) else {
        return None;
    };
    let solid = [lk, lw];
    // an edge within the solid those lines bound turned about the axis (each of its reach's
    // corners on the material side of every line). At a foot (row PF7858) the face across stands up
    // from the far rim, and the solid goes on past the first two behind it: there the corners are all
    // on one side of it or the other, as the edge is in the one part or in the other
    let within = |x: EdgeId| {
        reach(body, x, (o, a)).is_some_and(|[r0, r1, z0, z1]| {
            let all = |l: &Line2, side: f64| {
                [(r0, z0), (r0, z1), (r1, z0), (r1, z1)]
                    .into_iter()
                    .all(|(rho, z)| side * l.signed(Point2::new(rho, z)) <= tol)
            };
            let below = solid.iter().all(|l| all(l, 1.0));
            if foot {
                below || all(&la, -1.0)
            } else {
                below && all(&la, 1.0)
            }
        })
    };
    // a face ruled by lines along the axis: a plane through its direction or a cylinder about
    // it (inside the solid where its edges are, each of its rulings ending on them)
    let ruled = |h: FaceId| match body.face(h).map(scx_brep::Face::surface) {
        Some(Surface::Plane(pl)) => Vec3::from(pl.frame().z()).dot(a).abs() <= DIR_TOL,
        Some(Surface::Cylinder(cy)) => Vec3::from(cy.frame().z()).cross(a).length() <= DIR_TOL,
        _ => false,
    };
    // a face whose whole box, interior and rim, stays off the region's box (review 1220zzJG:
    // a face's edges may all be clear while its interior reaches in, the sphere whose seam
    // points away from the axis)
    let off_box = |[r0, r1, z0, z1]: [f64; 4]| {
        z1 < lo.y - tol || z0 > hi.y + tol || r1 < lo.x - tol || r0 > hi.x + tol
    };
    // the box is a first, conservative bound; a plane face it does not clear is cleared from
    // its rim (review 1220zzKB: a pocket's octagonal floor, its box corner at rho 29.7 past
    // the turn, the octagon itself inside rho 21): over a bounded plane the distance from the
    // axis is convex and the height along it linear, so their greatest (and the height's
    // least) lie on the rim, bounded by each rim edge's sure reach grown by the rim's
    // accuracy; the least distance may lie inside and is not read from the rim
    let rim_clear = |h: scx_brep::Face<'_>| {
        if !matches!(h.surface(), Surface::Plane(_)) {
            return false;
        }
        let pad = h.rim_accuracy().map_or(0.0, |x| x.length().mm());
        let edges = face_edges(body, h.id());
        let (mut r1, mut z0, mut z1) = (0.0_f64, f64::INFINITY, f64::NEG_INFINITY);
        for x in &edges {
            let Some([_, er1, ez0, ez1]) = reach(body, *x, (o, a)) else {
                return false;
            };
            (r1, z0, z1) = (r1.max(er1), z0.min(ez0), z1.max(ez1));
        }
        // the least distance is not proved: only inside the turn, below or above it count
        !edges.is_empty()
            && (r1 + pad < lo.x - tol || z1 + pad < lo.y - tol || z0 - pad > hi.y + tol)
    };
    let clear = |h: scx_brep::Face<'_>| {
        h.bounding_box()
            .is_some_and(|bx| off_box(box_reach(&bx, (o, a))))
            || rim_clear(h)
    };
    // the faces the turned region may reach past the arc: `g` and every face but the three
    // not proved clear of the region's box; each must be a cut into the solid of the edge,
    // never material carried on past it (an outward tab, review 1220zzIW) nor a face of
    // another solid the region would cut too (review 1220zzJG), so that turning the region
    // whole takes no more than the plain wall's round would
    let near = [kept, off, onto];
    let mut reached = vec![*g];
    for h in body.faces() {
        if !near.contains(&h.id()) && !reached.contains(&h.id()) && !clear(h) {
            reached.push(h.id());
        }
    }
    let own = solid_of(body, kept)?;
    let cut_in = |h: FaceId| {
        solid_of(body, h) == Some(own) && ruled(h) && face_edges(body, h).into_iter().all(within)
    };
    if !cut_in(*g) {
        return None;
    }
    reached.retain(|h| !cut_in(*h));
    if reached.is_empty() {
        return Some(Turn::Full);
    }
    if x.is_some() {
        return None;
    }
    let (r0, [from, to]) = own_run(body, e, *g, (o, a), [lo.x, hi.x], tol)?;
    let corners = [lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)];
    let run = turned_pieces(&corners, (o, a), r0, [from, to]);
    let off_run = |h: FaceId| {
        body.face(h)
            .and_then(scx_brep::Face::bounding_box)
            .is_some_and(|b| {
                let b = Hull::of_box(b.min(), b.max());
                run.iter().all(|piece| piece.apart(&b) > tol)
            })
    };
    reached
        .into_iter()
        .all(off_run)
        .then_some(Turn::Partial { from, to })
}

/// The turn about the axis `(o, a)`, from the radial of the start of the open arc `e`, that takes all
/// a section between the radii `at` takes of the body along it: past the plane of the face `g` it ends
/// at, at every radius, and on by as much as the section is wide, clear of that face. `None` where `g`
/// is no plane or a circle in the section does not reach it, or where the two ends would meet.
fn own_run(
    body: &Brep,
    e: EdgeId,
    g: FaceId,
    (o, a): (Point3, Vec3),
    at: [f64; 2],
    tol: f64,
) -> Option<(Vec3, [f64; 2])> {
    use core::f64::consts::{PI, TAU};
    let ed = body.edge(e)?;
    if !matches!(
        body.face(g).map(scx_brep::Face::surface),
        Some(Surface::Plane(_))
    ) || !(at[0] > tol)
    {
        return None;
    }
    let (r0, (_, sweep)) = open_turn(body, e, (o, a))?;
    let past = |p: Point3, sense: f64| -> Option<f64> {
        let n = crate::cliff::outward_at(body, g, p)?;
        let d = p - o;
        let radial = *(d - a * d.dot(a)).normalized()?;
        let mut far: f64 = 0.0;
        for rho in at {
            let turn = turn_to_plane(o + radial * rho, ((o, a), sense), (p, n))?;
            if !(turn < PI) {
                return None;
            }
            far = far.max(turn);
        }
        Some(far + (at[1] - at[0]) / at[1])
    };
    let way = sweep.signum();
    let before = past(ed.start().point(), -way)?;
    let after = past(ed.end().point(), way)?;
    if !(before + sweep.abs() + after < TAU) {
        return None;
    }
    Some((
        r0,
        if way > 0.0 {
            [-before, sweep + after]
        } else {
            [sweep - after, before]
        },
    ))
}

/// Convex pieces that hold the section `corners`, by radius and height, turned about the axis `(o, a)`
/// over `run`, right-handed from the unit radial `r0`.
fn turned_pieces(
    corners: &[Point2],
    (o, a): (Point3, Vec3),
    r0: Vec3,
    [from, to]: [f64; 2],
) -> Vec<Hull> {
    let count = ((to - from) / (core::f64::consts::TAU / TURN_PIECES))
        .ceil()
        .max(1.0);
    let half = 0.5 * (to - from) / count;
    let (cos, sin) = (scx_num::fmath::cos(half), scx_num::fmath::sin(half));
    let wide = corners.iter().map(|q| q.x).fold(0.0, f64::max) * sin / cos;
    let side = a.cross(r0);
    let mut pieces = Vec::new();
    let mut k = 0.0;
    while k < count {
        let turn = from + (2.0 * k + 1.0) * half;
        let radial = r0 * scx_num::fmath::cos(turn) + side * scx_num::fmath::sin(turn);
        // (the arc of each point lies between it and its chord)
        let at: Vec<Point3> = [1.0, cos]
            .iter()
            .flat_map(|short| {
                corners
                    .iter()
                    .map(move |q| o + radial * (q.x * short) + a * q.y)
            })
            .collect();
        pieces.push(Hull::prism(
            &at,
            a.cross(radial),
            &vec![[-wide, wide]; at.len()],
        ));
        k += 1.0;
    }
    pieces
}

/// The solid region face `h` bounds (the region on its material side).
fn solid_of(body: &Brep, h: FaceId) -> Option<scx_brep::RegionId> {
    let face = body.face(h)?;
    [FaceSide::Front, FaceSide::Back]
        .into_iter()
        .map(|side| face.shell(side).region())
        .find(|r| r.is_solid())
        .map(scx_brep::Region::id)
}

/// Where box `bx` reaches in the section about the axis `(o, a)`: `[rho_lo, rho_hi, z_lo,
/// z_hi]`, each a sure bound (the corners' greatest distance and their extremes along the axis,
/// exact for a convex box; the least distance from the box's bounding ball).
fn box_reach(bx: &scx_num::extent3d::Extent3d, (o, a): (Point3, Vec3)) -> [f64; 4] {
    let (b0, b1) = (bx.min(), bx.max());
    let radial = |p: Point3| {
        let d = p - o;
        let z = d.dot(a);
        ((d - a * z).length(), z)
    };
    let (mut hi, mut zl, mut zh) = (0.0_f64, f64::INFINITY, f64::NEG_INFINITY);
    for k in 0..8 {
        let pick = |bit: u32, l: f64, h: f64| if k & bit == 0 { l } else { h };
        let (rho, z) = radial(Point3::new(
            pick(1, b0.x, b1.x),
            pick(2, b0.y, b1.y),
            pick(4, b0.z, b1.z),
        ));
        hi = hi.max(rho);
        zl = zl.min(z);
        zh = zh.max(z);
    }
    let (mid, _) = radial(bx.mid());
    let half = (b1 - b0).length() / 2.0;
    [(mid - half).max(0.0), hi, zl, zh]
}

/// Where edge `x` reaches in the section about the axis `(o, a)`: its least and greatest
/// distance from the axis and along it, `[rho_lo, rho_hi, z_lo, z_hi]`, each a sure bound (a
/// line's exact; a circle's square to the axis within the direction tolerance exact but for
/// its tilt's excursion, enclosed; any other edge's from its box).
fn reach(body: &Brep, x: EdgeId, (o, a): (Point3, Vec3)) -> Option<[f64; 4]> {
    let radial = |p: Point3| {
        let d = p - o;
        let z = d.dot(a);
        (d - a * z, z)
    };
    let ed = body.edge(x)?;
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return None;
    };
    let [(v0, z0), (v1, z1)] = [ed.start().point(), ed.end().point()].map(radial);
    let (l0, l1) = (v0.length(), v1.length());
    match curve {
        Curve::Line(_) => {
            // the nearest point to the axis on the segment's radial shadow
            let near =
                scx_num::line::distance_to_segment(Point3::ORIGIN, v0.to_point(), v1.to_point());
            Some([near.min(l0).min(l1), l0.max(l1), z0.min(z1), z0.max(z1)])
        }
        Curve::Circle(c) if Vec3::from(c.frame().z()).cross(a).length() <= DIR_TOL => {
            let (m, z) = radial(c.frame().origin());
            let s = c.radius().mm();
            let (mut lo, mut hi) = (l0.min(l1), l0.max(l1));
            let ml = m.length();
            if ml > 0.0 {
                // the circle's points farthest from and nearest to the axis, where the arc
                // covers them (an angle's slack taken toward covering)
                let x0: Vec3 = c.frame().x().into();
                let zc: Vec3 = c.frame().z().into();
                let side = zc.cross(x0);
                let arc = arc_about(c.frame().origin(), zc, x0, c, *interval);
                for (dir, far) in [(m * (1.0 / ml), true), (m * (-1.0 / ml), false)] {
                    let ang = scx_num::fmath::atan2(dir.dot(side), dir.dot(x0));
                    if arc_covers(arc, (ang, 0.0), 1.0e-9) {
                        if far {
                            hi = hi.max(ml + s);
                        } else {
                            lo = lo.min((ml - s).abs());
                        }
                    }
                }
            }
            // a circle tilted off square by `skew` (within the direction tolerance) leaves its
            // plane's height and the circle's radial reach by at most `s * skew` between its
            // ends (review 1220zzJG): enclosed
            let pad = s * Vec3::from(c.frame().z()).cross(a).length();
            Some([
                (lo - pad).max(0.0),
                hi + pad,
                z.min(z0).min(z1) - pad,
                z.max(z0).max(z1) + pad,
            ])
        }
        _ => Some(box_reach(&ed.bounding_box()?, (o, a))),
    }
}

/// Arc `c` over `over` about the axis `(o, a)` (row `PF4981`): the angle of its start from the
/// unit radial `r0` (right-handed about `a`) and its signed sweep, positive turning
/// right-handed about `a`.
pub(crate) fn arc_about(
    o: Point3,
    a: Vec3,
    r0: Vec3,
    c: &scx_curve::Circle,
    over: Extent1d,
) -> (f64, f64) {
    let side = a.cross(r0);
    let d = c.point(over.min()) - o;
    let start = scx_num::fmath::atan2(d.dot(side), d.dot(r0));
    let z: Vec3 = c.frame().z().into();
    let forward = matches!(c.sense(), Sense::Forward);
    let sign = if (z.dot(a) > 0.0) == forward {
        1.0
    } else {
        -1.0
    };
    (start, sign * over.length())
}

/// Whether arc `x` covers arc `e`, each its start angle and signed sweep ([`arc_about`]), to
/// within the angle `tol`.
pub(crate) fn arc_covers((xs, xw): (f64, f64), (es, ew): (f64, f64), tol: f64) -> bool {
    use core::f64::consts::TAU;
    let (lx, le) = (xw.abs(), ew.abs());
    // e's start along x from x's start, in x's way round, in [-tol, TAU - tol)
    let u = (es - xs) * xw.signum();
    let mut u0 = u - TAU * (u / TAU).floor();
    if u0 >= TAU - tol {
        u0 -= TAU;
    }
    if xw.signum() == ew.signum() {
        u0 >= -tol && u0 + le <= lx + tol
    } else {
        u0 - le >= -tol && u0 <= lx + tol
    }
}

/// The rim edge of face `off` whose point in the section is `q` (the first such edge).
fn far_of(
    body: &Brep,
    off: FaceId,
    q: Point2,
    sect: &Sect,
    spine: Spine,
    tol: f64,
) -> Option<EdgeId> {
    face_edges(body, off).into_iter().find(|x| {
        match (spine, body.edge(*x).map(scx_brep::Edge::shape)) {
            (Spine::Straight { .. }, _) => {
                // both its ends there: an end edge of the face may start at that point too
                line_edge(body, *x)
                    .is_some_and(|(_, ends)| ends.iter().all(|p| sect.flat(*p).distance(q) <= tol))
            }
            (
                Spine::Turned { o, a },
                Some(EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                }),
            ) => {
                let d = c.frame().origin() - o;
                Point2::new(c.radius().mm(), d.dot(a)).distance(q) <= tol
            }
            _ => false,
        }
    })
}

/// The round's region taken from the body (module docs: **Built**): the body, its changes (the
/// round's faces owned by the edge), the round's faces and the round.
///
/// # Errors
///
/// [`InsertError::KeptEdge`] where the region is not made, the Boolean does not finish or the
/// region has no face on the round; a spent budget or a stop.
fn region(
    body: &Brep,
    (at, so_far): (&Brep, Option<&scx_brep::Changes>),
    t: &Touch,
    res: Resolution,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<
    (
        Brep,
        scx_brep::Changes,
        BTreeSet<FaceId>,
        scx_surface::blend::ExactRound,
    ),
    InsertError,
> {
    let refused = |cause: CreaseError| {
        if t.rolled.is_some() {
            InsertError::Crease { chain: 0, cause }
        } else {
            InsertError::KeptEdge { chain: 0, cause }
        }
    };
    let section =
        crate::on_edge::section_of(t, res).ok_or_else(|| refused(CreaseError::NoRound))?;
    budget.charge(1)?;
    let w = if t.sect.circle {
        on_balance(
            budget,
            cx,
            |cx| revolve(&section, &t.sect.frame, t.turn, cx),
            |_| 0,
        )?
        .map(|m| m.body)
        .map_err(|e| refused(CreaseError::Make(e)))?
    } else if t.cuts.is_empty() {
        let [from, to] = t.run.unwrap_or([0.0, t.length]);
        let span = Span {
            start: Length::from_mm(from),
            end: Length::from_mm(to),
        };
        on_balance(
            budget,
            cx,
            |cx| extrude(&section, &t.sect.frame, span, cx),
            |_| 0,
        )?
        .map(|m| m.body)
        .map_err(|e| refused(CreaseError::Make(e)))?
    } else {
        crate::on_edge::cut_strip(&section, t, budget, cx)?
            .ok_or_else(|| refused(CreaseError::NoRound))?
    };
    let tol = res.approx().mm();
    let (round, exact) = w
        .faces()
        .find_map(|f| crate::on_edge::is_round(t, f.surface(), tol).map(|x| (f.id(), x)))
        .ok_or_else(|| refused(CreaseError::NoRound))?;
    budget.charge(1)?;
    cx.stop.check()?;
    // the solid the pick is on, by what the cuts before left of its edge, or of its faces' edges
    let mut on = vec![t.edge];
    if let Some(before) = so_far
        && at.lumps().nth(1).is_some()
    {
        let now = |e: EdgeId| {
            before
                .edges
                .kept(e)
                .into_iter()
                .filter(|x| at.edge(*x).is_some())
        };
        on = now(t.edge).collect();
        if on.is_empty() {
            let beside = faces_of(body, t.edge);
            on = (beside
                .into_iter()
                .flat_map(|f| face_edges(body, f))
                .flat_map(now))
            .collect();
        }
    }
    let done = match crate::set_aside::cut_of(at, &|e| on.contains(&e), &w, budget, cx) {
        Ok(Some(done)) => done,
        Ok(None) => return Err(InsertError::InTheWay { edge: t.edge }),
        Err(e) if crate::carry_on::stops(e.kind()) => {
            return Err(crate::carry_on::stopped(e.kind(), cx));
        }
        Err(e) => return Err(refused(CreaseError::Boolean(e))),
    };
    let (changes, rounds) = crate::crease::own(done.changes, &[(round, t.edge)]);
    Ok((done.body, changes, rounds, exact))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_boolean::{BooleanOp, boolean};

    /// The prism over `plan`, 10 high, its top, and the top's edge from `plan[k]` on, for every `k`.
    fn prism_over(plan: &[[f64; 2]]) -> (Brep, FaceId, Vec<EdgeId>) {
        let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
        let turn = plan.iter().cycle().skip(1);
        let segs = (plan.iter().zip(turn))
            .map(|(a, b)| scx_planar::Segment::line(at(*a), at(*b)))
            .collect();
        let (doc, mut plain) = (scx_brep::Document::default(), scx_brep::op::PlainCx::new());
        let region = scx_planar::Region::new(segs, Vec::new(), doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let span = Span::new(mm(0.0), mm(10.0));
        let body = extrude(&region, &frame, span, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let corner = |p: [f64; 2]| {
            let p = Point3::new(p[0], p[1], 10.0);
            (body.vertices())
                .find(|v| v.point().distance(p) < 1e-9)
                .unwrap()
                .id()
        };
        let corners: Vec<_> = plan.iter().map(|p| corner(*p)).collect();
        let edges: Vec<EdgeId> = (0..plan.len())
            .map(|k| {
                let (a, b) = (corners[k], corners[(k + 1) % plan.len()]);
                (body.edges())
                    .find(|e| e.ends() == [a, b] || e.ends() == [b, a])
                    .unwrap()
                    .id()
            })
            .collect();
        let top = (faces_of(&body, edges[0]).into_iter())
            .find(|f| faces_of(&body, edges[1]).contains(f))
            .unwrap();
        (body, top, edges)
    }

    /// The edges of `top` that close `edges[0]` along x under a blend 10 deep.
    fn closed_by(
        (body, top, edges): &(Brep, FaceId, Vec<EdgeId>),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeSet<EdgeId>, InsertError> {
        let closing = closing_sides(body, edges[0], Vec3::X);
        assert!(closing.iter().all(Option::is_some));
        let tol = body.resolution().zone().mm();
        closing_edges(
            body,
            (*top, edges[0]),
            (Vec3::X, Vec3::Z, 10.0),
            &closing,
            tol,
            budget,
            stop,
        )
    }

    /// A side 1 long that goes on for 50000 in the same line is one side; one that turns from it by 2^-31 stands 2.3e-5 off
    /// at its far end, more than the zone, and is another, however little that shows at the joint. Told alike whether the
    /// long side's plane has its origin at the joint (the side at the picked edge's end) or at the far end (at its start).
    #[test]
    fn a_long_edge_goes_on_in_a_short_side_only_along_its_whole_length() {
        let hair = 1.0 / f64::from(1_u32 << 31);
        let (way, far) = ([0.6, 0.8], 50_000.0);
        for (turn, on) in [(0.0, true), (hair, false), (-hair, false)] {
            let end = [
                way[0] + far * (way[0] - turn * way[1]),
                way[1] + far * (way[1] + turn * way[0]),
            ];
            // counter-clockwise from the picked edge: up the one side, over, and down the other
            let at_start = [[0.0, 0.0], [90_000.0, 0.0], [90_000.0, end[1]], end, way];
            // and its mirror image, the split side at the picked edge's end
            let (joint, far_end) = ([-way[0], way[1]], [-end[0], end[1]]);
            let at_end = [
                [-90_000.0, 0.0],
                [0.0, 0.0],
                joint,
                far_end,
                [-90_000.0, end[1]],
            ];
            for (plan, [short, long], origin) in [(at_start, [4, 3], end), (at_end, [1, 2], joint)]
            {
                let of = prism_over(&plan);
                let (body, top, edges) = &of;
                let side = (faces_of(body, edges[long]).into_iter())
                    .find(|f| f != top)
                    .unwrap();
                let Some(Surface::Plane(p)) = body.face(side).map(scx_brep::Face::surface) else {
                    panic!("a flat side");
                };
                let stands = p.frame().origin();
                let what = format!("turned {turn}, the long side from {stands:?}");
                let apart = (stands.x - origin[0]).abs() + (stands.y - origin[1]).abs();
                assert!(apart < 1e-9, "{what}, not {origin:?}");
                let found = closed_by(&of, &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert!(found.contains(&edges[short]), "{what}");
                assert_eq!(found.contains(&edges[long]), on, "{what}");
            }
        }
    }

    /// `side` and `top` closing a blend that stays within `reach` of a picked edge 1 long, from the origin along
    /// `dir`.
    fn closes(side: Flat, top: Flat, (dir, reach): (Vec3, f64)) -> Boundary {
        let edge = [Point3::ORIGIN, Point3::ORIGIN + dir].map(|p| p.map(Ivl::from));
        Boundary::new([side, top], &edge, (dir, reach), 1e-5, &Stop::new())
            .unwrap()
            .unwrap()
    }

    /// [`Boundary::goes_on`] of points as they are.
    fn follows(side: &Boundary, edge: &[Point3], beyond: &Flat) -> bool {
        let edge: Vec<_> = edge.iter().map(|p| p.map(Ivl::from)).collect();
        side.goes_on(&edge, beyond, 1e-5, &Stop::new()).unwrap()
    }

    /// `z = 0`, the kept face of the readings below.
    fn flat_top(at: Point3) -> Flat {
        Flat::new(at, Vec3::Z.map(Ivl::from), 0.0).unwrap()
    }

    /// t2's control on the reading alone: the closing side `y = 0`, its edge's joint recorded 0.75 of the zone off it,
    /// and an edge that goes on from there to 1.5 of the zone at 50000. Measured from the joint it is 0.75 off; from the
    /// side, 1.5. Where along a plane its own point is makes no difference, and one well within the zone goes on. A
    /// number that is none, in a plane or a point, shows nothing.
    #[test]
    fn an_edge_is_measured_from_the_side_and_not_from_a_joint_off_it() {
        let (tol, long) = (1e-5, 50_000.0);
        for sign in [1.0, -1.0] {
            for (near, far, on) in [
                (0.75, 1.5, false),
                (0.375, 0.375, true),
                (0.0, 0.0, true),
                (0.45, 0.0, true),
                (0.0, 1.5, false),
            ] {
                let at = |x: f64, zones: f64| Point3::new(x, sign * zones * tol, 0.0);
                let (joint, end) = (at(0.0, near), at(long, far));
                let away = (end - joint).normalized().map(|d| *d).unwrap();
                for along in [0.0, long, -8.0 * long] {
                    let square =
                        |at: Point3, n: Vec3| Flat::new(at, n.map(Ivl::from), 0.0).unwrap();
                    let side = square(Point3::new(along, 0.0, -along), Vec3::Y);
                    let top = flat_top(Point3::new(along, along, 0.0));
                    let beyond = square(joint + away * along, Vec3::Z.cross(away));
                    // (a blend at the joint: far from an edge that turns, its plane may be off the side)
                    let side = closes(side, top, (Vec3::Y, 1.0));
                    let goes_on = |edge: &[Point3], beyond: &Flat| follows(&side, edge, beyond);
                    let edge = [joint, end, joint, end];
                    let what = format!("{sign}, {near} to {far}, planes from {along}");
                    assert_eq!(goes_on(&edge, &beyond), on, "{what}");
                    // the curve's ends alone, and the vertices alone, tell as well
                    let [a, b] = [0.0, long].map(|x| at(x, 0.0));
                    for edge in [[joint, end, a, b], [a, b, joint, end]] {
                        assert_eq!(goes_on(&edge, &beyond), on, "{what}, half");
                    }
                    let nowhere = Point3::new(f64::NAN, 0.0, 0.0);
                    assert!(!goes_on(&[a, nowhere, b], &beyond), "{what}");
                    let beyond = Flat {
                        at: nowhere,
                        ..beyond
                    };
                    assert!(!goes_on(&edge, &beyond), "{what}");
                }
            }
        }
    }

    /// t2's line: stored far off, its ends evaluate to two points 5.4e-6 off the closing side `y = x`, and the line itself
    /// is 1.045e-5 off it there, more than the zone. It is read as it is stored and doesn't go on; the same edge
    /// stored at its end does. As it is and mirrored.
    #[test]
    fn a_line_is_read_as_stored_and_not_by_its_rounded_ends() {
        let (h, e) = (1.0 / f64::from(1_u32 << 17), f64::EPSILON);
        let a = 31.0 * f64::from(1_u32 << 31);
        let o = -(a + 16.0 * h);
        for mirrored in [false, true] {
            let turned = |[x, y]: [f64; 2]| if mirrored { [y, x] } else { [x, y] };
            let point = |p: [f64; 2]| {
                let [x, y] = turned(p);
                Point3::new(x, y, 0.0)
            };
            let line = |from: [f64; 2], along: [f64; 2]| {
                Curve::Line(Line::new(point(from), point(along).to_vec()).unwrap())
            };
            let corners = [point([0.0, h]), point([1.0, 1.0 + h])];
            let across = point([-1.0, 1.0]).to_vec().map(Ivl::from);
            let side = Flat::new(Point3::ORIGIN, across, 0.0).unwrap();
            let side = closes(side, flat_top(Point3::ORIGIN), (Vec3::X, 1.0));
            let beyond = Flat::new(corners[0], across, 0.0).unwrap();
            let far = line([o, o], [1.0 + 8.0 * e, 1.0 + 9.0 * e]);
            for (curve, over, on) in [
                (far, [a, a + 1.0], false),
                (line([0.0, h], [1.0, 1.0]), [0.0, 1.0], true),
            ] {
                assert_eq!(over.map(|t| curve.point(t)), corners);
                let over = Extent1d::new(over[0], over[1]).unwrap();
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let read = hull_points(&curve, over, &mut budget, &stop).unwrap();
                let mut edge = read.unwrap();
                edge.extend(corners.map(|p| p.map(Ivl::from)));
                let said = side.goes_on(&edge, &beyond, 1e-5, &stop).unwrap();
                assert_eq!(said, on, "mirrored {mirrored}, over {over:?}");
            }
        }
    }

    /// t2's two pairs, in zones: a blend 10 deep, the side `y = 0`, an edge along x at the height `h`, and a next face that
    /// leans by `k` and is `b` off the edge along y. At the blend's foot it is `b + k (h + 10)` off the side. Then the
    /// faces leaning both ways, the next one turned too and the edge off everything: each one that goes on is measured
    /// at the corners of the blend's room, and nowhere is it farther off than the zone.
    #[test]
    fn a_leaning_face_is_measured_down_to_where_it_ends_the_blend() {
        let t = 1e-5;
        let square = |at: Point3, n: Vec3| Flat::new(at, n.map(Ivl::from), 0.0).unwrap();
        let room = Room {
            at: Point3::ORIGIN.map(Ivl::from),
            around: Ivl::from(2.0),
            deep: Ivl::from(10.0 * t),
        };
        let closing = |lean: f64| Boundary {
            side: square(Point3::ORIGIN, Vec3::new(0.0, 1.0, lean)),
            top: flat_top(Point3::ORIGIN),
            room,
        };
        for sign in [1.0, -1.0] {
            for (h, b, k, on) in [
                (0.8, 0.0, 0.098, false),
                (0.0, 0.0, 0.098, true),
                (0.0, 0.5003, 0.05, false),
                (0.0, 0.499, 0.05, true),
            ] {
                let edge = [0.0, 1.0].map(|x| Point3::new(x, 0.0, h * t));
                let at = Point3::new(0.0, sign * b * t, h * t);
                let beyond = square(at, Vec3::new(0.0, 1.0, sign * k));
                let said = follows(&closing(0.0), &edge, &beyond);
                assert_eq!(said, on, "{sign}: height {h}, off {b}, leaning {k}");
            }
        }
        let (mut told, mut not) = (0, 0);
        let both = |x: f64| [-x, 0.0, x];
        for lean in [-1.5, -0.5, 0.0, 0.5, 1.5] {
            let side = closing(lean);
            for tip in [-0.09, -0.04, 0.0, 0.04, 0.09] {
                for turn in both(1e-6) {
                    for (h, off) in both(0.3)
                        .into_iter()
                        .flat_map(|h| both(0.3).map(|b| (h, b)))
                    {
                        // the edge from the line where side and top meet to `off` from it
                        let edge = [(0.0, 0.0), (1.0, off * t)];
                        let edge = edge.map(|(x, y)| Point3::new(x, y, h * t));
                        let n = Vec3::new(turn, 1.0, lean + tip);
                        let said = follows(&side, &edge, &square(edge[0], n));
                        if !said {
                            not += 1;
                            continue;
                        }
                        told += 1;
                        for x in both(2.0) {
                            for z in both(10.0 * t) {
                                // the next face there, and how far the side is from it, level with the top
                                let y = -turn * x - (lean + tip) * (z - h * t);
                                let off = (y + lean * z).abs();
                                assert!(off <= t, "{lean} {tip} {turn} {h} {off}: {x} {z}");
                            }
                        }
                    }
                }
            }
        }
        assert!(told > 100 && not > 100, "{told} and {not}");
    }

    /// A stop set once an edge's points are read is heard while they are measured, and comes out as a stop.
    #[test]
    fn a_stop_is_heard_where_the_points_read_are_measured() {
        let points = vec![Point3::ORIGIN.map(Ivl::from); 3 * BATCH];
        let flat = |n: Vec3| Flat::new(Point3::ORIGIN, n.map(Ivl::from), 0.0).unwrap();
        let (side, top, stop) = (flat(Vec3::Y), flat(Vec3::Z), Stop::new());
        let whole = |stop: &Stop| Boundary::new([side, top], &points, (Vec3::Y, 1.0), 1e-5, stop);
        let closing = whole(&stop).unwrap().unwrap();
        assert!(closing.goes_on(&points, &side, 1e-5, &stop).unwrap());
        stop.set();
        let heard = |e: InsertError| assert!(matches!(e, InsertError::Stopped), "{e:?}");
        heard(whole(&stop).unwrap_err());
        heard(closing.goes_on(&points, &side, 1e-5, &stop).unwrap_err());
    }

    /// t2's cubic: over its knots, 0 to 1, it lies between its poles, a hair off the closing side. Its end piece goes on
    /// over 0 to 128 to stand 1.36e-5 off between two ends on that side: read there it has no hull. Nor
    /// has one with a weight of 0 or less. One of many poles is paid for by the pole, and stopped among them.
    #[test]
    fn a_spline_is_read_by_its_poles_and_not_past_its_knots() {
        let b = 1.0 / f64::from(1_u32 << 29);
        let bezier = |points: Vec<[f64; 3]>, weights: Option<Vec<f64>>| {
            let spans = points.len() - 3;
            let mut knots = vec![0.0; 3];
            knots.extend((0..=u32::try_from(spans).unwrap()).map(f64::from));
            knots.extend([f64::from(u32::try_from(spans).unwrap()); 3]);
            let knots = scx_nurbs::KnotVector::new(3, knots).unwrap();
            Curve::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(knots, points, weights).unwrap(),
            ))
        };
        let read = |c: &Curve, over: [f64; 2]| {
            let over = Extent1d::new(over[0], over[1]).unwrap();
            hull_points(c, over, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        for sign in [1.0, -1.0] {
            let poles = vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [2.0, sign * b, 0.0],
                [3.0, sign * 3.0 * b * 127.0 / 128.0, 0.0],
            ];
            let across = Vec3::Y.map(Ivl::from);
            let side = Flat::new(Point3::ORIGIN, across, 0.0).unwrap();
            let side = closes(side, flat_top(Point3::ORIGIN), (Vec3::Y, 1.0));
            let beyond = Flat::new(Point3::new(0.0, sign * 5e-6, 0.0), across, 0.0).unwrap();
            for weights in [None, Some(vec![1.0, 2.0, 0.5, 1.0])] {
                let curve = bezier(poles.clone(), weights);
                let edge = read(&curve, [0.0, 1.0]).unwrap();
                assert!(side.goes_on(&edge, &beyond, 1e-5, &Stop::new()).unwrap());
                assert!(read(&curve, [0.0, 128.0]).is_none());
                assert!(read(&curve, [-1.0, 1.0]).is_none());
            }
            let curve = bezier(poles, None);
            let [end, mid] = [128.0, 256.0 / 3.0].map(|t| curve.point(t).y.abs());
            assert!(end < 1e-12 && mid > 1.3e-5, "{end} and {mid}");
        }
        let many = 1500_u32;
        let long = bezier((0..many).map(|k| [f64::from(k), 0.0, 0.0]).collect(), None);
        paid_and_polled(1500, &|budget, stop| {
            let over = Extent1d::new(0.0, f64::from(many - 3)).unwrap();
            let read = hull_points(&long, over, budget, stop)?;
            assert_eq!(read.map(|r| r.len()), Some(1500));
            Ok(())
        });
    }

    /// The same on a body: the closing side's plane set off its edges by a part of the zone, so that the joint stands off
    /// it; and a side whose far vertex is recorded on the line where its curve ends off it, or the other way.
    #[test]
    fn a_side_is_followed_by_its_plane_and_curves_and_not_by_its_vertices() {
        let (way, far) = ([0.6, 0.8], 50_000.0);
        let zone = scx_brep::Document::default().resolution().zone().mm();
        // `off` zones to the side of the line at the far end
        let out = |off: f64| [way[1] * off * zone, -way[0] * off * zone];
        let split = |off: f64| {
            let end = [
                far * way[0] + way[0] + out(off)[0],
                far * way[1] + way[1] + out(off)[1],
            ];
            prism_over(&[[0.0, 0.0], [90_000.0, 0.0], [90_000.0, end[1]], end, way])
        };
        let edit = |body: &Brep, change: &dyn Fn(&mut scx_brep::Draft)| {
            let mut draft = body.edit();
            change(&mut draft);
            draft.finish(&scx_brep::Document::default()).unwrap().0
        };
        let follows = |of: &(Brep, FaceId, Vec<EdgeId>)| {
            let found = closed_by(of, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(found.contains(&of.2[4]));
            found.contains(&of.2[3])
        };
        for sign in [1.0, -1.0] {
            // the side's plane `moved` zones to the other side, the far end of the next piece `turned` off the line
            for (moved, turned, on) in [
                (0.0, 0.0, true),
                (0.25, 0.0, true),
                (0.75, 0.75, false),
                (0.9, 0.2, false),
            ] {
                let (body, top, edges) = split(sign * turned);
                let side = (faces_of(&body, edges[4]).into_iter())
                    .find(|f| *f != top)
                    .unwrap();
                let body = edit(&body, &|draft| {
                    let record = draft.face_mut(side).unwrap();
                    let Surface::Plane(p) = &record.surface else {
                        panic!("a flat side");
                    };
                    let [x, y] = out(-sign * moved);
                    let (z, u): (Vec3, Vec3) = (p.frame().z().into(), p.frame().x().into());
                    let at = p.frame().origin() + Vec3::new(x, y, 0.0);
                    let frame = Frame::new(at, z, u).unwrap();
                    record.surface = Surface::Plane(scx_surface::Plane::new(frame));
                });
                let of = (body, top, edges);
                assert_eq!(follows(&of), on, "{sign}: moved {moved}, turned {turned}");
            }
            // the curve ends `curve` zones off, the far vertex is recorded `vertex` off
            for (curve, vertex, on) in [
                (1.5, 0.0, false),
                (0.0, 1.5, false),
                (0.0, 0.4, true),
                (0.25, 0.0, true),
            ] {
                let (body, top, edges) = split(sign * curve);
                let place = split(sign * vertex);
                let joint = body.edge(edges[4]).unwrap().ends();
                let far_of = |b: &Brep, e: EdgeId| {
                    let e = b.edge(e).unwrap();
                    let v = [e.start(), e.end()];
                    v.map(|v| (v.id(), v.point()))
                        .into_iter()
                        .max_by(|a, b| a.1.y.total_cmp(&b.1.y))
                        .unwrap()
                };
                let (v, _) = far_of(&body, edges[3]);
                assert!(!joint.contains(&v));
                let to = far_of(&place.0, place.2[3]).1;
                let body = edit(&body, &|draft| draft.vertex_mut(v).unwrap().point = to);
                let of = (body, top, edges);
                assert_eq!(follows(&of), on, "{sign}: curve {curve}, vertex {vertex}");
            }
        }
    }

    /// A net's plane read at the first corner serves at the next: a side in three pieces is followed on nets, and one whose
    /// last piece turns away stops before it, as on planes.
    #[test]
    fn a_side_in_three_pieces_is_followed_on_nets_as_on_planes() {
        for (turn, on) in [(0.0, true), (1e-3, false), (-1e-3, false)] {
            let plan = [
                [0.0, 0.0],
                [90.0, 0.0],
                [90.0, 40.0],
                [18.0 + turn, 24.0],
                [12.0, 16.0],
                [3.0, 4.0],
            ];
            let of = prism_over(&plan);
            let twin = scx_bodyq::nurbs_twin(&of.0, &[]).unwrap().body;
            // the twin's own names for the same edges and top
            let edges: Vec<EdgeId> = (of.2.iter())
                .map(|e| {
                    let e = of.0.edge(*e).unwrap();
                    let mid = e.start().point().midpoint(e.end().point());
                    (twin.edges())
                        .find(|x| x.start().point().midpoint(x.end().point()).distance(mid) < 1e-6)
                        .unwrap()
                        .id()
                })
                .collect();
            let top = (faces_of(&twin, edges[0]).into_iter())
                .find(|f| faces_of(&twin, edges[1]).contains(f))
                .unwrap();
            for of in [&of, &(twin, top, edges)] {
                let found = closed_by(of, &mut Budget::unlimited(), &Stop::new()).unwrap();
                let had = [5, 4, 3].map(|k| found.contains(&of.2[k]));
                assert_eq!(had, [true, true, on], "turned {turn}");
            }
        }
    }

    /// An edge in the line of a closing side but past a notch is no piece of that side; the notch's own are not either.
    #[test]
    fn an_edge_in_line_with_a_side_past_a_gap_does_not_close() {
        let plan = |notch: &[[f64; 2]]| {
            let mut plan = vec![[0.0, 0.0], [40.0, 0.0], [40.0, 24.0], [18.0, 24.0]];
            plan.extend(notch);
            plan.push([3.0, 4.0]);
            plan
        };
        let whole = prism_over(&plan(&[[12.0, 16.0]]));
        let found = closed_by(&whole, &mut Budget::unlimited(), &Stop::new()).unwrap();
        // the far side alone closes nothing: the other side, and the three pieces
        assert_eq!(found, [1, 3, 4, 5].map(|k| whole.2[k]).into());
        let cut = prism_over(&plan(&[
            [12.0, 16.0],
            [16.0, 13.0],
            [13.0, 9.0],
            [9.0, 12.0],
        ]));
        let found = closed_by(&cut, &mut Budget::unlimited(), &Stop::new()).unwrap();
        // from (9, 12) down: the pieces past the notch (3 to 6) are left out
        assert_eq!(found, [1, 7, 8].map(|k| cut.2[k]).into());
    }

    /// `walk`, linear in `long` edges, ends out of budget at every limit under its cost, and at a stop set before it or
    /// while it goes on.
    fn paid_and_polled(
        long: usize,
        walk: &(dyn Fn(&mut Budget, &Stop) -> Result<(), InsertError> + Sync),
    ) {
        let mut budget = Budget::unlimited();
        walk(&mut budget, &Stop::new()).unwrap();
        let cost = budget.used();
        let long = u64::try_from(long).unwrap();
        assert!((long..=12 * long).contains(&cost), "{cost} for {long}");
        for limit in [0, 1, long / 2, long - 1, cost / 2, cost - 1] {
            let said = walk(&mut Budget::new(limit), &Stop::new());
            assert!(
                matches!(said, Err(InsertError::Exhausted(_))),
                "{limit}: {said:?}"
            );
        }
        walk(&mut Budget::new(cost), &Stop::new()).unwrap();
        let stop = Stop::new();
        stop.set();
        let mut budget = Budget::unlimited();
        assert!(walk(&mut budget, &stop).is_err() && budget.used() == 0);
        // set by another thread while the walk is made again and again: whenever that thread gets its
        // turn, it falls inside one nearly always
        let inside = (0..20_000_u32).any(|k| {
            let stop = Stop::new();
            let (said, used) = std::thread::scope(|s| {
                // told once of a whole answer (a stop set at once would only be heard at the start), and let go
                // where there is none
                let (tell, told) = std::sync::mpsc::channel();
                let halt = &stop;
                s.spawn(move || {
                    if told.recv().is_ok() {
                        (0..k % 2_000).for_each(|_| core::hint::spin_loop());
                        halt.set();
                    }
                });
                let mut tell = Some(tell);
                loop {
                    let late = stop.is_set();
                    let mut budget = Budget::unlimited();
                    let said = walk(&mut budget, &stop);
                    if said.is_err() {
                        assert!(tell.is_none(), "failed with no stop set");
                        break (said, budget.used());
                    }
                    assert!(!late, "a stop set before the walk was not heard");
                    if let Some(tell) = tell.take() {
                        tell.send(()).unwrap();
                    }
                }
            });
            matches!(said, Err(InsertError::Stopped)) && used > 0 && used < cost
        });
        assert!(inside, "no stop was heard inside the walk");
    }

    /// A far side of 1500 shallow teeth short of the line: no part of the line lies on the top, told in work that grows
    /// with the teeth and not with their square.
    #[test]
    fn a_long_sawtooth_is_read_in_paid_and_polled_steps() {
        let teeth = 1500_u32;
        let mut plan = vec![[0.0, 0.0], [f64::from(teeth), 0.0]];
        plan.extend((0..=2 * teeth).rev().map(|k| {
            let y = if k % 2 == 0 { 4.0 } else { 4.2 };
            [0.5 * f64::from(k), y]
        }));
        let (body, top, edges) = prism_over(&plan);
        let line = (Point3::new(0.0, 6.0, 10.0), Vec3::X);
        let tol = body.resolution().zone().mm();
        paid_and_polled(edges.len(), &|budget, stop| {
            let span = [0.0, f64::from(teeth)];
            let on = stretch_in_face(&body, (top, edges[0]), line, span, true, tol, budget, stop)?;
            assert!(!on);
            Ok(())
        });
    }

    /// A side in 1500 pieces closes with all of them, in work that grows with the pieces.
    #[test]
    fn a_side_in_many_pieces_is_followed_in_paid_and_polled_steps() {
        let pieces = 1500_u32;
        let mut plan = vec![[0.0, 0.0], [9000.0, 0.0], [9000.0, 6000.0]];
        plan.extend(
            (1..=pieces)
                .rev()
                .map(|k| [3.0 * f64::from(k), 4.0 * f64::from(k)]),
        );
        let of = prism_over(&plan);
        paid_and_polled(of.2.len(), &|budget, stop| {
            // all but the picked edge and the far side
            assert_eq!(closed_by(&of, budget, stop)?.len(), of.2.len() - 2);
            Ok(())
        });
    }

    /// A spline 1.2e-5 off a line slanted to the axes, clear of it by a hair no box of it shows: left untold,
    /// for a bounded and charged number of pieces. A spent budget and a stop are passed on.
    #[test]
    fn a_curve_is_told_off_a_strip_in_charged_pieces() {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let (dir, across) = (Vec3::new(h, h, 0.0), Vec3::new(-h, h, 0.0));
        let curve = |points: [[f64; 2]; 3]| {
            let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
            let points = points.map(|[u, v]| {
                let p = dir * u + across * v;
                [p.x, p.y, p.z]
            });
            Curve::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
            ))
        };
        let on = |c: &Curve, budget: &mut Budget, stop: &Stop| {
            let line = ((Point3::ORIGIN, dir), across);
            let strip = ([-1.0, 2.0], [0.0, 0.0]);
            within_strip(c, [0.0, 1.0], line, strip, 1e-5, budget, stop)
        };
        let hair = curve([[0.0, 1.2e-5], [0.2, 1.2e-5], [1.2, 0.1]]);
        let mut budget = Budget::unlimited();
        assert!(on(&hair, &mut budget, &Stop::new()).unwrap());
        assert_eq!(budget.used(), u64::from(STRIP_PIECES));
        // told clear, and told on it
        let clear = curve([[0.0, 0.1], [0.2, 0.1], [1.2, 0.2]]);
        let mut budget = Budget::unlimited();
        assert!(!on(&clear, &mut budget, &Stop::new()).unwrap());
        assert!(
            budget.used() > 1 && budget.used() < 100,
            "{}",
            budget.used()
        );
        let crossing = curve([[0.0, -0.1], [0.2, -0.1], [1.2, 0.2]]);
        assert!(on(&crossing, &mut Budget::unlimited(), &Stop::new()).unwrap());
        assert!(matches!(
            on(&hair, &mut Budget::new(10), &Stop::new()),
            Err(InsertError::Exhausted(_))
        ));
        let stop = Stop::new();
        stop.set();
        assert!(on(&hair, &mut Budget::unlimited(), &stop).is_err());
    }

    /// The block 40 x 20 x 10 with its side bowed out by 0.05, the side's net with a knot 0.006
    /// above its bottom edge, and the point next to that edge at x = 40 drawn out by `by`.
    fn knotted(doc: scx_brep::Document, by: f64) -> (Brep, [EdgeId; 2], FaceId) {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_planar::{Region, Segment};
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (q, c) = (Point2::new, -0.2 / 3.0);
        let segs = vec![
            Segment::cubic(
                q(0.0, 10.0),
                q(c, 20.0 / 3.0),
                q(c, 10.0 / 3.0),
                q(0.0, 0.0),
            ),
            Segment::line(q(0.0, 0.0), q(20.0, 0.0)),
            Segment::line(q(20.0, 0.0), q(20.0, 10.0)),
            Segment::line(q(20.0, 10.0), q(0.0, 10.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(40.0));
        let body = extrude(&region, &frame, span, cx).unwrap().body;
        let (side, net) = body
            .faces()
            .find_map(|f| match f.surface() {
                Surface::Nurbs(n) => Some((f.id(), n.clone())),
                _ => None,
            })
            .unwrap();
        // the profile, its height even in its parameter, and where that is 0.006
        let across = if net.degree(ParamAxis::U) == 3 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        let old = net.points();
        let row: Vec<[f64; 3]> = (0..4)
            .map(|k| {
                *if across == ParamAxis::U {
                    old.get(k, 0)
                } else {
                    old.get(0, k)
                }
                .unwrap()
            })
            .collect();
        let down = row[0][2] > row[3][2];
        let knots = net.knot_vector(across).clone();
        let d = knots.domain();
        let up = if down { 1.0 - 0.0006 } else { 0.0006 };
        let c = scx_nurbs::NurbsCurve::new(knots, row, None)
            .unwrap()
            .elevate(1)
            .unwrap()
            .insert_knot(d.min() + d.length() * up, 4)
            .unwrap();
        let m = c.points().len();
        assert_eq!(m, 9);
        let next = if down { m - 2 } else { 1 };
        let at = |x: f64, k: usize| {
            let [_, y, z] = c.points()[k];
            [x, if x > 0.0 && k == next { y - by } else { y }, z]
        };
        let along = net
            .knot_vector(if across == ParamAxis::U {
                ParamAxis::V
            } else {
                ParamAxis::U
            })
            .clone();
        let first = old.get(0, 0).unwrap()[0];
        let ends = if first > 1.0 {
            [40.0, 0.0]
        } else {
            [0.0, 40.0]
        };
        let new = if across == ParamAxis::V {
            let p = ends.iter().flat_map(|x| (0..m).map(|k| at(*x, k)));
            let p = scx_nurbs_surface::Net::new(2, m, p.collect()).unwrap();
            scx_nurbs_surface::NurbsSurface::new(along, c.knot_vector().clone(), p, None)
        } else {
            let p = (0..m).flat_map(|k| ends.map(|x| at(x, k)));
            let p = scx_nurbs_surface::Net::new(m, 2, p.collect()).unwrap();
            scx_nurbs_surface::NurbsSurface::new(c.knot_vector().clone(), along, p, None)
        };
        let mut draft = body.edit();
        draft.face_mut(side).unwrap().surface = Surface::Nurbs(Arc::new(new.unwrap()));
        let body = draft.finish(&doc).unwrap().0;
        let edges = [10.0, 0.0].map(|z| {
            let mid = Point3::new(20.0, 0.0, z);
            body.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - mid).length() < 1e-6
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        });
        (body, edges, side)
    }

    /// Row PF7881, review 1248S: a side of points `(u + K(z), y(z), z)`, flat near its bottom and top
    /// and bowed by 1 between, over x from 0 to 2^19, `K` rising from 0 to `2^20` within 2^-14 of the
    /// bottom. The line picked leans by 2^-31, so that a ball of 10 is 6.1e-5 short of the bottom
    /// half way along and 6.1e-5 past it at x = 0; the foot's own `u` is -786432, where the bottom
    /// lies outside the side and the plane is far enough off. Read where the bottom is, it is
    /// refused, as with no shear. Under a level top a ball of 9.9 is short of the bottom
    /// in either net, and one 5e-6 short is not told from one that touches it.
    #[test]
    fn a_far_edge_is_read_where_a_sheared_net_has_it() {
        let low = 1.0 / 16384.0;
        let knots = scx_nurbs::KnotVector::new(
            3,
            [
                vec![0.0; 4],
                vec![low; 3],
                vec![4.0; 3],
                vec![7.0; 3],
                vec![11.0; 4],
            ]
            .concat(),
        )
        .unwrap();
        let reach = 2_097_152.0;
        let side = |shear: f64| {
            let mut row = vec![[0.0, 0.0, 0.0]];
            for (a, b, out, k) in [
                (0.0, low, 0.0, [0.0, 1.0, 1.0]),
                (low, 4.0, 0.0, [1.0; 3]),
                (4.0, 7.0, -1.0, [1.0; 3]),
                (7.0, 11.0, 0.0, [1.0; 3]),
            ] {
                let y = [out, out, 0.0];
                for (j, (y, k)) in y.into_iter().zip(k).enumerate() {
                    let at = [1.0 / 3.0, 2.0 / 3.0, 1.0][j];
                    row.push([shear * k, y, if j == 2 { b } else { a + (b - a) * at }]);
                }
            }
            let points = [-reach, reach]
                .iter()
                .flat_map(|u| row.iter().map(move |[x, y, z]| [x + u, *y, *z]))
                .collect();
            let net = scx_nurbs_surface::Net::new(2, row.len(), points).unwrap();
            let along = scx_nurbs::KnotVector::new(1, vec![-reach, -reach, reach, reach]).unwrap();
            Surface::Nurbs(Arc::new(
                scx_nurbs_surface::NurbsSurface::new(along, knots.clone(), net, None).unwrap(),
            ))
        };
        let (half, tol) = (262_144.0, 1e-5);
        let lean = 1.0 / 2_147_483_648.0;
        for shear in [1_048_576.0, 0.0] {
            for (lean, r, want) in [
                (lean, 10.0, false),
                (0.0, 9.9, true),
                (0.0, 10.0 - 5e-6, false),
            ] {
                let s = side(shear);
                let du = Vec3::new(1.0, 0.0, lean).normalized().unwrap().as_vec();
                let (across, by) = extruded(&s, du).unwrap();
                assert_eq!((across, by), (ParamAxis::V, Vec3::X * (2.0 * reach)));
                let n = Vec3::new(-lean, 0.0, 1.0).normalized().unwrap().as_vec();
                let o = Point3::new(0.5 * half, 0.0, 10.0);
                // the foot half way along, on the flat part: its height is the ball's centre's
                let z = 10.0 + lean * 0.5 * half - r;
                let uv = Point2::new(half - s.point(Point2::new(0.0, z)).x, z);
                assert!((s.point(uv) - Point3::new(half, 0.0, z)).length() < 1e-9);
                let foot = Foot {
                    uv,
                    across,
                    by,
                    plane: (o, n),
                    // the net's normal is out of the body, the plane's too
                    sides: [-1.0, -1.0],
                    r,
                    apart: 0.0,
                    leans: lean * 2.0 * half,
                };
                let here = Extent2d::from_bounds(uv.x, uv.y, uv.x, uv.y).unwrap();
                assert!(foot.stands(&s, here).unwrap().mag() < 1e-9);
                let rim = Extent2d::from_bounds(0.0, 0.0, 2.0 * half, 0.0).unwrap();
                let got = foot.short_of(&s, rim, tol);
                assert_eq!(got, Some(want), "shear {shear}, leaning {lean}, r {r}");
            }
        }
    }

    /// Row PF7881, review 1246L: over a knot span 0.006 wide a point moved by 3e-8 turns the side
    /// by 2e-5 at its bottom edge, so that a ball whose foot is 5e-5 short of that edge half way along
    /// is past it at the end. No line joining the net's points leans by 1e-9. Such a side is no
    /// extrusion and nothing is read of its foot. The same net without that is one, and there
    /// the ball is short of the edge by its own height, 7e-5, but not where that is within the zone.
    #[test]
    fn a_side_that_turns_along_the_edge_over_a_short_span_is_no_extrusion() {
        let doc = scx_brep::Document::default();
        // the ball that touches the bottom edge where the side's slope there is `s`
        let limit = |s: f64| 10.0 / (1.0 + s / (1.0 + s * s).sqrt());
        for (by, s, want) in [
            (0.0, 0.020_015, Some(true)),
            (0.0, 0.020_001, Some(false)),
            (3e-8, 0.020_015, None),
        ] {
            let (body, [e, rim], side) = knotted(doc, by);
            assert!(by / 40.0 < DIR_TOL);
            let r = limit(s);
            let ask = BlendAsk {
                edges: vec![e],
                size: crate::Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            let foot = extruded_foot(
                &body,
                e,
                side,
                (Vec3::X, 40.0),
                r,
                &[ask],
                &mut Budget::new(1_000_000),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let tol = body.resolution().zone().mm();
            let got = foot.map(|f| short_of(&body, side, [e, rim], &f, tol) == Some(true));
            assert_eq!(got, want, "moved by {by}, slope {s}");
        }
    }

    fn line(n: [f64; 2], c: f64) -> Line2 {
        Line2 {
            n: Vec2::new(n[0], n[1]),
            c,
        }
    }

    /// `body` with the plane net of `face` raised off itself by `by` at its middle alone, linearly from
    /// its border: a net whose poles lie on it, so it is held where it stands `by` off its plane.
    fn peaked(body: Brep, face: FaceId, by: f64) -> Brep {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let f = body.face(face).unwrap();
        let s = f.surface();
        let Surface::Nurbs(net) = s else {
            panic!("a net")
        };
        let over = net.domain();
        let n = s
            .normal(over.mid(), [scx_nurbs::Approach::Above; 2])
            .unwrap()
            .as_vec();
        let mut points = Vec::new();
        for i in [0.0, 0.5, 1.0] {
            for j in [0.0, 0.5, 1.0] {
                let q = Point2::new(over.x_interval().evaluate(i), over.y_interval().evaluate(j));
                let up = if i == 0.5 && j == 0.5 { by } else { 0.0 };
                points.push((s.point(q) + n * up).to_array());
            }
        }
        let knots = |e: Extent1d| {
            let k = vec![e.min(), e.min(), e.evaluate(0.5), e.max(), e.max()];
            KnotVector::new(1, k).unwrap()
        };
        let net = NurbsSurface::new(
            knots(over.x_interval()),
            knots(over.y_interval()),
            Net::new(3, 3, points).unwrap(),
            None,
        );
        let mut d = body.into_draft();
        d.face_mut(face).unwrap().surface = Surface::Nurbs(Arc::new(net.unwrap()));
        d.finish(&scx_brep::Document::default()).unwrap().0
    }

    /// The three contributors together, one of them seen past the cut of a closed net only (t2 1254T):
    /// a round of 3 beside a wall 2 high, the wall 4.9e-6 off its plane and an end 4.6e-6, and the top
    /// bowed by 1e-6 in the first span past the cut. The two are within the zone and the three are not:
    /// refused, with the knots from 0 and from `2^34`. With the top flat the count
    /// lets the round through, to the Boolean.
    #[test]
    fn a_bow_past_a_cut_counts_with_the_wall_and_the_end() {
        use scx_brep::op::{NoTrace, Proofs, Scratch, Settings};
        use scx_nurbs_surface::ParamAxis;
        let doc = scx_brep::Document::default();
        let far = scx_num::fmath::powi(2.0, 34);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for axis in [ParamAxis::U, ParamAxis::V] {
                for (base, bow) in [0.0, far, -far]
                    .into_iter()
                    .flat_map(|b| [(b, 1e-6), (b, 0.0)])
                {
                    let what = format!("{axis:?} from {base}, bow {bow}, {proofs:?}");
                    let (body, _) = crate::own_plane::tests::passing(
                        [8.0, 8.0, 2.0],
                        axis,
                        base,
                        1.0 / 128.0,
                        bow,
                    );
                    let on = |body: &Brep, at: Point3| {
                        body.faces()
                            .find(|f| {
                                let s = f.surface();
                                (s.point(f.uv_box().unwrap().mid()) - at).length() < 1e-4
                            })
                            .unwrap()
                            .id()
                    };
                    let (wall, end) = (
                        on(&body, Point3::new(4.0, 0.0, 1.0)),
                        on(&body, Point3::new(0.0, 4.0, 1.0)),
                    );
                    let body = peaked(peaked(body, wall, 4.9e-6), end, 4.6e-6);
                    let edge = body
                        .edges()
                        .find(|e| {
                            let m = e.start().point() + (e.end().point() - e.start().point()) * 0.5;
                            (m - Point3::new(4.0, 0.0, 2.0)).length() < 1e-9
                        })
                        .unwrap()
                        .id();
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let ask = BlendAsk {
                        edges: vec![edge],
                        section: Section::Circle,
                        size: crate::Size::Radius(Length::from_mm(3.0)),
                    };
                    let got = crate::blend_with(&body, &[ask], &BlendOptions::default(), cx);
                    println!("{what}: {:?}", got.as_ref().map(|_| "built"));
                    match got {
                        Ok(_) => assert!(bow == 0.0, "{what}: built"),
                        // (the far edge's refusal, with the size that fits where one is found)
                        Err(InsertError::TooLarge { fits, .. }) => {
                            assert!(bow > 0.0 && (1.9..2.0).contains(&fits), "{what}: {fits}");
                        }
                        Err(InsertError::Unrolled {
                            why: RollWhy::FarEdge { .. },
                            ..
                        }) if bow > 0.0 => {}
                        // (the Boolean refuses the nets with knots from 2^34: the ball was decided and
                        // counted before it)
                        Err(InsertError::KeptEdge { .. }) if bow == 0.0 && base != 0.0 => {}
                        Err(e) => panic!("{what}: {e:?}"),
                    }
                }
            }
        }
    }

    /// Row PF8174 (t2 1270K): a wall 3 thick with a window 30 wide under a ceiling at 45, open past one
    /// of its ends to a recess's wall 5 on, or with walls at both; every face a net, geometry promotion
    /// off. The ceiling's corner at `(1, 20)` stands 2e-7 high, within the resolution: a plane through
    /// any corner and the farthest from it leans along the picked edge, the section's own does not.
    /// The feet are read on the section's: the round that runs on is refused, wherever the ceiling's
    /// loop starts, and the one between two walls is built.
    #[test]
    fn a_kept_round_s_feet_are_read_on_its_section_s_planes() {
        use scx_brep::op::{NoTrace, Proofs, Scratch, Settings};
        use scx_planar::{Region, Segment};
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let prism = |outer: &[[f64; 2]], z: [f64; 2]| {
            let n = outer.len();
            let at = |i: usize| Point2::new(outer[i % n][0], outer[i % n][1]);
            let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
            let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
            let span = Span::new(mm(z[0]), mm(z[1]));
            extrude(
                &region,
                &Frame::WORLD,
                span,
                &mut scx_brep::op::PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body
        };
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_geometry_promotion_disabled(true);
        let recess = [
            [-1.0, -15.0],
            [4.0, -15.0],
            [4.0, 20.0],
            [1.0, 20.0],
            [1.0, 15.0],
            [-1.0, 15.0],
        ];
        let plain = [[-1.0, -15.0], [4.0, -15.0], [4.0, 15.0], [-1.0, 15.0]];
        for (window, runs_on) in [(&recess[..], true), (&plain[..], false)] {
            let wall = prism(
                &[[0.0, -25.0], [3.0, -25.0], [3.0, 30.0], [0.0, 30.0]],
                [0.0, 60.0],
            );
            let cut = boolean(
                &wall,
                &prism(window, [15.0, 45.0]),
                BooleanOp::Subtract,
                &mut scx_brep::op::PlainCx::new().cx(&doc),
            )
            .unwrap();
            let body = scx_bodyq::nurbs_twin(&cut.body, &[]).unwrap().body;
            let ceiling = |b: &Brep| {
                b.faces()
                    .find(|f| {
                        let on =
                            |u: scx_brep::Use<'_>| (u.edge().start().point().z - 45.0).abs() < 1e-3;
                        f.uses().all(on)
                    })
                    .unwrap()
                    .id()
            };
            for turn in 0..window.len() {
                for lift in [0.0, 2e-7] {
                    let what = format!("runs on {runs_on}, loop turned {turn}, lifted {lift}");
                    let id = ceiling(&body);
                    let corner = body
                        .vertices()
                        .find(|v| (v.point() - Point3::new(1.0, 20.0, 45.0)).length() < 1e-9)
                        .map(scx_brep::Vertex::id);
                    assert_eq!(corner.is_some(), runs_on, "{what}");
                    let mut d = body.clone().into_draft();
                    if let Some(v) = corner {
                        d.vertex_mut(v).unwrap().point.z += lift;
                    }
                    d.face_mut(id).unwrap().loops[0].uses.rotate_left(turn);
                    let b = d.finish(&doc).unwrap().0;
                    let edge = b
                        .edges()
                        .find(|e| {
                            let m = e.start().point() + (e.end().point() - e.start().point()) * 0.5;
                            (m - Point3::new(0.0, 0.0, 45.0)).length() < 1e-9
                        })
                        .unwrap()
                        .id();
                    let asks = [BlendAsk {
                        edges: vec![edge],
                        section: Section::Circle,
                        size: crate::Size::Radius(mm(5.0)),
                    }];
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let mut budget = Budget::unlimited();
                    let plan =
                        crate::plan::plan(&b, &asks, b.resolution().zone(), &mut budget, &stop)
                            .unwrap();
                    let opts = BlendOptions::default();
                    let Some(Settled::Kept { touch, .. }) =
                        settled(&b, &plan, &asks, &opts, &mut budget, cx).unwrap()
                    else {
                        panic!("{what}: not kept");
                    };
                    assert_eq!(touch.nets.len(), 2, "{what}");
                    let mut asked = |nets: &[(FaceId, Point3, Vec3)]| {
                        crate::insert::kept_over_foot(
                            &b,
                            &plan,
                            &asks,
                            (edge, nets),
                            &mut budget,
                            cx,
                        )
                    };
                    let guard = asked(&touch.nets);
                    // a support that leans along the edge gives no band: that is not clear
                    let leans = Vec3::new(0.0, 5.7e-9, 0.0);
                    let lost: Vec<_> = touch
                        .nets
                        .iter()
                        .map(|&(f, p, n)| (f, p, n + leans))
                        .collect();
                    let lost = asked(&lost);
                    assert!(
                        matches!(
                            lost,
                            Err(InsertError::Unrolled {
                                why: RollWhy::WallFoot { .. },
                                ..
                            })
                        ),
                        "{what}: {lost:?}"
                    );
                    let made = crate::blend_with(&b, &asks, &opts, cx);
                    if runs_on {
                        assert!(
                            matches!(guard, Err(InsertError::IntoMaterial { .. })),
                            "{what}: {guard:?}"
                        );
                        assert!(
                            matches!(
                                made,
                                Err(InsertError::IntoMaterial { .. } | InsertError::TooLarge { .. })
                            ),
                            "{what}: {:?}",
                            made.map(|_| "built")
                        );
                    } else {
                        assert!(guard.is_ok(), "{what}: {guard:?}");
                        assert!(made.is_ok(), "{what}: {:?}", made.map(|_| "built"));
                    }
                }
            }
        }
    }

    /// Row PF6114: a quarter circle of radius 15 about the axis, whose box has a corner at
    /// 21.2, is open in the band past a contact circle at 14.5 and not past one at 19.05 or a
    /// zone beside it, and the other way round for a contact swept outward: as an
    /// arc and as its rational net. A quarter circle off the axis, 15 to 22 from it, is open
    /// past 19.05 at a point that lies there. No proof of sharpness is asked.
    #[test]
    fn a_curve_is_open_in_the_band_only_where_a_point_of_it_lies_there() {
        let arc = |x: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(scx_curve::Circle::new(f, Length::from_mm(15.0), Sense::Forward).unwrap())
        };
        let over = Extent1d::new(0.0, core::f64::consts::FRAC_PI_2).unwrap();
        let open = |c: &Curve, over: &Extent1d, band: (f64, bool)| {
            open_in_band(
                c,
                over,
                None,
                (Point3::ORIGIN, Vec3::Z),
                band,
                1e-6,
                &mut Budget::new(1_000_000),
                &Stop::new(),
            )
            .unwrap()
        };
        for net in [false, true] {
            let (c, over_c) = if net {
                let n = arc(0.0).nurbs_over(over).unwrap();
                let d = n.domain();
                (Curve::Nurbs(Arc::new(n)), d)
            } else {
                (arc(0.0), over)
            };
            for band in [
                (19.05, false),
                (15.0 + 1e-5, false),
                (14.5, true),
                (15.0 - 1e-5, true),
            ] {
                assert_eq!(open(&c, &over_c, band), None, "{net} {band:?}");
            }
            for band in [(14.5, false), (19.05, true)] {
                assert!(
                    open(&c, &over_c, band).is_some_and(|o| o.inside),
                    "{net} {band:?}"
                );
            }
        }
        let at = open(&arc(7.0), &over, (19.05, false)).unwrap();
        let q = arc(7.0).point(at.t);
        assert!(
            at.inside && scx_num::fmath::hypot(q.x, q.y) > 19.05,
            "{at:?} {q:?}"
        );
        let mut spent = Budget::new(0);
        assert!(matches!(
            open_in_band(
                &arc(0.0),
                &over,
                None,
                (Point3::ORIGIN, Vec3::Z),
                (14.5, false),
                1e-6,
                &mut spent,
                &Stop::new()
            ),
            Err(InsertError::Exhausted(_))
        ));
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            open_in_band(
                &arc(0.0),
                &over,
                None,
                (Point3::ORIGIN, Vec3::Z),
                (14.5, false),
                1e-6,
                &mut Budget::new(100),
                &stop
            ),
            Err(InsertError::Stopped)
        ));
    }

    /// Row PF6114 (t2 1222oK): an arc 15 round about `(7, 0)`, from `(22, 0)` to `(7, 15)`, is
    /// farthest from the axis at its one end, 22, and nearest at its other, `sqrt(274)`. A band
    /// 2e-6 past either end's distance holds that end, though most of the arc is clear of it,
    /// and one 2e-6 short of it holds nothing: no vertex is asked where the arc ends.
    #[test]
    fn an_arc_farthest_or_nearest_at_an_end_is_open_there_alone() {
        let f = Frame::new(Point3::new(7.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let c = scx_curve::Circle::new(f, Length::from_mm(15.0), Sense::Forward).unwrap();
        let c = Curve::Circle(c);
        let over = Extent1d::new(0.0, core::f64::consts::FRAC_PI_2).unwrap();
        let axis = (Point3::ORIGIN, Vec3::Z);
        let (far, near) = (22.0, 274.0_f64.sqrt());
        for (band, open) in [
            ((far - 2e-6, false), Some(over.min())),
            ((far + 2e-6, false), None),
            ((near + 2e-6, true), Some(over.max())),
            ((near - 2e-6, true), None),
        ] {
            let got = open_in_band(
                &c,
                &over,
                None,
                axis,
                band,
                1e-6,
                &mut Budget::new(1_000_000),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(got.is_some(), open.is_some(), "{band:?}: {got:?}");
            if let (Some(got), Some(end)) = (got, open) {
                assert!(
                    got.inside && (got.t - end).abs() < 1e-2,
                    "{band:?}: {got:?}"
                );
                let whole = from_axis(&c, (over.min(), over.max()), axis);
                assert!(!clear_of(whole, band), "{band:?}: {whole:?}");
            }
        }
        // the first test alone clears the arc of a contact far off
        for band in [(40.0, false), (5.0, true)] {
            let whole = from_axis(&c, (over.min(), over.max()), axis);
            assert!(clear_of(whole, band), "{band:?}: {whole:?}");
        }
    }

    /// The plate's section (#30466): the top `y = t` kept, the wall `x = 0` left, its rim the
    /// bottom edge `(0, 0)`. A round of `r` past `t` touches the top at `xc = sqrt(r² - (r -
    /// t)²)`, its centre `(xc, t - r)`, and passes through the rim.
    #[test]
    fn the_plate_s_ball_is_tangent_to_the_top_and_through_the_bottom_edge() {
        let t = 10.0;
        for r in [20.0, 50.0, 90.0, 500.0] {
            // the wall x = 0 (normal -x), the top y = t (normal +y)
            let lines = [line([-1.0, 0.0], 0.0), line([0.0, 1.0], t)];
            let c2 = Point2::new(r, t - r);
            let rims: [&[Point2]; 2] = [&[Point2::new(0.0, 0.0)], &[Point2::new(100.0, t)]];
            let o = decide(lines, c2, r, rims, 1e-5).expect("kept");
            let xc = (r * r - (r - t) * (r - t)).sqrt();
            assert!((o.centre.x - xc).abs() <= 1e-9 * r, "{r}: {:?}", o.centre);
            assert!(
                (o.centre.y - (t - r)).abs() <= 1e-9 * r,
                "{r}: {:?}",
                o.centre
            );
            assert!(o.touches[1].is_none() && o.touches[0].is_some());
        }
    }

    /// Past the bound `(L² + t²) / 2t` the ball touching the bottom edge would land on the top
    /// past its own far edge: not kept.
    #[test]
    fn past_the_bound_the_ball_is_not_kept() {
        let (t, l) = (10.0, 100.0);
        let bound = (l * l + t * t) / (2.0 * t);
        let lines = [line([-1.0, 0.0], 0.0), line([0.0, 1.0], t)];
        let rims: [&[Point2]; 2] = [&[Point2::new(0.0, 0.0)], &[Point2::new(l, t)]];
        let r = bound + 10.0;
        assert!(decide(lines, Point2::new(r, t - r), r, rims, 1e-5).is_none());
        let r = bound - 10.0;
        assert!(decide(lines, Point2::new(r, t - r), r, rims, 1e-5).is_some());
    }

    /// A ball passing inside the rim by less than the tolerance (rig `fillets/5158`'s r 10.01 on
    /// a 10 wall, 5e-6 inside) keeps it as any other does: `xc = sqrt(r² - (r - t)²)` (row
    /// PF8630; the pin rolls past).
    #[test]
    fn a_round_a_hair_past_its_wall_is_kept() {
        let (t, r) = (10.0, 10.01);
        let lines = [line([-1.0, 0.0], 0.0), line([0.0, 1.0], t)];
        let rims: [&[Point2]; 2] = [&[Point2::new(0.0, 0.0)], &[Point2::new(20.0, t)]];
        let o = decide(lines, Point2::new(r, t - r), r, rims, 1e-5).expect("kept");
        let xc = (r * r - (r - t) * (r - t)).sqrt();
        assert!((o.centre.x - xc).abs() <= 1e-9 * r, "{:?}", o.centre);
        assert!(o.touches[0].is_some() && o.touches[1].is_none());
    }

    /// The ball of review 1220zzJG, `R 5` about `(54, 0, 10)`: its box reaches `rho` from at
    /// most 49 (the ball's own nearest) to the far corner, `z` 5 to 15, about the `z` axis.
    #[test]
    fn a_box_s_reach_holds_the_ball_inside_it() {
        let bx = scx_num::extent3d::Extent3d::from_corners(
            Point3::new(49.0, -5.0, 5.0),
            Point3::new(59.0, 5.0, 15.0),
        )
        .expect("box");
        let [r0, r1, z0, z1] =
            box_reach(&bx, (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)));
        assert!((0.0..=49.0).contains(&r0), "{r0}");
        assert!(
            (r1 - (59.0_f64 * 59.0 + 25.0).sqrt()).abs() <= 1e-12,
            "{r1}"
        );
        assert!(
            (z0 - 5.0).abs() <= 1e-12 && (z1 - 15.0).abs() <= 1e-12,
            "{z0} {z1}"
        );
    }

    /// A round whose rail stays on the wall passes no rim.
    #[test]
    fn a_round_that_fits_passes_no_rim() {
        let (t, r) = (10.0, 6.0);
        let lines = [line([-1.0, 0.0], 0.0), line([0.0, 1.0], t)];
        let rims: [&[Point2]; 2] = [&[Point2::new(0.0, 0.0)], &[Point2::new(20.0, t)]];
        assert!(decide(lines, Point2::new(r, t - r), r, rims, 1e-5).is_none());
    }

    /// Row PF7858: two blends about one axis are held against each other by their sections only
    /// where their turns share an angle, whichever way each arc and its axis runs.
    #[test]
    fn arcs_about_one_axis_meet_only_where_they_share_an_angle() {
        let section = |z: f64| {
            vec![
                Point2::new(20.0, z),
                Point2::new(17.0, z),
                Point2::new(20.0, z - 4.0),
            ]
        };
        let about = |a: Vec3, z: f64, turn: Option<(f64, f64)>| Turning {
            axis: (Point3::ORIGIN, a),
            section: section(z),
            turn: turn.map(|t| (Vec3::X, t)),
        };
        let half = about(Vec3::Z, 0.0, Some((0.0, 3.0)));
        // the other side of the axis, forward, backward and about the axis reversed
        assert_eq!(half.apart(&about(Vec3::Z, 0.0, Some((3.1, 3.0)))), None);
        assert_eq!(half.apart(&about(Vec3::Z, 0.0, Some((-0.1, -3.0)))), None);
        assert_eq!(half.apart(&about(-Vec3::Z, 0.0, Some((0.1, 3.0)))), None);
        // on into the same angles, or all the way round
        for other in [
            about(Vec3::Z, 0.0, Some((2.9, 1.0))),
            // (its heights count down)
            about(-Vec3::Z, 4.0, Some((-0.1, 3.0))),
            about(Vec3::Z, 0.0, None),
        ] {
            // (a section stands 1 thick)
            assert!(half.apart(&other).unwrap() < -0.9);
        }
        // one over the other: 5 up, 4 deep
        let above = half.apart(&about(Vec3::Z, 5.0, None)).unwrap();
        assert!((above - 1.0).abs() < 1e-12, "{above}");
        // about another axis neither says anything
        let mut beside = about(Vec3::Z, 0.0, None);
        beside.axis.0 = Point3::new(1.0, 0.0, 0.0);
        assert_eq!(half.apart(&beside), None);
    }

    /// Row PF7858: prisms are as far apart as the plane that parts them best says: end to end, side by
    /// side, touching and overlapped, and where only a direction across two of their edges parts them.
    #[test]
    fn prisms_are_parted_by_a_plane_or_overlap() {
        let wedge = |x: f64, y: [f64; 2]| {
            let at = [[x, 0.0, 0.0], [x + 3.0, 0.0, 0.0], [x, 0.0, -4.0]];
            Hull::prism(&at.map(|[x, y, z]| Point3::new(x, y, z)), Vec3::Y, &[y; 3])
        };
        let one = wedge(0.0, [0.0, 10.0]);
        for (other, apart) in [
            (wedge(0.0, [30.0, 40.0]), 20.0),
            (wedge(5.0, [0.0, 10.0]), 2.0),
            (wedge(3.0, [0.0, 10.0]), 0.0),
            (wedge(0.0, [9.0, 40.0]), -1.0),
        ] {
            let got = one.apart(&other);
            assert!((got - apart).abs() < 1e-12, "{got}, not {apart}");
        }
        // two bars crossed at a slant, 1 apart along the common normal of their edges
        let bar = |o: Point3, u: Vec3, side: Vec3, up: Vec3| {
            Hull::prism(&[o, o + side + up, o - side + up], u, &[[-9.0, 9.0]; 3])
        };
        let low = bar(Point3::ORIGIN, Vec3::X, Vec3::Y, -Vec3::Z);
        let high = bar(Point3::new(0.0, 0.0, 1.0), Vec3::Y, Vec3::X, Vec3::Z);
        assert!((low.apart(&high) - 1.0).abs() < 1e-12);
    }

    /// Row PF7858, review 1267W: a circle of 17 beside an arc of 20 that ends at a plane 5 off the axis
    /// ends at that plane too, at `asin(5 / 17)` and not at the arc's own `asin(5 / 20)`: on by the
    /// difference where the plane stands behind the axis, short by it where before. A plane
    /// the circle never meets leaves it all of its turn, and one square to the axis ends nothing.
    #[test]
    fn a_circle_turns_on_to_the_plane_its_arc_ends_at() {
        let (at, asin) = (Point3::new, |x: f64| {
            scx_num::fmath::atan2(x, (1.0 - x * x).sqrt())
        });
        let (inner, outer) = (asin(5.0 / 17.0), asin(0.25));
        let about = |sense: f64| ((Point3::ORIGIN, Vec3::Z), sense);
        for (y, sense, want) in [
            (-5.0, -1.0, inner - outer),
            (5.0, -1.0, outer - inner),
            (-5.0, 1.0, outer - inner),
        ] {
            let p = at(375.0_f64.sqrt(), y, 0.0);
            // the same azimuth on the circle of 17
            let q = at(p.x * 0.85, p.y * 0.85, -3.0);
            let got = turn_to_plane(q, about(sense), (p, Vec3::Y)).unwrap();
            assert!((got - want).abs() < 1e-12, "{y}: {got}, not {want}");
        }
        let (p, q) = (at(18.0, 0.0, 0.0), at(0.0, 17.0, 0.0));
        let half = Some(core::f64::consts::PI);
        assert_eq!(turn_to_plane(q, about(1.0), (p, Vec3::X)), half);
        assert_eq!(turn_to_plane(q, about(1.0), (p, Vec3::Z)), None);
    }

    /// Row PF7858, review 1267W: a boss of 17 on a disc of 20, both cut at `y`: what stands on the
    /// boss's foot is what lies on it where the disc's rim takes it, on to the cut, 1 degree inside its
    /// end and not 1 outside, nor on the far side of the axis. Uncut, all of the circle is its foot.
    #[test]
    fn an_arc_s_foot_is_its_own_run_of_the_circle() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_testkit::bodies::made;
        let doc = scx_brep::Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let frame =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let disc = made::cylinder(&frame(0.0, 0.0, -10.0), mm(20.0), mm(10.0), &doc);
        let boss = made::cylinder(&frame(0.0, 0.0, 0.0), mm(17.0), mm(5.0), &doc);
        let whole = boolean(
            &disc.unwrap().body,
            &boss.unwrap().body,
            BooleanOp::Union,
            cx,
        )
        .unwrap()
        .body;
        let up = Vec3::Z;
        let on = |b: &Brep, degrees: f64| {
            let arc = |rho: f64| {
                b.edges()
                    .find(|e| match e.shape() {
                        EdgeShape::Curve {
                            curve: Curve::Circle(c),
                            ..
                        } => {
                            c.frame().origin().z.abs() < 1e-9
                                && (c.radius().mm() - rho).abs() < 1e-9
                        }
                        _ => false,
                    })
                    .unwrap()
                    .id()
            };
            let turn = degrees.to_radians();
            let radial = Vec3::X * scx_num::fmath::cos(turn) + Vec3::Y * scx_num::fmath::sin(turn);
            let at = |rho: f64, z: f64| Point3::ORIGIN + radial * rho + up * z;
            let [e, foot] = [arc(20.0), arc(17.0)];
            assert!(!on_foot(b, e, foot, at(17.01, 0.0)) && !on_foot(b, e, foot, at(17.0, 0.01)));
            on_foot(b, e, foot, at(17.0, 0.0))
        };
        for degrees in [0.0, 90.0, 200.0, 270.0] {
            assert!(on(&whole, degrees), "whole, {degrees}");
        }
        for y in [0.0, 5.0, -5.0] {
            let away = made::block(
                &frame(-30.0, y - 40.0, -20.0),
                [mm(60.0), mm(40.0), mm(40.0)],
                &doc,
            )
            .unwrap()
            .body;
            let cut = boolean(&whole, &away, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            let end = scx_num::fmath::asin(y / 17.0).to_degrees();
            for (degrees, want) in [
                (end + 1.0, true),
                (end - 1.0, false),
                (90.0, true),
                (270.0, false),
                (181.0 - end, false),
                (179.0 - end, true),
            ] {
                assert_eq!(on(&cut, degrees), want, "cut at {y}, {degrees}");
            }
        }
    }

    /// Row PF7858, review 1274R: two pieces of a foot that runs on `d` past both ends of a run of `l`,
    /// each in its two places from the run's start, whichever way the run and the pieces turn. One
    /// place of each reaches into the run, and there they meet half way.
    #[test]
    fn a_piece_of_a_foot_lies_on_the_run_in_one_place() {
        let (l, d) = (3.646_953, 0.045_852);
        for start in [0.0, 1.0, -3.0] {
            for way in [1.0, -1.0] {
                for own in [1.0, -1.0] {
                    let piece = |[from, to]: [f64; 2]| {
                        let (from, to) = if own * way > 0.0 {
                            (from, to)
                        } else {
                            (to, from)
                        };
                        let ends =
                            along_turn((start, way * l), (start + way * from, way * (to - from)));
                        let on: Vec<_> = ends
                            .into_iter()
                            .filter(|[a, b]| *b > 1e-9 && *a < l - 1e-9)
                            .collect();
                        assert_eq!(on.len(), 1, "{ends:?}");
                        on[0]
                    };
                    for (at, want) in [
                        ([-d, 0.5 * l], [-d, 0.5 * l]),
                        ([0.5 * l, l + d], [0.5 * l, l + d]),
                    ] {
                        let got = piece(at);
                        let off = (got[0] - want[0]).abs().max((got[1] - want[1]).abs());
                        assert!(off < 1e-12, "{start}, {way}, {own}: {got:?}, not {want:?}");
                    }
                }
            }
        }
    }

    /// Row PF7858, review 1276M: a straight tangent 0.024 long on a half disc of 17 stands off its circle by
    /// 1.69e-5 at its end and less than 1e-5 at two thirds: no piece of that circle, though points short of
    /// its end say so. The arc is. A circle is told from
    /// another by its axis, its centre and its radius.
    #[test]
    fn a_short_tangent_is_no_piece_of_a_rim() {
        use scx_brep::op::PlainCx;
        use scx_planar::{Region, Segment};
        let (doc, tol) = (scx_brep::Document::default(), 1e-5);
        let q = Point2::new;
        // up the tangent at (17, 0), on round the circle about its foot, back along a chord
        let up = 0.024;
        let segs = vec![
            Segment::line(q(17.0, -up), q(17.0, 0.0)),
            Segment::arc(q(0.0, 0.0), q(17.0, 0.0), q(-17.0, 0.0), Sense::Forward),
            Segment::line(q(-17.0, 0.0), q(17.0, -up)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let b = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let at = |p: Point3| {
            b.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - p).length() < 1e-9
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        };
        let arc = at(Point3::new(0.0, 17.0, 0.0));
        let tangent = at(Point3::new(17.0, -0.5 * up, 0.0));
        assert!(piece_of(&b, arc, arc, tol));
        assert!(!piece_of(&b, tangent, arc, tol));
        let circle = |o: Point3, z: Vec3, r: f64| {
            let frame = Frame::new(o, z, Vec3::X).unwrap();
            scx_curve::Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let own = circle(Point3::ORIGIN, Vec3::Z, 17.0);
        for (o, z, r, want) in [
            (Point3::ORIGIN, Vec3::Z, 17.0, true),
            (Point3::ORIGIN, -Vec3::Z, 17.0, true),
            (Point3::ORIGIN, Vec3::Y, 17.0, false),
            (Point3::ORIGIN, Vec3::Z, 17.0 + 3.0 * tol, false),
            (Point3::new(0.0, 0.0, 3.0 * tol), Vec3::Z, 17.0, false),
            (Point3::new(0.0, 3.0 * tol, 0.0), Vec3::Z, 17.0, false),
        ] {
            assert_eq!(
                one_circle(&own, &circle(o, z, r), tol),
                want,
                "{o:?} {z:?} {r}"
            );
        }
    }

    /// Row PF7858, review 1276M: a boss of 17 on a disc of 20, cut 5 short of the axis, its foot broken by a
    /// rib 2 wide, and a pocket in the ring at radii 18 to 19, 40 to 50 degrees round. The pocket's lips are
    /// arcs about the axis within reach of a chamfer of 4, along a part of the run, and no feet. The foot is
    /// read behind them, whether a lip or the foot has the lower number. (The chamfer itself is refused, the
    /// pocket in its way, so this asks the reader.)
    #[test]
    fn a_pocket_s_lip_does_not_hide_a_broken_foot() {
        use scx_brep::op::PlainCx;
        use scx_testkit::bodies::made;
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let frame = |x: f64, y: f64, z: f64, turn: f64| {
            let x_axis = Vec3::X * scx_num::fmath::cos(turn) + Vec3::Y * scx_num::fmath::sin(turn);
            Frame::new(Point3::new(x, y, z), Vec3::Z, x_axis).unwrap()
        };
        let round = |r: f64, z: f64, h: f64| {
            made::cylinder(&frame(0.0, 0.0, z, 0.0), mm(r), mm(h), &doc)
                .unwrap()
                .body
        };
        let block = |at: Frame, size: [f64; 3]| made::block(&at, size.map(mm), &doc).unwrap().body;
        let with = |a: &Brep, b: &Brep, op: BooleanOp| {
            boolean(a, b, op, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let (add, less, both) = (BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect);
        // between the radials at 40 and 50 degrees: left of the one, right of the other
        let [low, high] = [40.0_f64, 50.0].map(f64::to_radians);
        let left = block(frame(0.0, 0.0, -1.0, low), [30.0, 30.0, 2.0]);
        let right = block(
            frame(0.0, 0.0, -1.0, high - core::f64::consts::FRAC_PI_2),
            [30.0, 30.0, 2.0],
        );
        let ring = with(&round(19.0, -1.0, 2.0), &round(18.0, -2.0, 4.0), less);
        let pocket = with(&with(&ring, &left, both), &right, both);
        let disc = round(20.0, -10.0, 10.0);
        let rib = block(frame(-1.0, 0.0, 0.0, 0.0), [2.0, 18.0, 5.0]);
        let boss = with(&round(17.0, 0.0, 5.0), &rib, add);
        let away = block(frame(-30.0, -55.0, -11.0, 0.0), [60.0, 60.0, 30.0]);
        let holed = with(&disc, &pocket, less);
        let mut lip_first = Vec::new();
        for (what, b) in [
            (
                "pocket last",
                with(&with(&with(&disc, &boss, add), &away, less), &pocket, less),
            ),
            ("pocket first", with(&with(&holed, &boss, add), &away, less)),
            ("boss on it", with(&with(&boss, &holed, add), &away, less)),
        ] {
            let arcs = |rho: f64| -> Vec<EdgeId> {
                b.edges()
                    .filter(|e| match e.shape() {
                        EdgeShape::Curve {
                            curve: Curve::Circle(c),
                            ..
                        } => {
                            c.frame().origin().z.abs() < 1e-9
                                && (c.radius().mm() - rho).abs() < 1e-9
                        }
                        _ => false,
                    })
                    .map(scx_brep::Edge::id)
                    .collect()
            };
            let (rim, feet) = (arcs(20.0), arcs(17.0));
            let lips = [arcs(18.0), arcs(19.0)].concat();
            assert_eq!((rim.len(), feet.len(), lips.len()), (1, 2, 2), "{what}");
            lip_first.push(lips.iter().min() < feet.iter().min());
            let ask = BlendAsk {
                edges: rim.clone(),
                section: Section::Chord,
                size: crate::Size::Chamfer(Chamfer::Equal(mm(4.0))),
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let far = foot_beside(&b, &ask, (rim[0], &[]), &mut budget, &stop)
                .unwrap()
                .unwrap_or_else(|| panic!("{what}: no foot, lips {lips:?}, feet {feet:?}"));
            assert!(feet.contains(&far.edge), "{what}: {far:?}");
            assert!(far.slanted && !far.outer, "{what}: {far:?}");
        }
        assert!(
            lip_first.contains(&true) && lip_first.contains(&false),
            "both orders: {lip_first:?}"
        );
    }

    /// A step 0.5 high, its flat 0.8 deep before a wall, its edge rounded by 1: that passes the step's own
    /// foot and the wall's. With the step's foot picked too the wall's is the one named (1304Y).
    #[test]
    fn a_picked_foot_does_not_hide_the_one_past_the_other_face() {
        use scx_brep::op::PlainCx;
        let (doc, mm) = (scx_brep::Document::default(), Length::from_mm);
        let block = |at: [f64; 3], size: [f64; 3]| {
            let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            scx_testkit::bodies::made::block(&frame, size.map(mm), &doc)
                .unwrap()
                .body
        };
        let add = |a: &Brep, b: &Brep| {
            boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let base = block([0.0; 3], [10.0, 10.8, 3.0]);
        let step = add(&base, &block([0.0, 6.0, 3.0], [10.0, 4.8, 0.5]));
        let b = add(&step, &block([0.0, 6.8, 3.0], [10.0, 4.0, 5.5]));
        let at = |y: f64, z: f64| {
            let near = |p: Point3| (p.y - y).abs() < 1e-9 && (p.z - z).abs() < 1e-9;
            let mut on = b
                .edges()
                .filter(|e| near(e.start().point()) && near(e.end().point()));
            on.next().map(scx_brep::Edge::id).unwrap()
        };
        let (top, foot, wall) = (at(6.0, 3.5), at(6.0, 3.0), at(6.8, 3.5));
        let ask = BlendAsk {
            edges: vec![top],
            section: Section::Circle,
            size: crate::Size::Radius(mm(1.0)),
        };
        let named = |picks: &[EdgeId]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            foot_beside(&b, &ask, (top, picks), &mut budget, &stop)
                .unwrap()
                .map(|f| f.edge)
        };
        assert!([foot, wall].map(Some).contains(&named(&[top])));
        assert_eq!(named(&[top, foot]), Some(wall));
        assert_eq!(named(&[top, wall]), Some(foot));
        assert_eq!(named(&[top, foot, wall]), None);
    }

    /// Review 1381X: a straight edge run at `s = (t + t^2) / 2` on the patch `(u, v, u v)`, whose normal
    /// there turns by 45 degrees: 6.1 degrees between half the line and half the parameter. It has no one
    /// normal, run either way. The same run on `(u, v, v^2)` has one.
    #[test]
    fn a_net_s_normal_beside_a_line_is_read_only_where_it_is_one_all_along() {
        let line = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let bent = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = |v: &scx_nurbs::KnotVector, rows: Vec<[f64; 3]>| {
            let n = scx_nurbs_surface::Net::new(2, rows.len() / 2, rows).unwrap();
            let s = scx_nurbs_surface::NurbsSurface::new(line.clone(), v.clone(), n, None);
            Surface::Nurbs(Arc::new(s.unwrap()))
        };
        let turning = net(
            &line,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 1.0],
            ],
        );
        let straight = net(
            &bent,
            [0.0, 1.0]
                .into_iter()
                .flat_map(|x| [[x, 0.0, 0.0], [x, 0.5, 0.0], [x, 1.0, 1.0]])
                .collect(),
        );
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let constant_normal = |s: &Surface, on: (&Curve2, Extent1d), at: (Point3, f64)| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            constant_normal(s, on, at, &mut Meter::new(&mut budget, &stop)).unwrap()
        };
        for poles in [[0.0, 0.25, 1.0], [1.0, 0.25, 0.0]] {
            let along = |v: f64| {
                let p = poles.map(|u| [u, v]).to_vec();
                let c = scx_nurbs::NurbsCurve::new(bent.clone(), p, None).unwrap();
                Curve2::Nurbs(Arc::new(c))
            };
            let half = Point3::new(0.375, 0.0, 0.0);
            let (low, high) = (along(0.0), along(1.0));
            assert_eq!(constant_normal(&turning, (&low, over), (half, 1e-9)), None);
            let top = Point3::new(0.375, 1.0, 1.0);
            let n = constant_normal(&straight, (&high, over), (top, 1e-9)).unwrap();
            let want = Vec3::new(0.0, -2.0, 1.0) / 5.0_f64.sqrt();
            assert!((n - want).length() < 1e-12, "{n:?}");
            // the image of another line
            assert_eq!(
                constant_normal(&straight, (&high, over), (half, 1e-9)),
                None
            );
        }
    }

    /// Review 1385U: the look along a straight edge is paid by what it reads, and a short grant or a stop
    /// ends it inside. A trim of 4,000 spans in one line along `(u, v, v^2)` has that net's one normal
    /// there. A flat strip of 4,000 spans whose last but one control point stands off it has none, which
    /// only its far end says.
    #[test]
    fn the_look_along_a_straight_edge_is_paid_by_what_it_reads() {
        let many = 4000_u32;
        let knots = |n: u32| {
            let mut k = vec![0.0; 2];
            k.extend((1..n).map(f64::from));
            k.extend([f64::from(n); 2]);
            scx_nurbs::KnotVector::new(1, k).unwrap()
        };
        let bent = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = |u: scx_nurbs::KnotVector, v: scx_nurbs::KnotVector, rows: Vec<[f64; 3]>| {
            let n = scx_nurbs_surface::Net::new(2, rows.len() / 2, rows).unwrap();
            let s = scx_nurbs_surface::NurbsSurface::new(u, v, n, None);
            Surface::Nurbs(Arc::new(s.unwrap()))
        };
        let parabola = [0.0, 1.0].into_iter();
        let parabola = parabola.flat_map(|x| [[x, 0.0, 0.0], [x, 0.5, 0.0], [x, 1.0, 1.0]]);
        let parabola = net(knots(1), bent, parabola.collect());
        let split = |spans: u32| {
            let along = |i: u32| [f64::from(i) / f64::from(spans), 1.0];
            let c = (0..=spans).map(along).collect();
            Curve2::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(knots(spans), c, None).unwrap(),
            ))
        };
        let mut strip: Vec<[f64; 3]> = (0..2)
            .flat_map(|i| (0..=many).map(move |j| [f64::from(i), f64::from(j), 0.0]))
            .collect();
        strip[2 * many as usize][2] = 0.1;
        let strip = net(knots(1), knots(many), strip);
        let ruling = scx_curve::Line2::new(Point2::new(0.5, 0.0), Vec2::new(0.0, 1.0)).unwrap();
        let ruling = Curve2::Line(ruling);

        let look = |s: &Surface, on: &Curve2, spans: u32, at: Point3, [grant, halt]: [u64; 2]| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let mut m = Meter::new(&mut budget, &stop);
            m.halt = halt;
            let over = Extent1d::new(0.0, f64::from(spans)).unwrap();
            let n = constant_normal(s, (on, over), (at, 1e-9), &mut m);
            (n, budget.used())
        };
        let top = Point3::new(0.5, 1.0, 1.0);
        let half = Point3::new(0.5, 0.5 * f64::from(many), 0.0);
        let normal = Vec3::new(0.0, -2.0, 1.0) / 5.0_f64.sqrt();
        let trim = split(many);
        let all = [u64::MAX; 2];
        let few = look(&parabola, &split(many / 4), many / 4, top, all).1;
        for (s, on, at, want) in [
            (&parabola, &trim, top, Some(normal)),
            (&strip, &ruling, half, None),
        ] {
            let (n, used) = look(s, on, many, at, all);
            let n = n.unwrap();
            assert_eq!(n.is_some(), want.is_some());
            if let (Some(n), Some(want)) = (n, want) {
                assert!((n - want).length() < 1e-12, "{n:?}");
                assert!(used < 5 * few, "{used} for {few}");
            }
            assert!(used >= u64::from(many), "{used}");
            for part in [1, 700, used / 2, used - 100] {
                let (short, _) = look(s, on, many, at, [part, u64::MAX]);
                assert!(
                    matches!(short, Err(InsertError::Exhausted(_))),
                    "{part} of {used}"
                );
                let (halted, spent) = look(s, on, many, at, [u64::MAX, part]);
                assert!(
                    matches!(halted, Err(InsertError::Stopped)),
                    "{part} of {used}"
                );
                assert!(spent <= part + 68, "{spent} for {part}");
            }
        }
    }

    /// Review 1387R: beside a closed net, a square tube along x of 1 or 1,000 spans a side, the look reads
    /// a trim on another turn as on the net's own. Within one side it has that side's normal, across a
    /// corner none, and a box of any number of turns, or too far out for its turn to be told, costs no
    /// more than once round. A short grant and a stop end the walk over a side inside it.
    #[test]
    fn the_look_beside_a_closed_net_reads_no_more_than_once_round() {
        let knots = |n: u32| {
            let mut k = vec![0.0; 2];
            k.extend((1..n).map(f64::from));
            k.extend([f64::from(n); 2]);
            scx_nurbs::KnotVector::new(1, k).unwrap()
        };
        let tube = |side: u32| {
            let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
            let mut rows: Vec<[f64; 3]> = Vec::new();
            for x in [0.0, 1.0] {
                for k in 0..=4 * side {
                    let (c, t) = ((k / side) as usize, f64::from(k % side) / f64::from(side));
                    let (a, b) = (corners[c], corners[(c + 1).min(4)]);
                    rows.push([x, a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
                }
            }
            let net = scx_nurbs_surface::Net::new(2, rows.len() / 2, rows).unwrap();
            let s =
                scx_nurbs_surface::NurbsSurface::new(knots(1), knots(4 * side), net, None).unwrap();
            Surface::Nurbs(Arc::new(s.with_period(ParamAxis::V).unwrap()))
        };
        // along the tube's girth from `lo` to `hi` sides, half way along it
        let look = |s: &Surface, side: u32, [lo, hi]: [f64; 2], [grant, halt]: [u64; 2]| {
            let n = f64::from(side);
            let from = Point2::new(0.5, lo * n);
            let on = scx_curve::Line2::new(from, Vec2::new(0.0, (hi - lo) * n)).unwrap();
            let on = Curve2::Line(on);
            let at = s.point(on.point(0.5));
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let mut m = Meter::new(&mut budget, &stop);
            m.halt = halt;
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let n = constant_normal(s, (&on, over), (at, 1e-9), &mut m);
            (n, budget.used())
        };
        let all = [u64::MAX; 2];
        let far = scx_num::fmath::powi(2.0, 72);
        for side in [1_u32, 1000] {
            let s = tube(side);
            let round = 4 * 4 * u64::from(side) + 100;
            for (range, want) in [
                ([0.25, 0.75], Some(Vec3::Z)),
                ([4.25, 4.75], Some(Vec3::Z)),
                ([-3.75, -3.25], Some(Vec3::Z)),
                ([5.25, 5.75], Some(-Vec3::Y)),
                ([3.5, 4.75], None),
                ([-8.0, 8.0], None),
                ([-1e5, 1e5], None),
                ([-far, far], None),
            ] {
                let (n, used) = look(&s, side, range, all);
                assert!(used <= round, "{range:?}: {used}");
                match (n.unwrap(), want) {
                    (Some(n), Some(want)) => {
                        assert!((n - want).length() < 1e-12, "{range:?}: {n:?}");
                    }
                    (n, want) => assert_eq!(n, want, "{range:?}"),
                }
                // the last unit is needed, whether the answer is a normal or none
                let (short, _) = look(&s, side, range, [used - 1, u64::MAX]);
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{range:?}");
            }
        }
        let s = tube(1000);
        let used = look(&s, 1000, [4.25, 4.75], all).1;
        assert!(used >= 4 * 500, "{used}");
        for part in [1, 700, used / 2, used - 100] {
            let (short, _) = look(&s, 1000, [4.25, 4.75], [part, u64::MAX]);
            assert!(
                matches!(short, Err(InsertError::Exhausted(_))),
                "{part} of {used}"
            );
            let (halted, spent) = look(&s, 1000, [4.25, 4.75], [u64::MAX, part]);
            assert!(
                matches!(halted, Err(InsertError::Stopped)),
                "{part} of {used}"
            );
            assert!(spent <= part + 4, "{spent} for {part}");
        }
    }
}
