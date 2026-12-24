// Written for solidcorex. Apache-2.0.
//! A lone convex round bigger than a face beside its edge keeps that face's far edge (row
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
//! **Decided** as the pin decides it, in the round's section, where it is exact ([`decide`]):
//! along a straight edge between two planes, or along a closed circular edge between a plane
//! square to its axis and a coaxial cylinder. A rim of a face counts where the ball's rail on
//! that face runs past it and the ball on the face's continuation passes inside it by more than
//! the body's tolerance ([`rims_of_face`]: a convex sharp edge of the face along the whole
//! round). The ball then touches the rim and is tangent to the other face, if its foot there
//! lies on that face (short of its own rim) and it cuts neither face; exactly one such ball, or
//! the round rolls past. Along a straight edge the ball's contact line must stay on the kept
//! face over the edge's length ([`contact_on_face`]); about an axis the region the round
//! takes must stay clear of the axis (`on_edge::folds`: a ring torus, or a spindle torus
//! whose arc keeps to the apple, row `PF6105`, where the pin rolls past); and the surface
//! tangent to the ball along the rim (the face turned about it, or the wall's cylinder leaned
//! into a cone) must turn the face's normal by less than a right angle. About a closed rim the
//! ball's contact circle must not run off the kept face over a smooth edge ([`contact_stays`],
//! row PF6114): no ball about the axis touches the face beyond. Where that face curves tighter
//! than the ball the round is refused as too large, naming the size whose contact stays on the
//! flat; else as a roll-over not made. Only a round asked
//! alone (one edge, one constant circular round) whose ends are cut by planes is taken, as the
//! pin takes only a lone round: every other face at its edge's ends planar, or, beyond the pin
//! (row `PF6378`), a cylinder the round ends beside on the plane tangent to it there (a lip's
//! rounded nose, [`crate::free_cap::ledge_plane`]).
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
//! region would cut it too. The region is then turned whole, as a closed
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
//! **Not taken here** (rolled past, as on main): a round of several edges, a chamfer or a law,
//! a NURBS face or rim, an open circular edge other than above, an end vertex of more than
//! three edges. But a lone round along a straight edge, wider than a face beside it that is a
//! net not proved a plane, up to a rim of that face as above, is refused under [`EdgeOverflow::KeepEdges`]
//! ([`RollWhy::FarEdge`], row `PF7881`): the ball that touches the rim is not built beside a
//! curved face, and the one rolled past is not what was asked. (Wider than a flat face beside a
//! curved one it rolls past, as the pin's does.) A
//! decided round whose region or Boolean does not finish is refused by name
//! ([`InsertError::KeptEdge`]); it is not rolled past instead (the pin's own choice of rolling
//! past after a failure lives in the application, which asks again with
//! [`EdgeOverflow::RollPast`]).

// `!(a <= b)` also passes a NaN, on purpose
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FaceSide, VertexId};
use scx_curve::{Curve, Line};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Blend, Section, Side, Size, Support};
use scx_surface::{Surface, pcurve_of};

use crate::chain::{decide_sides, read};
use crate::crease::CreaseError;
use crate::on_edge::{EndCut, RolledPast, Sect, Swept, Touch, face_edges, faces_of};
use crate::{
    Bend, BlendAsk, BlendOptions, EdgeOverflow, EdgeRoll, InsertError, MadeBlend, MadeFace,
    MadeFill, Overflow, Plan, RollWhy,
};

/// What [`keep`] answers: the body, its changes, the made faces and fills (none).
type Kept = (Brep, scx_brep::Changes, Vec<MadeFace>, Vec<MadeFill>);

/// The sine of the angle two directions may make and still count as the same direction (the
/// pin's `fillet_outline::DIR_TOL`, ported as it is).
const DIR_TOL: f64 = 1.0e-9;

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
/// nearest rim, the ball on the face's continuation passing inside that rim by more than `tol`
/// ([`decide`]); with the edge's point. `None` where a rail does not leave the edge.
fn sides_at(
    lines: [Line2; 2],
    c2: Point2,
    radius: f64,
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
        // the rail runs past the rim, and the ball on the continued face passes inside it
        if let Some(x) = passed.get_mut(k) {
            *x = rim.is_some_and(|(p, s)| s < reach - tol && p.distance(c2) - radius > tol);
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
/// A rim counts when the ball's rail on that face runs past it and the ball on the face's
/// continuation passes inside it by more than `tol`. The ball then touches that rim and stays
/// tangent to the other face, if its foot there lies on that face (up to that face's own
/// nearest rim) and it cuts neither face. Otherwise (no rim passed, or no such ball, or two)
/// `None`.
fn decide(
    lines: [Line2; 2],
    c2: Point2,
    radius: f64,
    rims: [&[Point2]; 2],
    tol: f64,
) -> Option<Outline> {
    let (e, [s0, s1], [p0, p1]) = sides_at(lines, c2, radius, rims, tol)?;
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
fn line_edge(body: &Brep, e: EdgeId) -> Option<(Line, [Point3; 2])> {
    let ed = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return None;
    };
    let ends = [ed.start().point(), ed.end().point()];
    if let Curve::Line(l) = curve {
        return Some((*l, ends));
    }
    let (o, du) = crate::flat::line_of(curve, *interval, CURVE_TOL)?;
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
/// covers the edge's; about a circle, a whole circle about the same axis. Each is its point in
/// the section, with its edge.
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
) -> Result<Vec<(EdgeId, Point2)>, InsertError> {
    let mut rims = Vec::new();
    // an open arc's turn about the axis (row PF4981), from its start's radial
    let open = body.edge(e).is_some_and(|x| x.start().id() != x.end().id());
    let e_arc = match (spine, body.edge(e).map(scx_brep::Edge::shape)) {
        (
            Spine::Turned { o, a },
            Some(EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            }),
        ) if open => {
            let d = ends[0] - o;
            (d - a * d.dot(a))
                .normalized()
                .map(|r0| (*r0, arc_about(o, a, *r0, c, *interval)))
        }
        _ => None,
    };
    for x in face_edges(body, face) {
        if x == e {
            continue;
        }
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
                if !covers {
                    continue;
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
                // about it whose turn covers the edge's does too
                let za: Vec3 = c.frame().z().into();
                let d = c.frame().origin() - o;
                let coaxial = za.cross(a).length() <= DIR_TOL && (d - a * d.dot(a)).length() <= tol;
                let whole = xe.start().id() == xe.end().id();
                let covers = || {
                    let EdgeShape::Curve { interval, .. } = xe.shape() else {
                        return false;
                    };
                    let rho = c.radius().mm();
                    e_arc.is_some_and(|(r0, at)| {
                        rho > tol && arc_covers(arc_about(o, a, r0, c, *interval), at, tol / rho)
                    })
                };
                if !coaxial || !(whole || covers()) {
                    continue;
                }
                Point2::new(c.radius().mm(), d.dot(a))
            }
        };
        // where the outline turns away at an angle: convex and not smooth
        let convex = crate::plan::convex(body, x, r, budget, stop).map_err(InsertError::Plan)?;
        if convex {
            rims.push((x, point));
        }
    }
    Ok(rims)
}

/// Whether the line through `contact` along the unit `dir` stays on the planar `face` over the
/// span `[lo, hi]` of the straight edge along it (the pin's `contact_on_face`): no other edge of
/// the face crosses that stretch at a slant inside its ends (an edge that meets it only at an
/// end, or that crosses it square, a notch's or an opening's side, does not count). Every
/// other edge of the face must be a line; any other edge, or a slanted edge crossing the
/// stretch (the face narrowing across the round, as a wedge's top does), gives `false`.
fn contact_on_face(
    body: &Brep,
    face: FaceId,
    e: EdgeId,
    contact: Point3,
    dir: Vec3,
    [lo, hi]: [f64; 2],
    tol: f64,
) -> bool {
    let along = |p: Point3| (p - contact).dot(dir);
    let across = |v: Vec3| v - dir * v.dot(dir);
    for x in face_edges(body, face) {
        if x == e {
            continue;
        }
        let Some((l, [p, q])) = line_edge(body, x) else {
            return false;
        };
        // an edge square to the line only cuts the round where the face does: the round is
        // trimmed there by the faces beyond it, as at its ends
        if unit(&l).is_some_and(|u| u.dot(dir).abs() <= DIR_TOL) {
            continue;
        }
        let (wp, wq) = (across(p - contact), across(q - contact));
        let (sp, sq) = (wp.length(), wq.length());
        let meets = if sp <= tol && sq <= tol {
            // along the line: it overlaps the stretch where its span does
            let (u, v) = (along(p), along(q));
            u.max(v) > lo + tol && u.min(v) < hi - tol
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
            return false;
        }
    }
    true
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
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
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
            let no_ball = named && tighter(body, x, beyond, t, r, budget, stop)?;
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
    let fits = if w >= h {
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

/// The ball of `plan`'s lone round touching a face's far edge, where the round keeps it
/// (module docs: **Decided**); `None` where it rolls past. The band check
/// ([`crate::band_cut`]) is not read for such a round: as the pin's, it reads the kept
/// round's rails, which do not run past the face.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn decided(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Touch>, InsertError> {
    if opts.edge_overflow != EdgeOverflow::KeepEdges {
        return Ok(None);
    }
    let Some((edge, r)) = lone(plan, asks) else {
        return Ok(None);
    };
    budget.charge(1)?;
    touch(body, plan, edge, r, promotes, budget, stop)
}

/// The refusal of a lone round that would pass a rim of its face where the rim is to be kept and
/// that face is a net not proved a plane (module docs: **Not taken here**, row `PF7881`):
/// [`RollWhy::FarEdge`] naming the rim. `None` for any other plan. Read where [`keep`] takes
/// nothing; the routed path would roll the ball past the rim.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: on a lone round wider than its face, a net, only: that net's proof as a plane, and
// the convexity of the face's edges parallel to the round's
pub(crate) fn curved_side(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<InsertError>, InsertError> {
    if opts.edge_overflow != EdgeOverflow::KeepEdges {
        return Ok(None);
    }
    let (Some((e, r)), [overflow @ Overflow::Off { face, .. }]) =
        (lone(plan, asks), plan.overflows())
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
    Ok(rims.first().map(|&(edge, _)| InsertError::Unrolled {
        overflow: Box::new(*overflow),
        why: RollWhy::FarEdge { edge },
    }))
}

/// The edge and radius of `plan`'s round where it is a lone constant circular convex round off
/// a face (the pin's `edges.len() == 1`, its session's one solver, a `ConstantRadius` solver of
/// a `Circular` section); `None` otherwise.
fn lone(plan: &Plan, asks: &[BlendAsk]) -> Option<(EdgeId, f64)> {
    let ([ask], [planned], [Overflow::Off { chain: 0, edge, .. }]) =
        (asks, plan.chains(), plan.overflows())
    else {
        return None;
    };
    if ask.edges.len() != 1
        || planned.bend() != Bend::Convex
        || planned.chain().links().len() != 1
        || planned.ask() != 0
    {
        return None;
    }
    let (crate::Size::Radius(r), Section::Circle) = (&ask.size, ask.section) else {
        return None;
    };
    Some((*edge, r.mm()))
}

/// The keep-edge round of `plan`, where it is one (module docs); `None` leaves the plan to the
/// routed path (rolled past).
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
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Kept>, InsertError> {
    let Some(t) = decided(body, plan, asks, opts, cx.promotes(), budget, cx.stop)? else {
        cx.stop.check()?;
        return Ok(None);
    };
    let (e, r) = (t.edge, t.r);
    let res = cx.doc.resolution();
    let built = region(body, &t, res, budget, cx)?;
    let Some(def_res) = Resolution::new(res.approx() * 2.0) else {
        return Ok(None);
    };
    let (done, changes, rounds, round) = built;
    // a region that opened other air (a closed hollow, or past a sealed cavity's walls):
    // refused as the room check refuses a round built on its faces (row PF5554)
    if let Some(refused) = crate::room::opened(body, (body, None), (e, 0), Some(r), &done, &changes)
    {
        return Err(refused);
    }
    let (support, _) = crate::on_edge::kept_support(&t, def_res).ok_or(InsertError::KeptEdge {
        chain: 0,
        cause: CreaseError::NoRound,
    })?;
    let rim_curve = match body.edge(t.far).map(scx_brep::Edge::shape) {
        Some(EdgeShape::Curve { curve, .. }) => curve.clone(),
        _ => {
            return Err(InsertError::KeptEdge {
                chain: 0,
                cause: CreaseError::NoRound,
            });
        }
    };
    let blend = MadeBlend::OnEdge(EdgeRoll {
        support,
        rim: t.far,
        rim_curve,
        spine: t.spine.clone(),
        size: Size::Constant(Length::from_mm(r)),
        section: Section::Circle,
        round: Some(round),
    });
    let made: Vec<MadeFace> = changes
        .faces
        .created
        .iter()
        .filter(|(face, _)| rounds.contains(face))
        .map(|(face, _)| MadeFace {
            face: *face,
            edge: e,
            chain: 0,
            ask: 0,
            blend: blend.clone(),
        })
        .collect();
    if made.is_empty() {
        return Err(InsertError::KeptEdge {
            chain: 0,
            cause: CreaseError::NoRound,
        });
    }
    Ok(Some((done, changes, made, Vec::new())))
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
    let Some((e, r)) = lone(plan, asks) else {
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
    let (done, changes, rounds, _) = region(body, &t, res, budget, cx)?;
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
        cx.scratch.note_warning(Warning {
            entity: Entity::Edge(e),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::EdgeRolledPast,
            },
        });
    }
    Ok(Some((done, changes, made, Vec::new())))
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
    c2: Point2,
    ends3: [Point3; 2],
    rims: [Vec<Point2>; 2],
}

/// The section of the round of radius `r` on convex edge `e` where the outline reads one
/// (module docs: **Decided**, **Open arcs**); `None` where it does not.
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::too_many_lines)]
fn setup(
    body: &Brep,
    plan: &Plan,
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
    if !closed {
        for (v, ledge) in [vs, ve].into_iter().zip(&mut ledges) {
            let others: Vec<FaceId> = faces_at(body, v)
                .into_iter()
                .filter(|f| f != fa && f != fb)
                .collect();
            let [g] = others.as_slice() else {
                return Ok(None);
            };
            if !arc
                && !matches!(
                    body.face(*g).map(scx_brep::Face::surface),
                    Some(Surface::Plane(_))
                )
            {
                // a curved end face the round ends beside, on the plane tangent to it
                // through the vertex (rows PF6133, PF6378): cut by that plane, as the free
                // cap and the crease trim cut a round there, so the end is one law whether
                // the round fits its face or keeps the far edge
                *ledge = crate::free_cap::ledge_plane(body, plan, v, e);
                if ledge.is_none() {
                    return Ok(None);
                }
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
    let Ok(rd) = read(body, e, interval.min(), budget, stop) else {
        return Ok(None);
    };
    let Ok((sides, _)) = decide_sides(body, e, &rd, r) else {
        return Ok(None);
    };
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
    for (k, ((face, n), side)) in rd.faces.iter().zip(rd.n).zip(sides).enumerate() {
        let Some(s) = body.face(*face).map(scx_brep::Face::surface) else {
            return Ok(None);
        };
        let Some(n) = n.normalized().map(|x| *x) else {
            return Ok(None);
        };
        let takes = match (spine, s) {
            (Spine::Straight { du }, Surface::Plane(_)) => n.dot(du).abs() <= DIR_TOL,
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
    for (slot, face) in rims.iter_mut().zip(rd.faces) {
        let found = rims_of_face(body, e, ends3, face, spine, &sect, r, tol, budget, stop)?;
        *slot = found.into_iter().map(|(_, q)| q).collect();
    }
    Ok(Some(Setup {
        tol,
        closed,
        ends,
        ledges,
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
        c2,
        ends3,
        rims,
    }))
}

/// The ball of the round of radius `r` on convex edge `e` touching a rim, where the pin's
/// outline takes it (module docs: **Decided**), as the edge roll's touch; `None` where it does
/// not. `promotes` ([`Cx::promotes`]) is whether a NURBS end face may cut the strip as its
/// plane ([`crate::on_edge::end_cut`]).
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::too_many_lines)]
fn touch(
    body: &Brep,
    plan: &Plan,
    e: EdgeId,
    r: f64,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Touch>, InsertError> {
    let Some(Setup {
        tol,
        closed,
        ends,
        ledges,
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
        c2,
        ends3,
        rims,
    }) = setup(body, plan, e, r, budget, stop)?
    else {
        return Ok(None);
    };
    let [r0, r1] = &rims;
    let Some(outline) = decide(lines, c2, r, [r0, r1], tol) else {
        return Ok(None);
    };
    let (kk, q) = match outline.touches {
        [Some(q), None] => (1, q),
        [None, Some(q)] => (0, q),
        _ => return Ok(None),
    };
    let ko = 1 - kk;
    let (Some(&kept), Some(&off), Some(&kept_line), Some(&side_k), Some(&d_off), Some(&n_off)) = (
        rd.faces.get(kk),
        rd.faces.get(ko),
        lines.get(kk),
        sides.get(kk),
        offsets.get(ko),
        rd.n.get(ko),
    ) else {
        return Ok(None);
    };
    let c = outline.centre;
    let f = kept_line.foot(c);
    match spine {
        // along a straight edge, the ball's contact line on the kept face stays on that face
        // over the whole edge
        Spine::Straight { du } => {
            let along = |x: Point3| x.to_vec().dot(du);
            let [a0, a1] = ends3.map(along);
            let contact = sect.lift(f);
            let c0 = along(contact);
            let span = [a0.min(a1) - c0, a0.max(a1) - c0];
            if !contact_on_face(body, kept, e, contact, du, span, tol) {
                return Ok(None);
            }
        }
        // the round's arc from `F` to `Q` turned about the axis clear of it, its ball's centre
        // off it (row `PF6105`, the edge roll's fold test): a ring torus's ball never reaches
        // the axis, a spindle torus's does only past the round's own arc, which is then a
        // band of its apple (the pin asks for a ring torus here and rolls a spindle round past
        // instead, docs/12 `pin-keep-edges-spindle-rolls-past`)
        Spine::Turned { .. } => {
            if !(c.x > tol) || crate::on_edge::folds(c, f, q, r, tol) {
                return Ok(None);
            }
        }
    }
    // the surface tangent to the ball along the rim turns the face's normal by less than a
    // right angle (the support's normal at the rim takes the same offset to the centre)
    let to = (c - q) * (1.0 / d_off);
    let want = {
        let (x, y): (Vec3, Vec3) = (sect.frame.x().into(), sect.frame.y().into());
        x * to.x + y * to.y
    };
    let turn = n_off.dot(want);
    if turn.is_nan() || turn <= 0.0 {
        return Ok(None);
    }
    if let Spine::Turned { .. } = spine {
        // the wall's cylinder leaned into the cone through the rim along the line square to
        // `to` (the pin's `tangent_along_rim`): only a cylinder wall, the line not square to
        // the axis, and the cone's radius kept over the wall's height
        let Some(Some(big)) = cylinder.get(ko) else {
            return Ok(None);
        };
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
    }
    let Some(far) = far_of(body, off, q, &sect, spine, tol) else {
        return Ok(None);
    };
    let Some(onto) = faces_of(body, far).into_iter().find(|g| *g != off) else {
        return Ok(None);
    };
    if let (Spine::Turned { o, a }, false) = (spine, closed)
        && !open_arc_clear(
            body,
            (e, far),
            [kept, off, onto],
            &ends,
            (o, a),
            ([p, f, q], None),
            (c, r),
            tol,
        )
    {
        return Ok(None);
    }
    // last, the round being one this takes: the wall a cylinder, so the kept face the plane
    // square to its axis
    if let (Spine::Turned { o, a }, true) = (spine, closed) {
        contact_stays(
            body,
            plan,
            (e, kept),
            (o, a),
            [p, f, q],
            &sect,
            r,
            budget,
            stop,
        )?;
    }
    let (length, cuts, swept) = match spine {
        Spine::Straight { du } => {
            let length = (ends3[1] - ends3[0]).dot(du);
            if length.is_nan() || length <= tol {
                return Ok(None);
            }
            let Ok(line) = Line::new(ends3[0], du) else {
                return Ok(None);
            };
            let mut cuts: Vec<(EndCut, f64)> = Vec::new();
            for ((g, at), ledge) in ends.iter().zip(ends3).zip(ledges) {
                let cut = match ledge {
                    Some((o, n)) => crate::on_edge::plane_cut(o, n),
                    None => {
                        crate::on_edge::end_cut(body, *g, at, &line, tol, promotes, budget, stop)?
                    }
                };
                let Some(cut) = cut else {
                    return Ok(None);
                };
                cuts.push((cut, (at - ends3[0]).dot(du)));
            }
            let v = [sect.lift(f), sect.lift(q)].map(|x| x - sect.frame.origin());
            // both ends planes square to the edge over the whole section: the region ends on
            // them as swept
            if cuts.iter().all(|(c, _)| c.square(du, v, tol)) {
                cuts.clear();
            }
            let Some(swept) = crate::on_edge::swept_past(&cuts, du, v, tol) else {
                return Ok(None);
            };
            (length, cuts, swept)
        }
        Spine::Turned { .. } => (
            0.0,
            Vec::new(),
            Swept {
                reach: 0.0,
                past: 0.0,
            },
        ),
    };
    let Some(kept_as) = body.face(kept).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    Ok(Some(Touch {
        edge: e,
        kept,
        kept_as,
        promoted: false,
        off,
        onto,
        far,
        turn: Turn::Full,
        sect,
        spine: spine_curve,
        over,
        ends,
        length,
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
        r,
        kept_centre: None,
        kept_side: side_k,
    }))
}

/// The rolled-past round of radius `r` on the open circular edge `e` (row `PF5931`, module
/// docs: **Rolled past**): the ball on the faces' continuations, its region `P F (arc) X Q`
/// turned whole, as an open arc's kept round's is. Under [`EdgeOverflow::KeepEdges`] only a
/// round the outline does not take ([`touch`]) rolls past. `None` where it is not one.
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::too_many_lines)]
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
        c2,
        ends3: _,
        rims,
    }) = setup(body, plan, e, r, budget, stop)?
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
    if law == EdgeOverflow::KeepEdges && touch(body, plan, e, r, true, budget, stop)?.is_some() {
        return Ok(None);
    }
    let Some((pe, [s0, s1], _)) = sides_at(lines, c2, r, [r0, r1], tol) else {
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
    if !((x - q).dot(sk.along) > tol && x.x > tol) {
        return Ok(None);
    }
    // the round a ring, horn or spindle torus (row `PF5959`: a spindle's apple band, the
    // ball's centre circle nearer the axis than the ball: the arc from F, above C, runs away
    // from the axis, so stays off it); a centre on the axis (a sphere) is not turned here
    if !(c2.x > tol) {
        return Ok(None);
    }
    if !open_arc_clear(
        body,
        (e, far),
        [kept, off, onto],
        &ends,
        (o, a),
        ([p, f, q], Some(x)),
        (c2, r),
        tol,
    ) {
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
        off,
        onto,
        far,
        turn: Turn::Full,
        sect,
        spine: spine_curve,
        over,
        ends,
        length: 0.0,
        cuts: Vec::new(),
        reach: 0.0,
        past: 0.0,
        arc_cuts: [None, None],
        arc_foot: Some(over),
        p,
        f,
        c: c2,
        q,
        rolled: Some(RolledPast { x, w, off_side }),
        r,
        kept_centre: None,
        kept_side,
    }))
}

/// Whether an open arc's region may be turned whole (row `PF4981`, module docs: **Open
/// arcs**): its two ends on one face `g` (`ends`), not the kept face, the face rolled off or
/// the face across; the face rolled off a strip between the edge and the far rim `far` closed
/// on `g` at both ends; and every face reaching the `(rho, z)` box of the section region
/// `P F (arc) Q` turned about the axis (its box, interior and rim, not proved clear of it),
/// and `g`, a cut into the solid the kept face, the face rolled off and the face across bound
/// turned about the axis: a face of the edge's own solid, a plane or cylinder ruled along the
/// axis with every edge inside that solid (review 1220zzIW: an outward tab, material carried on
/// past the wall, is not taken, since the region turned whole would cut it off; review
/// 1220zzJG: nor a face of another solid, which the region would cut too). Rolled past (row `PF5931`, [`rolled`]) the region is
/// `P F (arc) X Q` instead, the arc ending at `X` on the face across: `x` is `Some(X)`.
#[allow(clippy::too_many_arguments)]
fn open_arc_clear(
    body: &Brep,
    (e, far): (EdgeId, EdgeId),
    [kept, off, onto]: [FaceId; 3],
    ends: &[FaceId],
    (o, a): (Point3, Vec3),
    ([p, f, q], x): ([Point2; 3], Option<Point2>),
    (c, r): (Point2, f64),
    tol: f64,
) -> bool {
    let [g, g1] = ends else {
        return false;
    };
    if g != g1 || [kept, off, onto].contains(g) {
        return false;
    }
    if face_edges(body, off)
        .into_iter()
        .any(|x| x != e && x != far && !faces_of(body, x).contains(g))
    {
        return false;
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
        _ => return false,
    };
    let (Some(lk), Some(lw), Some(la)) = (
        through(p, f - p, q),
        through(p, q - p, f),
        through(q, across, p),
    ) else {
        return false;
    };
    let solid = [lk, lw, la];
    // an edge within the solid those lines bound turned about the axis (each of its reach's
    // corners on the material side of every line)
    let within = |x: EdgeId| {
        reach(body, x, (o, a)).is_some_and(|[r0, r1, z0, z1]| {
            [(r0, z0), (r0, z1), (r1, z0), (r1, z1)]
                .into_iter()
                .all(|(rho, z)| solid.iter().all(|l| l.signed(Point2::new(rho, z)) <= tol))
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
    let own = solid_of(body, kept);
    own.is_some()
        && reached.iter().all(|h| {
            solid_of(body, *h) == own && ruled(*h) && face_edges(body, *h).into_iter().all(within)
        })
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
            let w = v1 - v0;
            let ww = w.dot(w);
            let t = if ww > 0.0 {
                (-v0.dot(w) / ww).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let near = (v0 + w * t).length();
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
fn arc_about(o: Point3, a: Vec3, r0: Vec3, c: &scx_curve::Circle, over: Extent1d) -> (f64, f64) {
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
fn arc_covers((xs, xw): (f64, f64), (es, ew): (f64, f64), tol: f64) -> bool {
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
                line_edge(body, *x).is_some_and(|(l, _)| sect.flat(l.origin()).distance(q) <= tol)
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
    t: &Touch,
    res: Resolution,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<
    (
        Brep,
        scx_brep::Changes,
        std::collections::BTreeSet<FaceId>,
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
        revolve(&section, &t.sect.frame, t.turn, cx)
            .map(|m| m.body)
            .map_err(|e| refused(CreaseError::Make(e)))?
    } else if t.cuts.is_empty() {
        let span = Span {
            start: Length::from_mm(0.0),
            end: Length::from_mm(t.length),
        };
        extrude(&section, &t.sect.frame, span, cx)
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
    let done = match boolean(body, &w, BooleanOp::Subtract, cx) {
        Ok(done) => done,
        Err(e) => {
            cx.stop.check()?;
            return Err(refused(CreaseError::Boolean(e)));
        }
    };
    let (changes, rounds) = crate::crease::own(done.changes, &[(round, t.edge)]);
    Ok((done.body, changes, rounds, exact))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(n: [f64; 2], c: f64) -> Line2 {
        Line2 {
            n: Vec2::new(n[0], n[1]),
            c,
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

    /// A round passing the rim within the tolerance (rig `fillets/5158`'s r 10.01 on a 10 wall,
    /// 5e-6 inside) is not kept: it rolls past.
    #[test]
    fn a_round_a_hair_past_its_wall_is_not_kept() {
        let (t, r) = (10.0, 10.01);
        let lines = [line([-1.0, 0.0], 0.0), line([0.0, 1.0], t)];
        let rims: [&[Point2]; 2] = [&[Point2::new(0.0, 0.0)], &[Point2::new(20.0, t)]];
        assert!(decide(lines, Point2::new(r, t - r), r, rims, 1e-5).is_none());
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
}
