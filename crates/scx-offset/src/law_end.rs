// Written for solidcorex. Apache-2.0.
//! Where an end wall comes to the corner of a round's radius law (row `PF12092`, issue 2994): a
//! block's edge rounded by a radius that grows along it and falls again within the end wall.
//!
//! A linear law between two planes is a cone for each of its pieces, a cylinder where it is
//! constant (`scx_blend`'s law corners). Two pieces that meet touch one ball there, of the law's
//! radius `r` at its corner. They end on their crossing, or on their circles on that ball with a
//! piece of the ball between them. Offset by the wall, both touch the ball `r'` about the same
//! centre `c` (`r - t` where the round is convex, `r + t` in a concave edge): the figure of the
//! two and the ball is the old one scaled about `c` by `r' / r`. So the corner's curve `C` goes
//! to `c + (r' / r) (C - c)`, and how far that reaches along the end's normal is read from `C`
//! ([`scx_curve::Curve::reach_along_within`]), before anything is offset.
//!
//! With `e'` the end's plane moved in by the wall, that curve lies
//!
//! - **short of `e'`** all along, by the resolution or more: each piece keeps a part of the
//!   hollow, and the offset keeps every face as it does with no corner near an end;
//! - **past `e'`** all along, by more than the resolution: no part of the pieces from the corner to
//!   the end is in the hollow. They come off the hollow's source and the piece before the corner runs on to the end
//!   ([`Ends::gone`], [`crate::drop`]);
//! - **anywhere else**, touching `e'` exactly included: the last piece is there on a part of the
//!   round's width only (a lens in its middle, two slivers at its sides, a point) or just not, which is no
//!   topology the body has. The hollow is made with the end left where it is, where the pieces
//!   lie as in the body, and is then cut at `e'` ([`Ends::cut`]). What is left of the last piece
//!   below the resolution is the Boolean's to keep or to merge.
//!
//! One of the three is chosen before the offset; none is tried after another.
//!
//! The cut takes all that lies past `e'`, of the whole body: it is made only where that is proved to
//! be no part of the hollow, for every face of the body ([`farthest`]). Elsewhere, and where the round's sides are not two planes moved by the
//! same wall, nothing is said here and the shell goes on as without this.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Event};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, FaceId, Origin, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::between::read;
use crate::error::OffsetError;
use crate::extinct::{Halfspace, plane_of};
use crate::join::Offset;
use crate::shell::{on_the_rest, operands_as, solid_boolean};

/// How near the pieces of a round, their ball and its sides are asked to touch, in resolutions: the
/// law's own cones do to rounding, and the figure scaled about the ball is theirs only where they do.
const TOUCH: f64 = 1e-3;

/// What an inward offset does at the ends of rounds whose law has a corner near them (module docs).
#[derive(Debug, Default)]
pub(crate) struct Ends {
    /// The pieces of rounds of which nothing is left short of the moved end.
    pub(crate) gone: BTreeSet<FaceId>,
    /// The ends whose moved plane comes to a corner's curve.
    pub(crate) cut: Vec<End>,
}

/// An end left in place by the offset and cut after it.
#[derive(Debug, Clone)]
pub(crate) struct End {
    /// The faces on its plane that are asked at its distance: one, or the pieces of a split wall.
    pub(crate) faces: BTreeSet<FaceId>,
    /// Its plane, moved.
    plane: Halfspace,
}

/// A piece of a round beside a corner of its law.
struct Piece {
    /// The planes it touches along its sides: two, and none for a corner ball.
    sides: Vec<Halfspace>,
    /// The flat face it ends on, where it does: one of them where that wall is split.
    end: Option<FaceId>,
    /// The pieces across its corners, with the edges between them.
    next: BTreeMap<FaceId, Vec<EdgeId>>,
}

/// The pieces of the rounds beside corners of their laws, `None` for a face read that is none.
type Pieces = BTreeMap<FaceId, Option<Piece>>;

/// The ball two pieces of a round both touch at the corner of its law.
#[derive(Clone, Copy)]
struct Ball {
    centre: Point3,
    radius: f64,
}

/// What `asks`, an inward offset of `body`, leaves of the rounds whose law has a corner near an end.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn ends(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Ends, OffsetError> {
    let mut found = Ends::default();
    read(budget, asks.len(), stop)?;
    // a corner of a law has a cone on one side of it at least
    let cone = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Cone(_)))
    };
    let mut open: Vec<FaceId> = asks
        .iter()
        .filter(|(f, d)| d.mm() < 0.0 && cone(*f))
        .map(|&(f, _)| f)
        .collect();
    if open.is_empty() {
        return Ok(found);
    }
    let asked: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let mut pieces = Pieces::new();
    while let Some(f) = open.pop() {
        read(budget, 1, stop)?;
        if pieces.contains_key(&f) {
            continue;
        }
        let piece = piece(body, f, &asked, budget, stop)?;
        open.extend(piece.iter().flat_map(|p| p.next.keys().copied()));
        pieces.insert(f, piece);
    }
    // the ends where the cut would take more: read once, however many rounds run to them
    let mut kept = BTreeSet::new();
    for (&f, piece) in &pieces {
        let Some(end) = piece.as_ref().and_then(|p| p.end) else {
            continue;
        };
        let (Some(&d), Some(plane)) = (asked.get(&end), plane_of(body, end)) else {
            continue;
        };
        let moved = Halfspace {
            origin: plane.origin + plane.outward * d,
            ..plane
        };
        match past(body, &pieces, f, (moved, d), budget, stop)? {
            Past::Short => {}
            Past::Gone(gone) => found.gone.extend(gone),
            Past::Across => {
                read(budget, found.cut.len(), stop)?;
                if kept.contains(&end) || found.cut.iter().any(|e| e.faces.contains(&end)) {
                    continue;
                }
                if farthest(body, (plane, moved, d), &asked, budget, stop)? {
                    read(budget, asks.len(), stop)?;
                    let with = |&(f, by): &(FaceId, Length)| {
                        let on = by.mm() == d
                            && plane_of(body, f).is_some_and(|p| same_plane(plane, p, body));
                        on.then_some(f)
                    };
                    found.cut.push(End {
                        faces: asks.iter().filter_map(with).collect(),
                        plane: moved,
                    });
                } else {
                    kept.insert(end);
                }
            }
        }
    }
    Ok(found)
}

/// Where the corners of a round's law lie to its moved end.
enum Past {
    /// All of them short of it, or nothing can be said.
    Short,
    /// These pieces have no part short of it.
    Gone(Vec<FaceId>),
    /// It comes to one.
    Across,
}

/// The corners from the piece `f`, which runs to the end `moved` by its distance, and on along the
/// round until one has a part short of it.
fn past(
    body: &Brep,
    pieces: &Pieces,
    f: FaceId,
    (moved, d): (Halfspace, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Past, OffsetError> {
    let (zone, tol) = (
        body.resolution().zone().mm(),
        TOUCH * body.resolution().zone().mm(),
    );
    let of = |f: FaceId| pieces.get(&f).and_then(Option::as_ref);
    let mut gone: Vec<FaceId> = Vec::new();
    let mut at = f;
    while let Some(piece) = of(at) {
        read(budget, piece.next.len(), stop)?;
        let mut on = piece.next.iter().filter(|(g, _)| gone.last() != Some(g));
        let (next, edges) = match (on.next(), on.next()) {
            (Some(next), None) => next,
            // the piece at the round's other end: it runs on to this one
            (None, _) if !gone.is_empty() => return Ok(Past::Gone(gone)),
            _ => return Ok(Past::Short),
        };
        let (Some(other), Some(ball)) = (of(*next), ball(body, at, *next, tol)) else {
            return Ok(Past::Short);
        };
        let sides = if piece.sides.is_empty() {
            &other.sides
        } else {
            &piece.sides
        };
        let Some(radius) = moved_radius(ball, sides, d, (tol, zone)) else {
            return Ok(Past::Short);
        };
        let Some([lo, hi]) = reach(body, edges, moved.outward, ball.centre, budget, stop)? else {
            return Ok(Past::Short);
        };
        let height = (ball.centre - moved.origin).dot(moved.outward);
        let scale = radius / ball.radius;
        // what the rounding of the places may come to
        let size = ball.centre.to_vec().length() + moved.origin.to_vec().length() + ball.radius;
        let rounding = 64.0 * f64::EPSILON * size;
        // exactly the resolution short is short
        if height + scale * hi <= rounding - zone {
            return Ok(if gone.is_empty() {
                Past::Short
            } else {
                Past::Gone(gone)
            });
        }
        if height + scale * lo <= zone + rounding {
            return Ok(Past::Across);
        }
        gone.push(at);
        at = *next;
    }
    Ok(Past::Short)
}

/// How far the curves of `edges` reach along `n` from `about`, least and farthest, rounded outward.
fn reach(
    body: &Brep,
    edges: &[EdgeId],
    n: Vec3,
    about: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, OffsetError> {
    let mut all = [f64::INFINITY, f64::NEG_INFINITY];
    for &e in edges {
        read(budget, 1, stop)?;
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        let over = (interval.min(), interval.max());
        let ends = match curve.reach_along_within(over, n, about, budget, stop) {
            Ok(ends) => ends,
            Err(e) => return OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
        };
        let Some([lo, hi]) = ends else {
            return Ok(None);
        };
        all = [all[0].min(lo.lo), all[1].max(hi.hi)];
    }
    Ok((all[0] <= all[1]).then_some(all))
}

/// The radius of `ball` with the `sides` it touches moved by `d`: less by the wall where it lies in
/// the material behind them, more where it lies before them. `None` where it does not touch one of
/// them, or nothing is left of it.
fn moved_radius(ball: Ball, sides: &[Halfspace], d: f64, (tol, zone): (f64, f64)) -> Option<f64> {
    let mut within = None;
    for s in sides {
        let height = (ball.centre - s.origin).dot(s.outward);
        if (height.abs() - ball.radius).abs() > tol || within.is_some_and(|w| w != (height < 0.0)) {
            return None;
        }
        within = Some(height < 0.0);
    }
    let radius = if within? {
        ball.radius + d
    } else {
        ball.radius - d
    };
    (radius > zone).then_some(radius)
}

/// The face `f` as a piece of a round between two planes: a cone or a cylinder of one loop that
/// meets, but for the pieces across its corners, two planes it touches and at most one more plane; or a
/// corner ball with such pieces alone about it. Every face beside it is asked at its own distance.
/// `None` for any other face.
fn piece(
    body: &Brep,
    f: FaceId,
    asked: &BTreeMap<FaceId, f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Piece>, OffsetError> {
    let (Some(face), Some(d)) = (body.face(f), asked.get(&f)) else {
        return Ok(None);
    };
    let sides = match face.surface() {
        Surface::Cone(_) | Surface::Cylinder(_) => 2,
        Surface::Sphere(_) => 0,
        _ => return Ok(None),
    };
    let [one] = face.record().loops.as_slice() else {
        return Ok(None);
    };
    read(budget, one.uses.len(), stop)?;
    let tol = TOUCH * body.resolution().zone().mm();
    let mut out = Piece {
        sides: Vec::new(),
        end: None,
        next: BTreeMap::new(),
    };
    let mut seen = BTreeSet::new();
    for u in face.uses() {
        let edge = u.edge();
        let mut others = edge.fins().map(|n| n.face).filter(|&g| g != f);
        let (Some(g), None) = (others.next(), others.next()) else {
            return Ok(None);
        };
        let Some(beside) = body.face(g).filter(|_| asked.get(&g) == Some(d)) else {
            return Ok(None);
        };
        match beside.surface() {
            Surface::Cone(_) | Surface::Cylinder(_) | Surface::Sphere(_) => {
                out.next.entry(g).or_default().push(edge.id());
            }
            Surface::Plane(_) => {
                if !seen.insert(g) {
                    continue;
                }
                let Some(plane) = plane_of(body, g) else {
                    return Ok(None);
                };
                if touches(face, plane, tol) {
                    out.sides.push(plane);
                } else {
                    let first = *out.end.get_or_insert(g);
                    if plane_of(body, first).is_none_or(|p| !same_plane(p, plane, body)) {
                        return Ok(None);
                    }
                }
            }
            _ => return Ok(None),
        }
    }
    let ball_alone = sides > 0 || out.end.is_none();
    Ok((out.sides.len() == sides && ball_alone && !out.next.is_empty()).then_some(out))
}

/// Whether `a` and `b` are one plane, facing one way.
fn same_plane(a: Halfspace, b: Halfspace, body: &Brep) -> bool {
    let along = a.outward.cross(b.outward).length() <= 64.0 * f64::EPSILON;
    let off = (b.origin - a.origin).dot(a.outward).abs();
    along && a.outward.dot(b.outward) > 0.0 && off <= TOUCH * body.resolution().zone().mm()
}

/// Whether the cone or cylinder of `face` touches `plane` along a ruling: the balls it touches about
/// two points of its axis both do, within `tol`.
fn touches(face: Face<'_>, plane: Halfspace, tol: f64) -> bool {
    let (axis, radius) = match face.surface() {
        Surface::Cone(c) => (c.frame(), c.radius().mm()),
        Surface::Cylinder(c) => (c.frame(), c.radius().mm()),
        _ => return false,
    };
    [0.0, 1.0 + radius].into_iter().all(|v| {
        // the way the cone opens, so that the second ball is there
        let up = match face.surface() {
            Surface::Cone(c) if c.slope_along_z() < 0.0 => -v,
            _ => v,
        };
        let p = axis.origin() + axis.z().as_vec() * up;
        inscribed(face.surface(), p, tol).is_some_and(|r| {
            let off = (p - plane.origin).dot(plane.outward).abs();
            (off - r).abs() <= tol
        })
    })
}

/// The radius of the ball about `p` that `s` touches along a circle, or is; `None` where `p` is off
/// its axis or centre by more than `tol`.
fn inscribed(s: &Surface, p: Point3, tol: f64) -> Option<f64> {
    let (frame, radius, slope) = match s {
        Surface::Cone(c) => (c.frame(), c.radius().mm(), c.slope_along_z()),
        Surface::Cylinder(c) => (c.frame(), c.radius().mm(), 0.0),
        Surface::Sphere(b) => {
            let off = (p - b.frame().origin()).length();
            return (off <= tol).then_some(b.radius().mm());
        }
        _ => return None,
    };
    let (z, from) = (frame.z().as_vec(), p - frame.origin());
    let v = from.dot(z);
    let off = (from - z * v).length();
    let r = (radius + slope * v) / hypot(1.0, slope);
    (off <= tol && r >= 0.0).then_some(r)
}

/// The ball the pieces `a` and `b` of a round both touch: about the place their axes meet, or a
/// corner ball itself.
fn ball(body: &Brep, a: FaceId, b: FaceId, tol: f64) -> Option<Ball> {
    let (a, b) = (body.face(a)?.surface(), body.face(b)?.surface());
    let axis = |s: &Surface| match s {
        Surface::Cone(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        Surface::Cylinder(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        _ => None,
    };
    let centre = match (a, b) {
        (Surface::Sphere(s), _) | (_, Surface::Sphere(s)) => s.frame().origin(),
        _ => {
            let ((p, u), (q, w)) = (axis(a)?, axis(b)?);
            let across = u.cross(w);
            // axes along one line, or nearly, meet at no one place
            if across.length() <= EFF_ZERO_RAD {
                return None;
            }
            p + u * ((q - p).cross(w).dot(across) / across.dot(across))
        }
    };
    let (r, s) = (inscribed(a, centre, tol)?, inscribed(b, centre, tol)?);
    ((r - s).abs() <= tol && r > tol).then_some(Ball { centre, radius: r })
}

/// Whether the cut at `moved`, the plane `end` of a face of `body` moved in by `d`, takes nothing that
/// belongs to the hollow, wherever on the body: every face is asked, beside the round or far from it.
///
/// Go from a place of the hollow past `moved` along the end's normal: the way leaves the body through
/// a face that looks that way, at most the wall farther on where nothing of the body goes past
/// `end`. A face moved by the wall leaves no hollow so near it, so such a place needs a face that
/// is not moved by it. So the cut is safe where
///
/// - no face goes past `end`. A face of rulings goes farthest on its boundary, so its edges and
///   vertices tell it, a cone's tip among them. A ball does there or at its point along the normal,
///   where that lies in the face. Any other face is asked by the box about it;
/// - a face not asked at `d` (one left open) is a plane that does not look along the normal, or ends short of `moved`.
///
/// What cannot be told is no: the cut is not made then.
fn farthest(
    body: &Brep,
    (end, moved, d): (Halfspace, Halfspace, f64),
    asked: &BTreeMap<FaceId, f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let tol = TOUCH * body.resolution().zone().mm();
    let n = end.outward;
    let short = |b: Option<Extent3d>, of: Halfspace| {
        b.is_some_and(|b| b.span_along(of.origin, n)[1] <= tol)
    };
    // what lies on the end's own plane is not past it, whatever the curves drawn there round to
    let mut on_end = BTreeSet::new();
    for f in body.faces() {
        read(budget, 1, stop)?;
        let plane = plane_of(body, f.id());
        if plane.is_some_and(|p| same_plane(end, p, body)) {
            on_end.insert(f.id());
        }
        let still = asked.get(&f.id()) != Some(&d);
        if still && plane.is_none_or(|p| p.outward.dot(n) > 64.0 * f64::EPSILON) {
            pay_box(f, budget, stop)?;
            if !short(f.surface_box(), moved) {
                return Ok(false);
            }
        }
        let clear = match f.surface() {
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => true,
            Surface::Sphere(s) => {
                let top = s.frame().origin() + n * s.radius().mm();
                (top - end.origin).dot(n) <= tol || off_face(body, f, top, budget, stop)?
            }
            _ => {
                pay_box(f, budget, stop)?;
                short(f.surface_box(), end)
            }
        };
        if !clear {
            return Ok(false);
        }
    }
    let mut held = BTreeSet::new();
    for e in body.edges() {
        read(budget, 1 + e.fins().len(), stop)?;
        if e.fins().any(|u| on_end.contains(&u.face)) {
            held.extend([e.start().id(), e.end().id()]);
            continue;
        }
        match e.shape() {
            // it is its vertex
            EdgeShape::Collapsed => continue,
            EdgeShape::Curve {
                curve: Curve::Nurbs(c),
                ..
            } => read(budget, c.knots().len(), stop)?,
            EdgeShape::Curve { .. } => {}
        }
        if short(e.curve_box(), end) {
            continue;
        }
        match reach(body, &[e.id()], n, end.origin, budget, stop)? {
            Some([_, hi]) if hi <= tol => {}
            _ => return Ok(false),
        }
    }
    for v in body.vertices() {
        read(budget, 1, stop)?;
        if !held.contains(&v.id()) && (v.point() - end.origin).dot(n) > tol {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Pays for what the box about the face `f` is read from: its uses, and the poles of a net.
fn pay_box(f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    pay_uses(f, budget, stop)?;
    match f.surface() {
        Surface::Nurbs(net) => read(budget, net.points().points().len(), stop),
        _ => Ok(()),
    }
}

/// Pays for a walk over the uses of `f`, a unit for each loop and each use: loop by loop, so a face of
/// many holes is not gone over before it is paid for.
fn pay_uses(f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    for lp in &f.record().loops {
        read(budget, 1 + lp.uses.len(), stop)?;
    }
    Ok(())
}

/// Whether the place `p` of the surface of `f` is proved to lie outside the face.
fn off_face(
    body: &Brep,
    f: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    if let Err(e) = f.read_region_within(budget, stop) {
        return OffsetError::of_spent(e.kind()).map_or(Ok(false), Err);
    }
    // the look for the side goes over the uses once
    pay_uses(f, budget, stop)?;
    match scx_bodyq::face_uv(body, f.id(), p, budget, stop) {
        Ok(at) => Ok(at.side == Some(UvSide::Outside)),
        Err(e) => OffsetError::of_spent(e.kind()).map_or(Ok(false), Err),
    }
}

/// The phase in which the hollow is cut at a moved end.
const CUT: &str = "offset: the cut at a moved end";

/// The hollow `made`, offset with the `ends` in place, cut at each one's moved plane: the face the
/// cut leaves is the end's own, moved.
///
/// # Errors
///
/// The Boolean's; [`OffsetError::NoSolid`] where nothing is left.
// perf: a block and a Boolean of the hollow for each end that comes to a corner of a law.
pub(crate) fn cut(
    mut made: Done<Offset>,
    ends: &[End],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    for end in ends {
        cx.trace.event(Event::Phase(CUT));
        // for the balance alone: the report itself goes on whole, with the cut's (`cut_at`)
        let report = &made.report;
        let spent = report.work;
        made = on_the_rest(spent, cx, |cx| cut_at(made, end, cx))
            .inspect_err(|_| cx.scratch.note_unreported(spent))?;
    }
    Ok(made)
}

/// [`cut`] at one end.
fn cut_at(made: Done<Offset>, end: &End, cx: &mut Cx<'_>) -> Result<Done<Offset>, OffsetError> {
    let (frame, size) = (made.body.bounding_box())
        .and_then(|b| room_past(end.plane, b))
        .ok_or(OffsetError::NoSolid)?;
    let block = scx_make::block(&frame, size, cx)
        .map_err(|e| OffsetError::of_spent(e.kind()).unwrap_or(OffsetError::NoSolid))?;
    let step = solid_boolean(&made.body, &block.body, BooleanOp::Subtract, cx)
        .map_err(OffsetError::Boolean)?;
    if step.body.faces().len() == 0 {
        return Err(OffsetError::NoSolid);
    }
    let own: Vec<Origin> = (end.faces.iter())
        .filter(|&&f| made.body.face(f).is_some())
        .map(|&f| Origin::Face(f))
        .collect();
    let changes = operands_as(step.changes, |x| {
        if x == Entity::Face(block.faces.bottom) && !own.is_empty() {
            own.clone()
        } else {
            vec![Origin::Free]
        }
    });
    Ok(made.then(Done::new(step.body, changes, step.report.kind())))
}

/// The block on `plane`, on its outer side, over all of `b`.
fn room_past(plane: Halfspace, b: Extent3d) -> Option<(Frame, [Length; 3])> {
    let across = if plane.outward.x.abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let on = Frame::new(plane.origin, plane.outward, across)?;
    let (x, y) = (on.x().as_vec(), on.y().as_vec());
    let span = |a: Vec3| b.span_along(plane.origin, a);
    let ([x0, x1], [y0, y1], [_, up]) = (span(x), span(y), span(plane.outward));
    let room = 0.1 * (x1 - x0).max(y1 - y0).max(up);
    let at = plane.origin + x * (x0 - room) + y * (y0 - room);
    let size = [
        x1 - x0 + 2.0 * room,
        y1 - y0 + 2.0 * room,
        up.max(0.0) + room,
    ];
    Some((
        Frame::new(at, plane.outward, across)?,
        size.map(Length::from_mm),
    ))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document, FaceId};
    use scx_make::Span;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment};

    use super::pay_uses;
    use crate::error::OffsetError;

    /// A plate with `n` square holes, and its face below.
    fn holed(n: u32) -> (Brep, FaceId) {
        let square = |x: f64, y: f64, side: f64| -> Vec<Segment> {
            let at = [[x, y], [x + side, y], [x + side, y + side], [x, y + side]];
            let at = at.map(|[x, y]| Point2::new(x, y));
            (0..4)
                .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
                .collect()
        };
        let holes = (0..n).map(|i| square(1.0 + 3.0 * f64::from(i), 1.0, 1.0));
        let outer = square(0.0, 0.0, 3.0 * f64::from(n) + 3.0);
        let doc = Document::default();
        let region = Region::new(outer, holes.collect(), doc.resolution()).unwrap();
        let (set, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
        let on = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(2.0));
        let b = scx_make::extrude(&region, &on, span, &mut cx).unwrap().body;
        let low = b.faces().find(|f| f.loops().count() > 1).unwrap().id();
        (b, low)
    }

    /// The walk over a face of many holes is paid loop by loop: all of it on its exact grant, a unit less
    /// runs out, and a stop set is seen at once.
    #[test]
    fn a_face_of_many_holes_is_paid_for_as_it_is_gone_over() {
        for n in [5_u32, 20] {
            let (b, low) = holed(n);
            let f = b.face(low).unwrap();
            let all = u64::from(n + 1) * 5;
            let (mut budget, stop) = (Budget::new(all), Stop::new());
            pay_uses(f, &mut budget, &stop).unwrap();
            assert_eq!(budget.used(), all, "{n}");
            let short = pay_uses(f, &mut Budget::new(all - 1), &stop);
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{n}");
            // what is left runs out in the first loop, and nothing past it is gone over
            let mut little = Budget::new(3);
            assert!(pay_uses(f, &mut little, &stop).is_err());
            assert!(little.used() <= 5, "{n}: {}", little.used());
            stop.set();
            let mut budget = Budget::new(all);
            let stopped = pay_uses(f, &mut budget, &stop);
            assert!(matches!(stopped, Err(OffsetError::Stopped)), "{n}");
            assert_eq!(budget.used(), 0, "{n}");
        }
    }
}
