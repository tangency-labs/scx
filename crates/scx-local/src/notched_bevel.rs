// Written for solidcorex. Apache-2.0.
//! A flat end moved in past the roof of a notch that is cut into the bevel beside it (row PF11454).
//!
//! A notch open at a block's end can cut through the bevel at the end's edge as well. Its roof then ends
//! on the bevel, and is no face beside the end. The end comes to it on its way in, as it grows
//! up the bevel, and from there on it covers the strip over the notch too. The routes of a move read
//! the faces beside the moved one alone: they kept the strip as a lip over the notch, and where the
//! notch's floor was level with the end they ran the bevel on through the block.
//!
//! **What is right.** The bevel only takes a corner off. So the move is made on the body with the corner
//! filled up to the end's plane, over the bevel's own outline: there the end is the whole of the block's end,
//! and the notch cuts it as it cuts any other. Then the bevel is cut again: what the body and the moved
//! one share. An end that moves in adds nothing, so what is not in the body is none of the result, and
//! whatever the move takes away was in its way. A notch passed whole leaves its floor standing
//! over its own footprint, as it does with no bevel there (ruling D129).
//!
//! The filled corner closes in a notch that opens over the end's outline by the bevel alone, and the floor
//! of an opening inside the end goes with it. So what stands on such a floor is put back before the
//! bevel is cut ([`closed_in`]): the body's own between the end's new place and the floor, less what the
//! other picks sweep ([`post`]). It touches the moved end and reaches no further, so nothing of
//! it can come out at the back. A piece of it that would hang free is refused. A roof that leans over the way
//! of the end does not go straight on to the end's plane: there the corner is what the bevel's
//! neighbours run on to, the bevel deleted. That must take nothing from the body, and no filling may
//! leave another notched bevel: such a move is refused by name.
//!
//! **When** ([`roofed`]), read from the input: a flat face not picked, beside a flat one moved in, leans back
//! from it, lies wholly behind it and is bounded by lines, and an edge of its outline clear of the
//! moved face has the bevel on its deeper side, nearer than the move goes. What is over that edge must
//! not look to the end as the bevel does: that is a corner of the body, said as [`Notched::Corner`] and
//! left to the direct move, which builds it or refuses it by name. And it must be a wall of a notch
//! ([`in_notch`]): walls that meet in inside edges, open at the end, with a back wall that looks to it. Where
//! the slanting planes of a roof meet there is none, and those moves are left alone. So are those at a
//! wall that looks to the end where no back wall is square to the way of the end, and a notch with walls
//! that lean across that way: the filled corner would not follow them. Short of that edge the
//! plain move is the body. An edge of an opening inside the bevel is none: the end does not meet it.
//!
//! Where another pick comes in over the bevels and all of the notches ([`taken`]), nothing of them is left: the
//! walls of the notches are deleted first, so that no face of theirs stops a pick that ends a hair short of it, level
//! with it or a hair past it, and nothing is cut again. A notch, or a post, that would be left exactly as
//! high as the resolution is refused by name. Where a notch with leaning walls stands beside a straight one, neither way does for both. Then the walls of all of
//! them are deleted ([`Bevel::walls`]) and the notches cut again at the end. So are straight ones that the
//! filled corner would close in, where the move can't pass the floor of an opening ([`shut_in`]).
//!
//! perf: a move of flat faces in pays a unit for each face at each edge of a picked face, and for a face beside
//! it that leans back its own edges. A bevel with such a roof pays two Booleans of the whole body besides
//! the move, a third where a wall of the notch leans, one more for each floor passed, and one for each other
//! pick that sweeps over what stands there. All steps share the caller's allowance. The picks, what is left of them
//! after a step and every bound pay as they are read; composing the steps' histories is not paid for.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Convexity};
use scx_boolean::{BooleanOp, NoItems};
use scx_brep::op::{Closure, Cx, Done, Mm, UsedUp};
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, KeptIndex, Operand,
    Origin, Origins, Use,
};
use scx_curve::{Curve, CurveError};
use scx_make::Span;
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::error::LocalError;
use crate::left_standing::Goes;
use crate::motion::MoveRefusal;
use crate::paid::Ranged;
use crate::swept::both;
use crate::wedge::operand_as;

/// The least sine and cosine between a bevel and the end beside it: under it the two are one plane,
/// or the bevel is a wall.
const LEAN: f64 = 1e-9;

/// The least cosine to the way of the end of what counts as the floor of a notch, and not as a wall of it.
const FLOOR: f64 = 0.7;

/// The part of the resolution that a floor may be out of square by, over the whole of it.
const SQUARE: f64 = 0.01;

/// What rounding may add to a depth, mm: a lip exactly as thick as the resolution is the plain move's.
const TIE: f64 = 1e-9;

/// The body of a move with the corners filled that its notched bevels take off
/// ([`without_notched_bevels`]).
#[derive(Debug)]
pub struct Unbevelled {
    done: Done<NoItems>,
    bevels: Vec<Bevel>,
    /// The picks that look another way than the end of the first bevel.
    first: BTreeSet<FaceId>,
    /// How far each pick goes out of the material.
    asks: Vec<(FaceId, Goes)>,
    /// The floors passed in the notches that the filled corners close in, and what stands on each.
    posts: Vec<Post>,
}

/// What stands on a floor that an end went past.
#[derive(Debug)]
struct Post {
    floor: FaceId,
    /// The bevel whose filled corner closes the floor in.
    bevel: FaceId,
    end: FaceId,
    solid: Brep,
    /// Whether it is shown to lie in the body given, so that it need not be cut to it.
    inside: bool,
}

/// What a move of flat ends in finds of notched bevels beside them ([`without_notched_bevels`]).
#[derive(Debug)]
pub enum Notched {
    /// None: the move is any other.
    No,
    /// A bevel that meets a wall which looks to the end as it does, over the way of the end. The direct
    /// move's rule holds there, and no strip of the bevel may be left standing.
    Corner,
    /// Notched bevels, their corners filled.
    Filled(Box<Unbevelled>),
}

/// A bevel beside a moved end.
#[derive(Debug)]
struct Bevel {
    face: FaceId,
    end: FaceId,
    /// How deep behind the end its far edge lies, mm.
    back: f64,
    /// What of the notches is beside the bevel, over the way of the end.
    roofs: BTreeSet<FaceId>,
    /// Whether one of these looks to the end's old place as the bevel does ([`Notched::Corner`]).
    corner: bool,
    /// The walls to delete instead of filling the corner: of every notch passed beside the end, where one of them
    /// has walls that lean across its way, which the filled corner would not follow, or where the move can't
    /// pass the floor of one that it would close in.
    walls: BTreeSet<FaceId>,
    /// The plane another pick comes in to over the bevels of the end and all of `walls` ([`taken`]).
    taken: Option<Taken>,
}

/// Where another pick comes in to over a bevel and its notches.
#[derive(Clone, Copy, Debug)]
struct Taken {
    /// The pick's plane before the move and its way out, and how far out of the material it goes, mm.
    plane: (Point3, Vec3),
    by: f64,
    /// Whether it can't be told if a layer of the notch as thick as the resolution is left.
    layer: bool,
}

/// What rounding can put into the way `d . (p - at)` between two stored points, mm. The difference is taken
/// first, so only the digits the two were stored with count for their distance from the origin: a step of
/// rounding or two each.
fn rounds((at, d): (Point3, Vec3), p: Point3) -> f64 {
    let size = |v: Vec3| (v.x * d.x).abs() + (v.y * d.y).abs() + (v.z * d.z).abs();
    4.0 * f64::EPSILON * (size(at.to_vec()) + size(p.to_vec()) + (p - at).length())
}

/// Whether a flat face of `body` that looks along the pick's way stands over its new plane by the whole
/// resolution, as far as can be told: the pick, or what was cut again after it, stopped level with something.
fn stands_over(
    body: &Brep,
    t: Taken,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let zone = body.resolution().zone().mm();
    let (at, out) = t.plane;
    for f in body.faces() {
        pay(1, budget, cx)?;
        let Some((_, n)) = outward(f).filter(|(_, n)| n.dot(out) > FLOOR) else {
            continue;
        };
        if !square_to(f, n, out, zone, budget, cx)? {
            continue;
        }
        for u in f.uses() {
            pay(1, budget, cx)?;
            let p = u.start().point();
            let (over, e) = ((p - at).dot(out) - t.by, rounds(t.plane, p));
            if over >= zone - e && over <= zone + e {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// What is cut into a bevel that an end passes.
#[derive(Debug, Default)]
struct Passed {
    /// The walls of the notches that go straight along the way of the end.
    straight: BTreeSet<FaceId>,
    /// The walls of those that lean across it ([`Cut::Skew`]).
    leaning: BTreeSet<FaceId>,
}

/// The way along the edge of a bevel that looks along `up` and an end that looks along `out`.
fn level(out: Vec3, up: Vec3) -> Vec3 {
    let along = out.cross(up);
    along * (1.0 / along.length())
}

/// `n` units of a walk asked for before they are done, of `budget` and in the scratch's sum.
///
/// # Errors
///
/// The stop, or the budget spent.
pub fn pay(n: usize, budget: &mut Budget, cx: &mut Cx<'_>) -> Result<(), LocalError> {
    #[cfg(test)]
    tests::sets_the_stop(cx.stop);
    crate::room::pay(n, budget, cx.stop)?;
    cx.scratch.note_charged(n as u64);
    Ok(())
}

/// Asks [`pay`] for each step of a read of [`crate::paid`].
fn paying<'a>(
    budget: &'a mut Budget,
    cx: &'a mut Cx<'_>,
) -> impl FnMut(usize) -> Result<(), LocalError> + 'a {
    |n| pay(n, budget, cx)
}

/// What each of `faces` went to by `changes`, with the face it was, in their order: each change read once
/// for them all.
///
/// # Errors
///
/// The stop, or the budget spent.
pub fn went(
    changes: &Changes,
    faces: impl IntoIterator<Item = FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<(FaceId, FaceId)>, LocalError> {
    let kept = changes.faces.kept_index(|n| pay(n, budget, cx))?;
    let mut out = Vec::new();
    for was in faces {
        pay(1, budget, cx)?;
        for now in kept.of(was) {
            pay(1, budget, cx)?;
            out.push((now, was));
        }
    }
    Ok(out)
}

/// The faces across the edges of `face`, one for each fin there.
fn across(face: Face<'_>, budget: &mut Budget, cx: &mut Cx<'_>) -> Result<Vec<FaceId>, LocalError> {
    let mut out = Vec::new();
    for x in face.uses().flat_map(|u| u.edge().fins()) {
        pay(1, budget, cx)?;
        if x.face != face.id() {
            out.push(x.face);
        }
    }
    Ok(out)
}

/// The Boolean `op` of `a` and `b` on what is left of `budget`. Its work is in its report, the scratch's sum
/// has a part of it alone: it is paid whole in both.
fn joined(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LocalError> {
    let mut own = Budget::new(budget.remaining());
    let step = cx.metered(&mut own, |cx| both(a, b, op, cx))?;
    let work = step.report.work.max(own.used());
    cx.scratch.note_charged(work - own.used());
    budget.charge(work).map_err(CurveError::Exhausted)?;
    Ok(step)
}

/// A flat face's point and its normal out of the material.
pub(crate) fn outward(face: Face<'_>) -> Option<(Point3, Vec3)> {
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let z = p.frame().z().as_vec();
    let solid = |s| face.shell(s).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => Some((p.frame().origin(), z)),
        (true, false) => Some((p.frame().origin(), -z)),
        _ => None,
    }
}

/// How wide `face` is along `d`, by its certified range; without end where it has none.
fn width(face: Face<'_>, d: Vec3, budget: &mut Budget, cx: &mut Cx<'_>) -> Result<f64, LocalError> {
    let read = Ranged::new(face, &mut paying(budget, cx))?;
    let on = read.along(d, &mut paying(budget, cx))?;
    Ok(on.map_or(f64::INFINITY, |x| x.hi - x.lo))
}

/// Whether the flat `face` leans back from the flat `end`. A lean too small to say so by its angle is
/// read over the face: it counts where the face goes back, and to the side, by more than the resolution.
fn leans_back(
    face: Face<'_>,
    end: Face<'_>,
    zone: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let (Some((_, out)), Some((_, n))) = (outward(end), outward(face)) else {
        return Ok(false);
    };
    let (up, flat) = (n.dot(out), n.cross(out).length());
    if up <= 0.0 || flat <= 0.0 {
        return Ok(false);
    }
    if up > LEAN && flat > LEAN {
        return Ok(true);
    }
    let aside = (n - out * up) * (1.0 / flat);
    Ok(width(face, out, budget, cx)? > zone && width(face, aside, budget, cx)? > zone)
}

/// Whether two flat faces lie on one plane, the material on one side: each whole face within `zone` of the
/// other's plane. An angle says nothing of that: over 20 m a billionth is two resolutions.
fn one_plane(
    a: Face<'_>,
    b: Face<'_>,
    zone: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let (Some((p, n)), Some((q, m))) = (outward(a), outward(b)) else {
        return Ok(false);
    };
    if a.id() == b.id() {
        return Ok(true);
    }
    if n.dot(m) <= 0.0 {
        return Ok(false);
    }
    for (face, at, d) in [(a, q, m), (b, p, n)] {
        let read = Ranged::new(face, &mut paying(budget, cx))?;
        let level = at.to_vec().dot(d);
        let on = read.along(d, &mut paying(budget, cx))?;
        if on.is_none_or(|x| x.lo < level - zone || x.hi > level + zone) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the flat `face` with the normal `n` is square to `d` over the whole of it: its points
/// stand apart along `d` by no more than a hundredth of the resolution.
fn square_to(
    face: Face<'_>,
    n: Vec3,
    d: Vec3,
    zone: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let off = n.cross(d).length();
    if off <= 0.0 {
        return Ok(true);
    }
    let bounds = crate::paid::bounding_box(face, &mut paying(budget, cx))?;
    let wide = bounds.map_or(f64::INFINITY, |b| off * (b.max() - b.min()).length());
    Ok(wide <= SQUARE * zone)
}

/// Whether the flat `face` with the normal `n` goes straight along `d` over the whole of it: what goes along
/// `d` from one end of it to the other leaves its plane by no more than a hundredth of the resolution.
fn straight_along(
    face: Face<'_>,
    n: Vec3,
    d: Vec3,
    zone: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let off = n.dot(d).abs();
    Ok(off <= 0.0 || off * width(face, d, budget, cx)? <= SQUARE * zone)
}

/// The least depth of a face behind a plane ([`nearest`]), mm.
#[derive(Clone, Copy, Debug)]
struct Depth {
    /// Nothing of the face is nearer than this.
    low: f64,
    /// A corner of it is this near.
    seen: f64,
    /// What rounding may have put into either.
    e: f64,
}

/// The least depth of `face` behind the plane through `at` with the normal `out`. A flat face with
/// straight edges alone has it at a corner. Any other can come nearer between its corners: there it is
/// read from the certified range, which may say too little and never too much.
fn nearest(
    face: Face<'_>,
    (at, out): (Point3, Vec3),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Depth, LocalError> {
    let mut near = Depth {
        low: f64::INFINITY,
        seen: f64::INFINITY,
        e: rounds((at, out), at),
    };
    let mut lines = matches!(face.surface(), Surface::Plane(_));
    for u in face.uses() {
        pay(1, budget, cx)?;
        let p = u.start().point();
        near.seen = near.seen.min((at - p).dot(out));
        near.e = near.e.max(rounds((at, out), p));
        lines &= is_line(u.edge());
    }
    near.low = near.seen;
    if !lines {
        let read = Ranged::new(face, &mut paying(budget, cx))?;
        let on = read.along(out, &mut paying(budget, cx))?;
        let hi = on.map_or(f64::INFINITY, |x| x.hi);
        near.low = near.low.min(at.to_vec().dot(out) - hi);
    }
    Ok(near)
}

/// Whether `edge` is a straight line.
fn is_line(edge: Edge<'_>) -> bool {
    matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}

/// The notches read on one bevel ([`in_notch`]).
#[derive(Debug, Default)]
struct Read {
    /// What each wall read is one of, by its place in `walls`.
    of: BTreeMap<FaceId, (Cut, usize)>,
    /// The walls read together.
    walls: Vec<BTreeSet<FaceId>>,
}

/// What a wall over an edge of a bevel is ([`in_notch`]).
#[derive(Clone, Copy, Debug)]
enum Cut {
    /// No wall of a notch.
    None,
    /// The notch has walls that lean across the way of the end: the filled corner does not follow them. Such a
    /// move is left to the plain route.
    Skew,
    /// Every wall goes straight along the way of the end, but one on the bevel, which may go up or down.
    Notch {
        /// Whether a back wall is square to the way of the end.
        square: bool,
    },
}

/// Whether the wall `on` over the `edge` of `bevel` is one of a notch cut into the bevel and the `end`: an
/// outside edge, and from the wall over inside edges alone, never over to the bevel or the end, there
/// is a wall that is open at the end and a back wall that looks to it. The planes of a roof
/// or a crystal meet in no such place, however they lean: there the bevel is a face of the body, and nothing
/// was cut from it. What was read of a wall is kept in `read`; the number is its place there.
fn in_notch(
    body: &Brep,
    (edge, on): (EdgeId, Face<'_>),
    (bevel, end): (Face<'_>, Face<'_>),
    read: &mut Read,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Cut, usize), LocalError> {
    if turn(body, edge, budget, cx)? != Some(Convexity::Convex) {
        return Ok((Cut::None, 0));
    }
    if let Some(&is) = read.of.get(&on.id()) {
        return Ok(is);
    }
    let (Some((at, out)), Some((_, up))) = (outward(end), outward(bevel)) else {
        return Ok((Cut::None, 0));
    };
    let level = level(out, up);
    let zone = body.resolution().zone().mm();
    let (mut seen, mut next) = (BTreeSet::from([on.id()]), vec![on.id()]);
    let (mut open, mut back, mut out_of_it, mut skew) = (false, None, false, false);
    while let Some(f) = next.pop().and_then(|f| body.face(f)) {
        let mut roof = false;
        for u in f.uses() {
            pay(1, budget, cx)?;
            let e = u.edge();
            for x in e.fins() {
                pay(1, budget, cx)?;
                open |= x.face == end.id();
                roof |= x.face == bevel.id();
            }
            match turn(body, e.id(), budget, cx)? {
                Some(Convexity::Convex) => continue,
                Some(Convexity::Concave | Convexity::Tangent) => {}
                _ => out_of_it = true,
            }
            for x in e.fins().filter(|x| x.face != f.id()) {
                pay(1, budget, cx)?;
                out_of_it |= x.face == bevel.id() || x.face == end.id();
                if seen.insert(x.face) {
                    next.push(x.face);
                }
            }
        }
        if let Some((_, n)) = outward(f) {
            if n.dot(out) > FLOOR && nearest(f, (at, out), budget, cx)?.low > zone {
                *back.get_or_insert(false) |= square_to(f, n, out, zone, budget, cx)?;
            } else if !straight_along(f, n, out, zone, budget, cx)? {
                skew |= !roof || !straight_along(f, n, level, zone, budget, cx)?;
            }
        }
        if out_of_it {
            break;
        }
    }
    let is = match back {
        Some(square) if open && !out_of_it && seen.len() > 1 => {
            if skew {
                Cut::Skew
            } else {
                Cut::Notch { square }
            }
        }
        _ => Cut::None,
    };
    let is = (is, read.walls.len());
    read.of.extend(seen.iter().map(|&f| (f, is)));
    read.walls.push(seen);
    Ok(is)
}

/// Whether the faces at `edge` meet at one angle all along it, by what they are: a line of planes, cylinders
/// and cones, which has one normal along it on each, or a circle of these and spheres, all of which
/// turn about its axis.
fn one_turn(body: &Brep, edge: Edge<'_>) -> bool {
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return false;
    };
    // More than two make no such edge, however many.
    if edge.fins().nth(2).is_some() {
        return false;
    }
    edge.fins().all(|x| {
        let Some(face) = body.face(x.face) else {
            return false;
        };
        matches!(
            (curve, face.surface()),
            (
                Curve::Line(_) | Curve::Circle(_),
                Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_),
            ) | (Curve::Circle(_), Surface::Sphere(_))
        )
    })
}

/// How the faces at `edge` meet, all along it; `None` where that can't be read, or where it may change on the way
/// ([`one_turn`]): one end says nothing of the rest there.
fn turn(
    body: &Brep,
    edge: EdgeId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Convexity>, LocalError> {
    let Some(from) = body
        .edge(edge)
        .filter(|&e| one_turn(body, e))
        .map(|e| e.start().id())
    else {
        return Ok(None);
    };
    let mut own = Budget::new(budget.remaining());
    let read = scx_bodyq::convex_at_metered(body, edge, from, LEAN, &mut own, cx.stop);
    pay(
        usize::try_from(own.used()).unwrap_or(usize::MAX),
        budget,
        cx,
    )?;
    match read {
        Ok(turn) => Ok(Some(turn)),
        Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
        Err(BodyqError::Exhausted { .. }) => {
            let over = budget.remaining().saturating_add(1);
            budget.charge(over).map_err(CurveError::Exhausted)?;
            Ok(None)
        }
        Err(_) => Ok(None),
    }
}

/// Whether `bevel`, which leans back from `end`, is a bevel, and an end moved in by `depth` passes the
/// roof of a notch in it (module docs): the bevel as it is cut again. Another bevel of the end, one of
/// `bevels`, is no roof where the two meet, nor is a piece of it that the notch cut off.
fn roofed(
    body: &Brep,
    bevel: Face<'_>,
    end: Face<'_>,
    bevels: &[Face<'_>],
    depth: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Bevel, Passed)>, LocalError> {
    let zone = body.resolution().zone().mm();
    let (Some((at, out)), Surface::Plane(plane)) = (outward(end), bevel.surface()) else {
        return Ok(None);
    };
    let deep = |p: Point3| (at - p).dot(out);
    let mut notches = Read::default();
    let (mut skews, mut plains) = (BTreeSet::new(), BTreeSet::new());
    let (mut roofs, mut back, mut corner) = (BTreeSet::new(), 0.0_f64, false);
    for (i, u) in bevel
        .loops()
        .enumerate()
        .flat_map(|(i, lp)| lp.uses().map(move |u| (i, u)))
    {
        pay(1, budget, cx)?;
        let edge = u.edge();
        let straight = is_line(edge);
        let (from, to) = (edge.start().point(), edge.end().point());
        let near = deep(from).min(deep(to));
        if !straight || near < -zone {
            return Ok(None);
        }
        back = back.max(deep(from)).max(deep(to));
        let along = match u.sense() {
            Sense::Forward => to - from,
            Sense::Reversed => from - to,
        };
        // The face lies on the left of its use, seen from the front of its plane.
        let inward = plane.frame().z().as_vec().cross(along);
        if i == 0
            && near > zone
            && depth - near > zone + TIE
            && inward.dot(out) < -LEAN * along.length()
        {
            for on in edge.fins().filter_map(|x| body.face(x.face)) {
                let mut bevelled = false;
                for &b in bevels {
                    pay(1, budget, cx)?;
                    bevelled = bevelled || one_plane(on, b, zone, budget, cx)?;
                }
                if on.id() == bevel.id() || bevelled {
                    continue;
                }
                let at = (edge.id(), on);
                let (cut, k) = in_notch(body, at, (bevel, end), &mut notches, budget, cx)?;
                match cut {
                    Cut::None => {}
                    Cut::Skew => {
                        skews.insert(k);
                    }
                    Cut::Notch { square } => {
                        let looks = leans_back(on, end, zone, budget, cx)?;
                        // It looks to the end, and no back wall is square to the way of the end.
                        if looks && !square {
                            skews.insert(k);
                            continue;
                        }
                        plains.insert(k);
                        corner |= looks;
                        roofs.insert(on.id());
                    }
                }
            }
        }
    }
    if plains.is_empty() && skews.is_empty() {
        return Ok(None);
    }
    let mut passed = Passed::default();
    // One that is both looks to the end somewhere, with no back wall square to its way.
    for &k in plains.union(&skews) {
        let to = if skews.contains(&k) {
            &mut passed.leaning
        } else {
            &mut passed.straight
        };
        for &f in notches.walls.get(k).into_iter().flatten() {
            pay(1, budget, cx)?;
            to.insert(f);
        }
    }
    let bevel = Bevel {
        face: bevel.id(),
        end: end.id(),
        back,
        roofs,
        corner,
        walls: BTreeSet::new(),
        taken: None,
    };
    Ok(Some((bevel, passed)))
}

/// The walls of the notches beside `end` that lean across its way, but for those over a face of `not`: such a
/// one can leave the bevel `of` alone, or come out over its far edge.
fn leaning_beside(
    body: &Brep,
    end: Face<'_>,
    of: Face<'_>,
    not: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let (mut read, mut out) = (Read::default(), BTreeSet::new());
    for u in end.uses() {
        for x in u.edge().fins() {
            pay(1, budget, cx)?;
            let Some(on) = body.face(x.face).filter(|f| !not.contains(&f.id())) else {
                continue;
            };
            let at = (u.edge().id(), on);
            let (cut, k) = in_notch(body, at, (of, end), &mut read, budget, cx)?;
            if matches!(cut, Cut::Skew) {
                for &f in read.walls.get(k).into_iter().flatten() {
                    pay(1, budget, cx)?;
                    out.insert(f);
                }
            }
        }
    }
    Ok(out)
}

/// Whether one of the notches with the walls `walls`, straight ones beside `end`, opens on the faces of `not` alone,
/// the end and the bevels beside it, and has a floor that the end moved in by `depth` passes: with the corner
/// filled it is an opening inside the end.
fn shut_in(
    body: &Brep,
    end: Face<'_>,
    not: &BTreeSet<FaceId>,
    walls: &BTreeSet<FaceId>,
    depth: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let zone = body.resolution().zone().mm();
    let Some(plane) = outward(end) else {
        return Ok(false);
    };
    for f in walls.iter().filter_map(|&f| body.face(f)) {
        pay(1, budget, cx)?;
        if passed(f, plane, depth, zone, budget, cx)?.is_none() {
            continue;
        }
        let (mut seen, mut next) = (BTreeSet::from([f.id()]), vec![f]);
        let mut open = false;
        while let Some(g) = next.pop() {
            for h in across(g, budget, cx)? {
                if !walls.contains(&h) {
                    open |= !not.contains(&h);
                } else if seen.insert(h) {
                    next.extend(body.face(h));
                }
            }
        }
        if !open {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The plane that a pick of `asks` other than `end` comes in to over the whole of `faces` ([`nearest`]).
/// A layer of them thinner than the resolution may be left: a pick that ends so near to a wall of the
/// notch stops level with it instead. One that is thicker, however little, stays, and the move is any other.
/// Between the two it is not told ([`Taken::layer`]).
///
/// The layer is the way the pick goes less the depth of the faces behind the pick's own plane: both are lengths on
/// the body, wherever that stands.
fn taken(
    body: &Brep,
    end: FaceId,
    asks: &[(FaceId, f64)],
    faces: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Taken>, LocalError> {
    let zone = body.resolution().zone().mm();
    let mut untold = None;
    for &(f, by) in asks {
        pay(1, budget, cx)?;
        let plane = body.face(f).and_then(outward).filter(|_| f != end);
        let Some((at, out)) = plane else {
            continue;
        };
        let (mut stays, mut layer) = (false, false);
        for g in faces.iter().filter_map(|&g| body.face(g)) {
            // How far its lowest point is over the pick's own plane.
            let over = nearest(g, (at, -out), budget, cx)?;
            stays = by - over.seen - over.e > zone;
            layer |= by - over.low + over.e >= zone;
            if stays {
                break;
            }
        }
        if stays {
            continue;
        }
        let taken = Taken {
            plane: (at, out),
            by,
            layer,
        };
        if !layer {
            return Ok(Some(taken));
        }
        untold = untold.or(Some(taken));
    }
    Ok(untold)
}

/// The bevels of `body` whose notch an end of `asks` passes the roof of, each face of `asks` moved out of
/// the material by its distance, mm: none unless every one is flat and moves in. `solid` as
/// [`without_notched_bevels`] has it.
fn notched(
    body: &Brep,
    asks: &[(FaceId, f64)],
    solid: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<Bevel>, LocalError> {
    let zone = body.resolution().zone().mm();
    let flat = |f: FaceId| body.face(f).and_then(outward).is_some();
    let mut picked = BTreeSet::new();
    // All at once: what the look costs does not hang on the order of the picks.
    pay(asks.len(), budget, cx)?;
    for &(f, by) in asks {
        if !(by.is_finite() && by < -zone && flat(f)) {
            return Ok(Vec::new());
        }
        picked.insert(f);
    }
    let mut found = Vec::new();
    for &(f, by) in asks {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        let Some(end) = body.face(f) else { continue };
        let mut beside: BTreeSet<FaceId> = across(end, budget, cx)?.into_iter().collect();
        beside.retain(|g| !picked.contains(g));
        let mut lean: Vec<Face<'_>> = Vec::new();
        for g in beside.into_iter().filter_map(|g| body.face(g)) {
            if leans_back(g, end, zone, budget, cx)? {
                lean.push(g);
            }
        }
        let mut here = Vec::new();
        for &g in &lean {
            here.extend(roofed(body, g, end, &lean, -by, budget, cx)?);
        }
        // Leaning notches alone are left to the plain route.
        pay(here.len(), budget, cx)?;
        let Some(of) = here.iter().find(|x| !x.1.straight.is_empty()) else {
            continue;
        };
        let Some(of) = body.face(of.0.face) else {
            continue;
        };
        let mut not: BTreeSet<FaceId> = lean.iter().map(|f| f.id()).collect();
        not.insert(end.id());
        let walls = leaning_beside(body, end, of, &not, budget, cx)?;
        let mut all = walls.clone();
        for (_, passed) in &here {
            for &f in passed.straight.iter().chain(&passed.leaning) {
                pay(1, budget, cx)?;
                all.insert(f);
            }
        }
        let gone = if asks.len() > 1 {
            pay(here.len(), budget, cx)?;
            let mut faces = all.clone();
            faces.extend(here.iter().map(|x| x.0.face));
            taken(body, f, asks, &faces, budget, cx)?
        } else {
            None
        };
        let mut fill =
            gone.is_none() && walls.is_empty() && here.iter().all(|x| x.1.leaning.is_empty());
        if fill && solid {
            for (_, passed) in &here {
                fill &= !shut_in(body, end, &not, &passed.straight, -by, budget, cx)?;
            }
        }
        if fill {
            found.extend(here.into_iter().map(|x| x.0));
            continue;
        }
        for (mut bevel, _) in here {
            pay(all.len(), budget, cx)?;
            bevel.corner = false;
            bevel.taken = gone;
            bevel.walls.clone_from(&all);
            found.push(bevel);
        }
    }
    Ok(found)
}

/// The ends of `asks` that notched bevels are filled for ([`without_notched_bevels`]), so that the
/// move of each is a plain cut through the body: what such an end goes past goes with it, and it has no way round anything.
pub(crate) fn plain_cuts(
    body: &Brep,
    asks: &[(FaceId, Goes)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut by = Vec::with_capacity(asks.len());
    for (f, goes) in asks {
        pay(1, budget, cx)?;
        let far = body.face(*f).and_then(outward);
        let Some(far) = far.and_then(|(at, out)| goes.travel(at, out)) else {
            return Ok(BTreeSet::new());
        };
        by.push((*f, far));
    }
    let found = notched(body, &by, false, budget, cx)?;
    pay(found.len(), budget, cx)?;
    let part = found.iter().filter(|b| b.corner);
    let part: BTreeSet<FaceId> = part.map(|b| b.end).collect();
    let ends = found.iter().map(|b| b.end);
    Ok(ends.filter(|f| !part.contains(f)).collect())
}

/// The corner `of` takes off, over the bevel's own outline: from the end's plane to the bevel's far edge.
fn corner(
    body: &Brep,
    of: &Bevel,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, LocalError> {
    let (Some(bevel), Some(end)) = (body.face(of.face), body.face(of.end)) else {
        return Ok(None);
    };
    let (Some((at, out)), Surface::Plane(plane)) = (outward(end), end.surface()) else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(at, out, plane.frame().x().as_vec()) else {
        return Ok(None);
    };
    let mut loops = Vec::new();
    for lp in bevel.loops() {
        let mut on: Vec<Point2> = Vec::new();
        for u in lp.uses() {
            pay(1, budget, cx)?;
            let p = frame.to_local(u.start().point());
            on.push(Point2::new(p.x, p.y));
        }
        let next = on.iter().cycle().skip(1);
        let sides = on.iter().zip(next).map(|(&p, &q)| Segment::line(p, q));
        loops.push(sides.collect::<Vec<_>>());
    }
    let span = Span::new(Length::from_mm(-of.back), Length::ZERO);
    extruded(body, loops, &frame, span, budget, cx)
}

/// The prism over `loops` in `frame`, outer first; `None` where they bound no region of `body`'s resolution.
fn extruded(
    body: &Brep,
    loops: Vec<Vec<Segment>>,
    frame: &Frame,
    span: Span,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, LocalError> {
    let mut loops = loops.into_iter();
    let Some(outer) = loops.next() else {
        return Ok(None);
    };
    let Ok(region) = Region::new(outer, loops.collect(), body.resolution()) else {
        return Ok(None);
    };
    let since = cx.scratch.unreported();
    let made = cx.metered(budget, |cx| {
        crate::plug::made(cx, |cx| scx_make::extrude(&region, frame, span, cx))
    });
    // `budget` has the look at the tool with it.
    cx.scratch.take_unreported(since);
    Ok(made?.map(|made| made.body))
}

/// The prism over the flat `face`, `depth` deep into the material.
fn into(
    body: &Brep,
    face: Face<'_>,
    depth: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, LocalError> {
    let (Some((_, n)), Surface::Plane(plane)) = (outward(face), face.surface()) else {
        return Ok(None);
    };
    crate::paid::outline(face, &mut paying(budget, cx))?;
    let Some(loops) = crate::loops::plane_loops(face) else {
        return Ok(None);
    };
    let span = if n.dot(plane.frame().z().as_vec()) > 0.0 {
        Span::new(Length::from_mm(-depth), Length::ZERO)
    } else {
        Span::new(Length::ZERO, Length::from_mm(depth))
    };
    extruded(body, loops, plane.frame(), span, budget, cx)
}

/// Whether a roof of the notches in `of` leans over the way of the end: the corner's sides go straight
/// along it. A floor the bevel ends on is square to it, and is no roof.
fn leans(
    body: &Brep,
    of: &Bevel,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let zone = body.resolution().zone().mm();
    let Some((_, out)) = body.face(of.end).and_then(outward) else {
        return Ok(true);
    };
    for &f in &of.roofs {
        pay(1, budget, cx)?;
        let Some((face, (_, n))) = body.face(f).and_then(|x| Some((x, outward(x)?))) else {
            return Ok(true);
        };
        if !straight_along(face, n, out, zone, budget, cx)?
            && !square_to(face, n, out, zone, budget, cx)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How far an end at the point `at` that looks along `out`, moved in by `depth`, goes past the floor `face` of
/// a notch, mm, and whether the floor is square to its way over the whole of it; `None` for a face that is no
/// floor, or not passed.
fn passed(
    face: Face<'_>,
    (at, out): (Point3, Vec3),
    depth: f64,
    zone: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(f64, bool)>, LocalError> {
    let Some((_, n)) = outward(face).filter(|(_, n)| n.dot(out) > FLOOR) else {
        return Ok(None);
    };
    let near = nearest(face, (at, out), budget, cx)?.low;
    if depth - near <= zone {
        return Ok(None);
    }
    let square = square_to(face, n, out, zone, budget, cx)?;
    Ok(Some((depth - near, square)))
}

/// The floors of the notches of `of` deleted ([`Bevel::walls`]) that an end moved in by `depth`
/// passes, each with how far behind it the end goes, mm. `None` where one is not square to its way.
fn deleted_floors(
    body: &Brep,
    of: &Bevel,
    depth: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<BTreeMap<FaceId, f64>>, LocalError> {
    let zone = body.resolution().zone().mm();
    let Some(end) = body.face(of.end).and_then(outward) else {
        return Ok(None);
    };
    let mut floors = BTreeMap::new();
    for &f in &of.walls {
        pay(1, budget, cx)?;
        let Some(face) = body.face(f) else { continue };
        match passed(face, end, depth, zone, budget, cx)? {
            Some((deep, true)) => {
                floors.insert(f, deep);
            }
            Some((_, false)) => return Ok(None),
            None => {}
        }
    }
    Ok(Some(floors))
}

/// The floors of `body` in the notches that the corner `filled` over `of` closes in, those an end moved
/// in by `depth` passes, each with how far behind it the end goes, mm. `None` where one is passed and such a notch
/// opens elsewhere in the end's outline too, or one passed is not square to the way of the end over the
/// whole of it: what stands on it has no flat foot.
///
/// Such a notch opens over the end's outline by the bevel alone. So its floor stands (ruling D129), but in
/// the filled body it is an opening inside the end, whose floor goes.
fn closed_in(
    body: &Brep,
    filled: &Brep,
    of: &Bevel,
    depth: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<BTreeMap<FaceId, f64>>, LocalError> {
    let zone = body.resolution().zone().mm();
    let (Some(was), Some(end)) = (body.face(of.end), filled.face(of.end)) else {
        return Ok(None);
    };
    let Some((at, out)) = outward(was) else {
        return Ok(None);
    };
    let known: BTreeSet<FaceId> = across(was, budget, cx)?.into_iter().collect();
    let (mut round, mut open) = (BTreeSet::new(), Vec::new());
    for (i, lp) in end.loops().enumerate() {
        let mut beside = Vec::new();
        for x in lp.uses().flat_map(|u| u.edge().fins()) {
            pay(1, budget, cx)?;
            if x.face != of.end {
                beside.push(x.face);
            }
        }
        if i == 0 {
            round.extend(beside);
        } else if beside.iter().any(|g| known.contains(g))
            && beside.iter().any(|g| !known.contains(g))
        {
            open.extend(beside);
        }
    }
    let (mut seen, mut floors) = (BTreeSet::from([of.end]), BTreeMap::new());
    let (mut elsewhere, mut slanted) = (false, false);
    while let Some(f) = open.pop() {
        if !seen.insert(f) {
            continue;
        }
        if round.contains(&f) {
            elsewhere = true;
            continue;
        }
        let Some(face) = filled.face(f) else { continue };
        if let Some((deep, square)) = passed(face, (at, out), depth, zone, budget, cx)? {
            slanted |= !square;
            floors.insert(f, deep);
        }
        open.extend(across(face, budget, cx)?);
    }
    let shown = !(elsewhere || slanted) || floors.is_empty();
    Ok(shown.then_some(floors))
}

/// What stands on `floor` when the end `of` went `deep` past it: what `body` has between the end's new
/// place and the floor, less what the other picks of `asks` sweep, their outlines read on `filled`.
/// `Ok(None)` where nothing is left of it, `Err(None)` where a prism it takes is not made.
fn post(
    body: &Brep,
    filled: &Brep,
    of: &Bevel,
    (floor, deep): (FaceId, f64),
    asks: &[(FaceId, f64)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Option<Post>, NoPrism>, LocalError> {
    let Some(face) = body.face(floor) else {
        return Ok(Err(NoPrism));
    };
    let Some(mut solid) = into(body, face, deep, budget, cx)? else {
        return Ok(Err(NoPrism));
    };
    let inside = clear(body, face, deep, budget, cx)?;
    let under = Ranged::new(face, &mut paying(budget, cx))?;
    for &(f, by) in asks {
        pay(1, budget, cx)?;
        if f == of.end {
            continue;
        }
        let Some((pick, (q, m))) = filled.face(f).and_then(|p| Some((p, outward(p)?))) else {
            return Ok(Err(NoPrism));
        };
        // The prism is the floor, and the floor `deep` along the way of the end.
        let along = outward(face).map_or(0.0, |(_, n)| n.dot(m));
        let far = under.along(m, &mut paying(budget, cx))?;
        let far = far.map_or(f64::INFINITY, |x| x.hi) + (-deep * along).max(0.0);
        if far <= q.to_vec().dot(m) + by + TIE {
            continue;
        }
        let Some(sweep) = into(filled, pick, -by, budget, cx)? else {
            return Ok(Err(NoPrism));
        };
        solid = joined(&solid, &sweep, BooleanOp::Subtract, budget, cx)?.body;
        if solid.faces().next().is_none() {
            return Ok(Ok(None));
        }
    }
    Ok(Ok(Some(Post {
        floor,
        bevel: of.face,
        end: of.end,
        solid,
        inside,
    })))
}

/// A prism that is not made: the move is refused by name.
struct NoPrism;

/// Whether the prism `deep` under the flat `floor` of `body` is shown to be all material: no face of the body comes
/// into its inside, each kept out along the floor's normal or one of its two directions by certified ranges, with
/// nothing allowed for. Only the walls at the floor's own edges share its boundary: there rounding is allowed
/// for ([`TIE`]), and a flat one is out where the whole prism is on one side of its plane. In doubt it is not
/// shown, and the common part with the body is taken.
fn clear(
    body: &Brep,
    floor: Face<'_>,
    deep: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let (Some((_, n)), Surface::Plane(plane)) = (outward(floor), floor.surface()) else {
        return Ok(false);
    };
    let under = Ranged::new(floor, &mut paying(budget, cx))?;
    let beside: BTreeSet<FaceId> = across(floor, budget, cx)?.into_iter().collect();
    let mut spans = Vec::new();
    for (d, down) in [
        (n, deep),
        (plane.frame().x().as_vec(), 0.0),
        (plane.frame().y().as_vec(), 0.0),
    ] {
        let Some(on) = under.along(d, &mut paying(budget, cx))? else {
            return Ok(false);
        };
        spans.push((d, on.lo - down, on.hi));
    }
    for face in body.faces() {
        pay(1, budget, cx)?;
        if face.id() == floor.id() {
            continue;
        }
        let shares = beside.contains(&face.id());
        if shares
            && let Some((p, m)) = outward(face)
            && let Some(on) = under.along(m, &mut paying(budget, cx))?
        {
            // The prism goes from the floor down against its normal.
            let (level, down) = (p.to_vec().dot(m), -deep * n.dot(m));
            let (lo, hi) = (on.lo + down.min(0.0), on.hi + down.max(0.0));
            if hi <= level + TIE || lo >= level - TIE {
                continue;
            }
        }
        // What the ranges round by, where the two touch by right.
        let tie = if shares { TIE } else { 0.0 };
        let read = Ranged::new(face, &mut paying(budget, cx))?;
        let mut out = false;
        for &(d, lo, hi) in &spans {
            let on = read.along(d, &mut paying(budget, cx))?;
            out = on.is_some_and(|x| x.hi <= lo + tie || x.lo >= hi - tie);
            if out {
                break;
            }
        }
        if !out {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `body` with the corners filled that the bevels take off beside the flat faces of `asks` in which one
/// of these, moved in by its distance (mm, less than nothing), passes the roof of a notch (module
/// docs). [`Notched::Filled`] where there is one. The move is then made on [`Unbevelled::body`], where every
/// id of `asks` stands, [`Unbevelled::first`] before the others, and [`Unbevelled::bevelled`] cuts the
/// bevels again.
///
/// `solid` says that this move takes no end past the floor of an opening inside it: then a notch that the filled
/// corner would make one is deleted instead. `sure` is asked once a notched bevel is found, before
/// anything is made: whether each face goes as `asks` has it all over, where the caller has read that at one
/// place alone. What the reading cost is in the scratch's sum, whatever it found: it is the move's to report.
///
/// # Errors
///
/// [`MoveRefusal::PassesEnd`] with the end and the bevel where the corner is not filled, or the floor of a
/// notch it closes in has no post. The stop, the budget spent, and the Boolean's.
pub fn without_notched_bevels(
    body: &Brep,
    asks: &[(FaceId, f64)],
    solid: bool,
    sure: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<bool, LocalError>,
    cx: &mut Cx<'_>,
) -> Result<Notched, LocalError> {
    let mut budget = cx.budget();
    let zone = body.resolution().zone().mm();
    let (corners, bevels): (Vec<Bevel>, Vec<Bevel>) = notched(body, asks, solid, &mut budget, cx)?
        .into_iter()
        .partition(|b| b.corner);
    if !bevels.is_empty() && !sure(&mut budget, cx)? {
        return Ok(Notched::No);
    }
    let (mut first, mut by) = (BTreeSet::new(), BTreeMap::new());
    if let Some((_, out)) = bevels.first().and_then(|b| outward(body.face(b.end)?)) {
        for &(f, d) in asks {
            pay(1, &mut budget, cx)?;
            by.insert(f, d);
            let level = match body.face(f).and_then(|x| Some((x, outward(x)?.1))) {
                Some((face, n)) if n.dot(out) > 0.0 => {
                    square_to(face, n, out, zone, &mut budget, cx)?
                }
                _ => false,
            };
            if !level {
                first.insert(f);
            }
        }
    }
    let mut made: Option<Done<NoItems>> = None;
    let mut floors = BTreeSet::new();
    for b in &bevels {
        let passes = || -> LocalError {
            MoveRefusal::PassesEnd {
                faces: vec![b.end, b.face],
            }
            .into()
        };
        // A notch, or a post, as high as the resolution would stay, and can't be made (row PF10945).
        if b.taken.is_some_and(|t| t.layer) {
            return Err(passes());
        }
        let on = made.as_ref().map_or(body, |d| &d.body);
        let apart = !b.walls.is_empty();
        let step = if apart || leans(body, b, &mut budget, cx)? {
            pay(b.walls.len(), &mut budget, cx)?;
            let gone: Vec<FaceId> = if apart {
                // A notch through two bevels went with the first.
                let walls = b.walls.iter().copied();
                walls.filter(|&f| on.face(f).is_some()).collect()
            } else {
                vec![b.face]
            };
            if gone.is_empty() {
                continue;
            }
            let made = cx.metered(&mut budget, |cx| {
                crate::delete::delete_picks_alone(on, &gone, cx)
            });
            match made {
                Ok(done) => {
                    // A wall that leans may run on into the material: what it takes there is not the end's.
                    let lost = joined(on, &done.body, BooleanOp::Subtract, &mut budget, cx)?;
                    if lost.body.faces().next().is_some() {
                        return Err(passes());
                    }
                    done.kind()
                }
                // It says that the neighbours do not close. Any other failure is its own.
                Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => {
                    return Err(passes());
                }
                Err(e) => return Err(e),
            }
        } else {
            let corner = corner(body, b, &mut budget, cx)?;
            let corner = corner.ok_or_else(passes)?;
            let mut step = joined(on, &corner, BooleanOp::Union, &mut budget, cx)?;
            operand_as(&mut step.changes, |_, _| Vec::new());
            step
        };
        let went = &step.changes.faces;
        for &f in &went.removed {
            pay(1, &mut budget, cx)?;
            if by.contains_key(&f) {
                return Err(passes());
            }
        }
        for m in &went.merged {
            pay(1 + m.absorbed.len(), &mut budget, cx)?;
            if m.absorbed.iter().any(|f| by.contains_key(f)) {
                return Err(passes());
            }
        }
        made = Some(match made.take() {
            Some(before) => before.then(step),
            None => step,
        });
    }
    let Some(done) = made else {
        return Ok(if corners.is_empty() {
            Notched::No
        } else {
            Notched::Corner
        });
    };
    // Between leaning walls the filled corner can leave a strip that is a notched bevel again.
    if let Some(left) = notched(&done.body, asks, false, &mut budget, cx)?.first() {
        pay(bevels.len(), &mut budget, cx)?;
        let faces = bevels.iter().filter(|b| b.end == left.end);
        let faces = faces.flat_map(|b| [b.end, b.face]).collect();
        return Err(MoveRefusal::PassesEnd { faces }.into());
    }
    let mut posts = Vec::new();
    for b in &bevels {
        let passes = || MoveRefusal::PassesEnd {
            faces: vec![b.end, b.face],
        };
        pay(1, &mut budget, cx)?;
        let depth = by.get(&b.end).map_or(0.0, |d| -d);
        let closed = if b.taken.is_some() {
            // The other pick sweeps all that would stand there.
            Some(BTreeMap::new())
        } else if b.walls.is_empty() {
            closed_in(body, &done.body, b, depth, &mut budget, cx)?
        } else {
            deleted_floors(body, b, depth, &mut budget, cx)?
        };
        for (f, deep) in closed.ok_or_else(passes)? {
            pay(1, &mut budget, cx)?;
            if floors.insert(f) {
                let made = post(body, &done.body, b, (f, deep), asks, &mut budget, cx)?;
                posts.extend(made.map_err(|NoPrism| passes())?);
            }
        }
    }
    pay(asks.len(), &mut budget, cx)?;
    Ok(Notched::Filled(Box::new(Unbevelled {
        done,
        bevels,
        first,
        asks: asks.iter().map(|&(f, by)| (f, Goes::Out(by))).collect(),
        posts,
    })))
}

/// The bevel `b` with nothing of it left: the end met the face behind it at its far edge.
fn used_up(
    body: &Brep,
    b: &Bevel,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Closure>, LocalError> {
    let end = body.face(b.end).and_then(outward);
    let (Some(bevel), Some((at, out))) = (body.face(b.face), end) else {
        return Ok(None);
    };
    let mut far: Option<(f64, FaceId, Point3)> = None;
    for u in bevel.uses() {
        pay(1, budget, cx)?;
        let p = u.start().point().midpoint(u.end().point());
        let deep = (at - p).dot(out);
        let next = u.edge().fins().map(|x| x.face).find(|&f| f != b.face);
        if let Some(next) = next
            && far.is_none_or(|f| deep > f.0)
        {
            far = Some((deep, next, p));
        }
    }
    let Some((_, next, p)) = far else {
        return Ok(None);
    };
    let used = UsedUp {
        face: b.face,
        at: [p.x, p.y, p.z].map(Mm::new),
        met: vec![b.end, next],
        asked: None,
    };
    Ok(Some(Closure {
        faces: vec![used],
        after: Some(Mm::new(b.back)),
    }))
}

/// Whether `made` lies wholly behind the far edge of every one of `bevels`, by certified ranges: nothing of it is
/// in a filled corner, and there is no bevel to cut again. The cut would only join
/// points at the far edge to an end that stands a resolution past it.
fn behind(
    bevels: &[Bevel],
    body: &Brep,
    made: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    for b in bevels {
        pay(1, budget, cx)?;
        let Some((at, out)) = body.face(b.end).and_then(outward) else {
            return Ok(false);
        };
        // Or behind the plane another pick came in to: the bevel and its notches are all beyond that.
        let (plane, depth) = match b.taken {
            Some(t) => (t.plane, -t.by),
            None => ((at, out), b.back),
        };
        // Told from the plane itself, so that where the body stands counts for its stored digits alone.
        for f in made.faces() {
            let near = nearest(f, plane, budget, cx)?;
            if near.low < depth - TIE.max(near.e) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// What of the body before `changes` the entity `x` after them is: itself, or what it was made of.
fn before(body: &Brep, changes: &Changes, x: Entity) -> Vec<Origin> {
    let of = |made: Option<&Origins>, stood: bool, own: Origin| match made {
        Some(of) => of
            .iter()
            .copied()
            .filter(|o| matches!(o, Origin::Face(_) | Origin::Edge(_) | Origin::Vertex(_)))
            .collect(),
        None if stood => vec![own],
        None => Vec::new(),
    };
    match x {
        Entity::Face(f) => of(
            origins(&changes.faces.created, f),
            body.face(f).is_some(),
            Origin::Face(f),
        ),
        Entity::Edge(e) => of(
            origins(&changes.edges.created, e),
            body.edge(e).is_some(),
            Origin::Edge(e),
        ),
        Entity::Vertex(v) => of(
            origins(&changes.vertices.created, v),
            body.vertex(v).is_some(),
            Origin::Vertex(v),
        ),
        _ => Vec::new(),
    }
}

/// Names the floor `floor` of `body` as what the faces new in `made` on its plane are: a post put back
/// has it on top.
fn floor_again(
    body: &Brep,
    floor: FaceId,
    made: &Brep,
    changes: &mut Changes,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    let Some((p, n)) = body.face(floor).and_then(outward) else {
        return Ok(());
    };
    let zone = body.resolution().zone().mm();
    for (f, of) in &mut changes.faces.created {
        pay(1, budget, cx)?;
        let on = made.face(*f).and_then(outward);
        if of.as_slice() == [Origin::Free]
            && on.is_some_and(|(q, m)| m.dot(n) > 1.0 - LEAN && (q - p).dot(n).abs() <= zone)
        {
            *of = Origins::new(vec![Origin::Face(floor)]);
        }
    }
    Ok(())
}

/// Names the edges of `body` that new edges of `made` are: one between two faces is what was between
/// the faces they were, over the same stretch, moved along with them. Read on the edges of what
/// is left of the faces `of`.
fn edges_again(
    body: &Brep,
    of: &BTreeSet<FaceId>,
    made: &Brep,
    changes: &mut Changes,
    went: &KeptIndex<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    let faces = |changes: &Changes, f: FaceId| -> Vec<FaceId> {
        let of = before(body, changes, Entity::Face(f));
        of.into_iter()
            .filter_map(|o| match o {
                Origin::Face(f) => Some(f),
                _ => None,
            })
            .collect()
    };
    let mut named: BTreeMap<EdgeId, Vec<Origin>> = BTreeMap::new();
    for &f in of {
        pay(1, budget, cx)?;
        let Some(was) = body.face(f) else { continue };
        for g in went.of(f) {
            pay(1, budget, cx)?;
            let Some(g) = made.face(g) else { continue };
            for e in g.uses().map(Use::edge) {
                pay(1, budget, cx)?;
                let next = e.fins().map(|x| x.face).find(|&h| h != g.id());
                let next = next.map_or_else(Vec::new, |h| faces(changes, h));
                let mut on = Vec::new();
                for w in was.uses().map(Use::edge) {
                    pay(1, budget, cx)?;
                    if w.fins().any(|x| next.contains(&x.face)) && same_stretch(e, w) {
                        on.push(Origin::Edge(w.id()));
                    }
                }
                named.entry(e.id()).or_default().extend(on);
            }
        }
    }
    for (e, of) in &mut changes.edges.created {
        pay(1, budget, cx)?;
        if let Some(on) = named.get(e)
            && !of.iter().any(|o| matches!(o, Origin::Edge(_)))
        {
            *of = Origins::new(of.iter().copied().chain(on.iter().copied()).collect());
        }
    }
    Ok(())
}

/// Whether two straight edges go one way, and over a common stretch of it.
fn same_stretch(a: Edge<'_>, b: Edge<'_>) -> bool {
    let [p, q, r, s] = [a.start(), a.end(), b.start(), b.end()].map(scx_brep::Vertex::point);
    let (way, long) = (q - p, (q - p).length());
    let other = s - r;
    if !(is_line(a) && is_line(b)) || way.cross(other).length() > LEAN * long * other.length() {
        return false;
    }
    let at = |x: Point3| (x - p).dot(way) / long;
    at(r).min(at(s)) < long && at(r).max(at(s)) > 0.0
}

/// Where the entity `x` came from, where it was `created`: the list stands in the order of its ids.
fn origins<I: Ord + Copy>(created: &[(I, Origins)], x: I) -> Option<&Origins> {
    let at = created.binary_search_by_key(&x, |c| c.0).ok()?;
    created.get(at).map(|c| &c.1)
}

impl Unbevelled {
    /// The body to move the faces of.
    #[must_use]
    pub const fn body(&self) -> &Brep {
        &self.done.body
    }

    /// The picks to move before the others, on their own: those that look another way than the notched
    /// end. So a side takes its share of the filled body as it does of any block, the end then goes in
    /// on what that makes, and the order of the picks says nothing.
    #[must_use]
    pub const fn first(&self) -> &BTreeSet<FaceId> {
        &self.first
    }

    /// `moved`, the move made on [`Self::body`], with the bevels of `body` cut again where the result
    /// comes up to them: the edit of `body`.
    ///
    /// # Errors
    ///
    /// The Boolean's, and [`MoveRefusal::PassesEnd`] for an end past a second stop on [`Self::body`].
    pub fn bevelled<K>(
        self,
        body: &Brep,
        moved: Done<K>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, LocalError> {
        let mut budget = cx.budget();
        let on = &self.done.body;
        let moved = crate::runs_on::no_second_stop(moved, on, &self.asks, &mut budget, cx)?;
        let mut whole = self.done.kind::<K>().then(moved);
        let stood = solids(&whole.body, &mut budget, cx)?;
        for post in &self.posts {
            let mut step = joined(&whole.body, &post.solid, BooleanOp::Union, &mut budget, cx)?;
            operand_as(&mut step.changes, |_, _| Vec::new());
            whole = whole.then(step.kind());
            floor_again(
                body,
                post.floor,
                &whole.body,
                &mut whole.changes,
                &mut budget,
                cx,
            )?;
        }
        // The faces whose edges the steps made anew.
        let of: BTreeSet<FaceId> = self
            .bevels
            .iter()
            .flat_map(|b| [b.end, b.face])
            .chain(self.posts.iter().map(|p| p.floor))
            .collect();
        // A notch that was deleted is cut again, however deep the end goes, but where another pick took it.
        let whole = if self
            .bevels
            .iter()
            .all(|b| b.walls.is_empty() || b.taken.is_some())
            && self.posts.iter().all(|p| p.inside)
            && behind(&self.bevels, body, &whole.body, &mut budget, cx)?
        {
            whole
        } else {
            let step = joined(body, &whole.body, BooleanOp::Intersect, &mut budget, cx)?;
            // What the Boolean takes from the moved body is the body's own face, edge or vertex there.
            let mut changes = step.changes;
            operand_as(&mut changes, |op, x| {
                if op == Operand::from_raw(1) {
                    before(body, &whole.changes, x)
                } else {
                    Vec::new()
                }
            });
            Done::new(step.body, changes, whole.report.then(step.report.kind()))
        };
        if let Some(post) = self.posts.first()
            && solids(&whole.body, &mut budget, cx)? > stood
        {
            // What the body has under a floor does not come down to the end: a piece would hang free.
            let faces = vec![post.end, post.bevel];
            return Err(MoveRefusal::PassesEnd { faces }.into());
        }
        // The pick that took a notch away is where it was asked to go, and no resolution short of it.
        for b in &self.bevels {
            if let Some(t) = b.taken
                && stands_over(&whole.body, t, &mut budget, cx)?
            {
                let faces = vec![b.end, b.face];
                return Err(MoveRefusal::PassesEnd { faces }.into());
            }
        }
        let mut whole = whole;
        let went = whole
            .changes
            .faces
            .kept_index(|n| pay(n, &mut budget, cx))?;
        edges_again(
            body,
            &of,
            &whole.body,
            &mut whole.changes,
            &went,
            &mut budget,
            cx,
        )?;
        for b in &self.bevels {
            pay(1, &mut budget, cx)?;
            if went.of(b.face).next().is_none() {
                whole
                    .report
                    .closed
                    .extend(used_up(body, b, &mut budget, cx)?);
            }
        }
        Ok(whole)
    }
}

/// How many solids `body` has.
fn solids(body: &Brep, budget: &mut Budget, cx: &mut Cx<'_>) -> Result<usize, LocalError> {
    let mut n = 0;
    for r in body.regions() {
        pay(1, budget, cx)?;
        n += usize::from(r.is_solid());
    }
    Ok(n)
}

#[cfg(test)]
mod tests;
