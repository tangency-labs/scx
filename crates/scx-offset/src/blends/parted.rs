// Written for solidcorex. Apache-2.0.
//! Rounds beside a face in pieces (issue 1402).
//!
//! A split parts a face that a round rolls on: three faces or more lie along the round's sides,
//! still on two surfaces. The pieces of one surface are one support ([`supports`]), so the split
//! changes nothing about the round.
//!
//! **What is made.** Such a round stays on the body. Taken off, as other rounds are, it would take the
//! split with it: the heal joins the pieces, or cannot tell which of them closes the gap. Its face
//! goes on the round of its new radius, tangent to both supports where they come to rest
//! ([`rolled`]), every piece of a moved support goes with it, and the edges are met again there
//! ([`put`]). Each face, and each piece of the split, keeps its id.
//!
//! **Which rounds.** One alone between two flat supports, or a torus between flat, cylindrical and
//! conical ones: the section of each support is a line there, so the new centre is where two lines
//! cross. Any other is refused, [`BlendWhy::Supports`]. So are a support in pieces on nets, which are
//! no one record, and faces at one height that no edge joins: the faces beside a slot are two
//! supports, not one.
//!
//! **Two rounds in an S.** A round that runs smoothly into the next one, with no wall between them, has no
//! edge to go back to either, and stays the same way: where it comes to rest is read in the section of
//! both ([`in_an_s`], [`scx_local::s_joint`]), and a wall may open between them.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, Entity, Face, FaceId};
use scx_local::{LocalError, Meter, NoRoll, Offsetting, Opening, Rolled, SJoint};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Surface, Torus, same_surface};

use super::{
    BlendWhy, Offset, OffsetError, PIN_TANGENCY_DEG, Route, feet, nets, normal_at, onward,
    rail_middle, unsupported,
};
use crate::faces::offset_surfaces;
use crate::join::{counted, settled};
use crate::margin::outward_sign;
use crate::thin::outward_plane;

/// A round that stays on the body: its face, a piece of each support, and its radius before and
/// after.
#[derive(Debug, Clone, Copy)]
pub(super) struct Stays {
    pub(super) face: FaceId,
    pub(super) on: [FaceId; 2],
    pub(super) from: Length,
    pub(super) to: Length,
}

/// The body with its rounds in place, and the asks left.
pub(super) type Put = (Done<Offset>, Vec<(FaceId, Length)>);

/// How far `f` is asked to move, 0 where it is not.
pub(super) fn by(asked: &BTreeMap<FaceId, Length>, f: FaceId) -> f64 {
    asked.get(&f).map_or(0.0, |d| d.mm())
}

/// The resolution within which the pieces of a face lie on one surface ([`apart`]): an eighth
/// of the body's, 1.25e-6 mm by default. The records may differ in their last digits.
///
/// An edge that comes to rest on one piece is written on the others too, which an exact pcurve
/// takes within half the zone ([`Resolution::approx`]). This is a quarter of that, for the whole
/// distance between two pieces, whatever it is made of. Farther apart they are no one support.
fn alike(body: &Brep) -> Option<Resolution> {
    Resolution::new(Length::from_mm(body.resolution().approx().mm() / 4.0))
}

/// A face and its box, which is read once: at a step for each of its edges and of its net's poles, as it
/// holds them all.
type Boxed<'b> = (Face<'b>, Option<Extent3d>);

/// [`Boxed`], paid for before it is read.
fn boxed<'b>(
    face: Face<'b>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Boxed<'b>, OffsetError> {
    for _ in face.uses() {
        step(balance, cx)?;
    }
    poles(face.surface(), balance, cx)?;
    Ok((face, face.bounding_box()))
}

/// A step of work, noted.
fn step(balance: &mut Budget, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    feet::pay((balance, cx.stop))?;
    cx.scratch.note_charged(1);
    Ok(())
}

/// Pays for a walk over the poles of `s`, where it has a net.
fn poles(s: &Surface, balance: &mut Budget, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    let Some(net) = s.net() else {
        return Ok(());
    };
    let work = onward::poles(net);
    cx.scratch.note_charged(work);
    balance.charge(work).map_err(|_| OffsetError::Exhausted)
}

/// Pays for a search among the edges of `f`, as [`rail_middle`]'s for a rail.
pub(super) fn scan(
    body: &Brep,
    f: FaceId,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    for _ in body.face(f).into_iter().flat_map(Face::uses) {
        step(balance, cx)?;
    }
    Ok(())
}

/// The corners of a box.
fn corners(over: &Extent3d) -> [Point3; 8] {
    let (lo, hi) = (over.min(), over.max());
    core::array::from_fn(|k| {
        let of = |bit: usize, lo: f64, hi: f64| if k & bit == 0 { lo } else { hi };
        Point3::new(of(1, lo.x, hi.x), of(2, lo.y, hi.y), of(4, lo.z, hi.z))
    })
}

/// The way a cone opens along its axis.
fn opens(c: &Cone) -> Vec3 {
    c.frame().z().as_vec() * (c.sense().sign() * c.slope().signum())
}

/// The most two surfaces lie apart in the box `over`, in mm; infinite where that is not told.
///
/// It is read from the surfaces and not from their frames, of which each has many: planes at the corners
/// of the box, where the difference of two heights is greatest; cylinders by their radii and their axes'
/// distance at both ends of the box; cones by their apexes and by what their axes' and their openings'
/// angles come to at the far end of it. Every part counts in one sum. Any other pair is one surface or
/// is not ([`same_surface`]).
fn apart(a: &Surface, b: &Surface, over: &Extent3d, res: Resolution) -> f64 {
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let (f, g) = (p.frame(), q.frame());
            let (n, m) = (f.z().as_vec(), g.z().as_vec());
            let m = if n.dot(m) < 0.0 { -m } else { m };
            corners(over)
                .map(|c| ((c - f.origin()).dot(n) - (c - g.origin()).dot(m)).abs())
                .into_iter()
                .fold(0.0, f64::max)
        }
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            let off = |p: &Cylinder, q: &Cylinder| {
                let (o, z) = (p.frame().origin(), p.frame().z().as_vec());
                let (at, along) = (q.frame().origin(), q.frame().z().as_vec());
                let ends = corners(over).map(|c| (c - o).dot(z));
                let lo = ends.into_iter().fold(f64::INFINITY, f64::min);
                let hi = ends.into_iter().fold(f64::NEG_INFINITY, f64::max);
                [lo, hi]
                    .map(|t| (o + z * t - at).cross(along).length())
                    .into_iter()
                    .fold(0.0, f64::max)
            };
            (p.radius().mm() - q.radius().mm()).abs() + off(p, q).max(off(q, p))
        }
        (Surface::Cone(p), Surface::Cone(q)) => {
            let (d, e) = (opens(p), opens(q));
            if d.dot(e) <= 0.0 {
                return f64::INFINITY;
            }
            let (o, at) = (p.pole().point, q.pole().point);
            let far = over
                .max_distance_to_point(o)
                .max(over.max_distance_to_point(at));
            let opening = (p.half_angle().abs() - q.half_angle().abs()).abs();
            (o - at).length() + far * (d.cross(e).length() + opening)
        }
        _ if same_surface(a, b, over, res) && same_surface(b, a, over, res) => 0.0,
        _ => f64::INFINITY,
    }
}

/// Whether two records lie within `res` of each other over each of the boxes `over`.
fn one_surface(
    (a, b): (&Surface, &Surface),
    over: impl IntoIterator<Item = Option<Extent3d>>,
    res: Resolution,
) -> bool {
    over.into_iter()
        .all(|x| x.is_some_and(|x| apart(a, b, &x, res) <= res.zone().mm()))
}

/// A piece, its [`heights`], and by what it is put in order where they agree: its record's [`key`] and
/// the ends of its box.
type Ranked<'b> = (Face<'b>, [f64; 8], Option<[f64; 12]>, [Point3; 2]);

/// The pieces of one support, each with its box.
struct Pieces<'b> {
    faces: BTreeMap<FaceId, Boxed<'b>>,
}

impl Pieces<'_> {
    /// The one of `along` that the round is made on, from where the pieces lie and not from their ids.
    ///
    /// The [`heights`] at the corners of the box about all the pieces are gone through in turn: at each
    /// stay the pieces no lower than the greatest of those left by more than a thousandth of what one
    /// surface may differ by, the rounding of a record in another frame. So the winner is not found by
    /// pairs, which can beat each other in a ring. Those left lie as good as together, and the greatest
    /// is taken by [`key`]. Pieces with no such key stand behind those with one; `None` where none has
    /// one and they lie on more than one record. Pieces of one record in one box are told apart by id.
    fn stands(
        &self,
        body: &Brep,
        along: &BTreeSet<FaceId>,
        balance: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<FaceId>, OffsetError> {
        let over = self
            .faces
            .values()
            .filter_map(|x| x.1)
            .reduce(Extent3d::union);
        let same = alike(body).map_or(0.0, |r| r.zone().mm() / 1e3);
        let mut left: Vec<Ranked<'_>> = Vec::new();
        for &(face, own) in along.iter().filter_map(|f| self.faces.get(f)) {
            step(balance, cx)?;
            let high = over.map_or([0.0; 8], |over| heights(face, &over));
            let own = own.map_or([Point3::ORIGIN; 2], |b| [b.min(), b.max()]);
            left.push((face, high, key(face.surface()), own));
        }
        if left.iter().any(|x| x.2.is_some()) {
            left.retain(|x| x.2.is_some());
        } else if let Some((first, ..)) = left.first() {
            for (face, ..) in &left {
                poles(face.surface(), balance, cx)?;
                if face.surface() != first.surface() {
                    return Ok(None);
                }
            }
        }
        for k in 0..8 {
            let at = |h: &[f64; 8]| h.get(k).copied().unwrap_or(0.0);
            let most = left.iter().map(|x| at(&x.1)).fold(f64::MIN, f64::max);
            left.retain(|x| at(&x.1) >= most - same);
        }
        let ranked = left.iter().map(|(face, high, record, own)| {
            let mut by = high.to_vec();
            by.extend(record.iter().flatten());
            by.extend(own.iter().flat_map(|p| [p.x, p.y, p.z]));
            (face.id(), by)
        });
        let one = ranked.max_by(|(_, a), (_, b)| {
            let by = a.iter().zip(b).map(|(a, b)| a.total_cmp(b));
            by.fold(Ordering::Equal, Ordering::then)
        });
        Ok(one.map(|(f, _)| f))
    }
}

/// The numbers of a plane's, a cylinder's or a cone's record, by which two of them are put in order; `None`
/// for another surface.
fn key(s: &Surface) -> Option<[f64; 12]> {
    let (f, size) = match s {
        Surface::Plane(p) => (p.frame(), [0.0; 3]),
        Surface::Cylinder(c) => (c.frame(), [c.radius().mm(), 0.0, c.sense().sign()]),
        Surface::Cone(c) => (
            c.frame(),
            [c.radius().mm(), c.half_angle(), c.sense().sign()],
        ),
        _ => return None,
    };
    let (o, z, x) = (f.origin(), f.z().as_vec(), f.x().as_vec());
    let [a, b, c] = size;
    Some([o.x, o.y, o.z, z.x, z.y, z.z, x.x, x.y, x.z, a, b, c])
}

/// A number for each corner of `over` by which faces on nearly one surface are told apart: how far a flat
/// face lies over the corner, out of the material; how far the corner lies within a cylinder or a cone,
/// whichever side its material is on. The sense of a round record goes with its parameters and says
/// nothing here.
fn heights(face: Face<'_>, over: &Extent3d) -> [f64; 8] {
    let round = |frame: &Frame, c: Point3| {
        let (from, z) = (c - frame.origin(), frame.z().as_vec());
        let up = from.dot(z);
        ((from - z * up).length(), up)
    };
    corners(over).map(|c| match face.surface() {
        Surface::Plane(p) => {
            -outward_sign(face) * (c - p.frame().origin()).dot(p.frame().z().as_vec())
        }
        Surface::Cylinder(y) => y.radius().mm() - round(y.frame(), c).0,
        Surface::Cone(k) => {
            let (far, up) = round(k.frame(), c);
            let wall = k.radius().mm() + up * k.slope_along_z();
            (wall - far) * fmath::cos(k.half_angle())
        }
        _ => 0.0,
    })
}

/// The pieces of the face `f`, itself among them: the faces joined to it by edges of two faces, one
/// after the other, each within [`alike`] of the last over the boxes of both, and moved by `asked` as `f`
/// is. `None` where two of them are farther apart than that over the box of either, as where each piece
/// lies a little higher than the last.
///
/// Every pair is asked, so the answer depends neither on the piece asked from, nor on the ids, nor on the
/// frames the records are written in ([`apart`]).
///
/// **Cost.** A step for each use of the pieces' edges and of their neighbours', and the poles of their
/// nets. A neighbour on another surface is read once and compared once with each piece, however many edges
/// they share. The pieces of a split lie on one record, and are compared with that alone; pieces on
/// records of their own, each with each.
fn pieces<'b>(
    body: &'b Brep,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Pieces<'b>>, OffsetError> {
    let (Some(first), Some(res)) = (body.face(f), alike(body)) else {
        return Ok(None);
    };
    let first = boxed(first, balance, cx)?;
    let mut read: BTreeMap<FaceId, Boxed<'b>> = BTreeMap::from([(f, first)]);
    let mut faces = BTreeMap::from([(f, first)]);
    let mut todo = vec![first];
    while let Some(piece) = todo.pop() {
        let mut compared: BTreeSet<FaceId> = BTreeSet::new();
        for u in piece.0.uses() {
            step(balance, cx)?;
            let mut fins = u.edge().fins().map(|n| n.face);
            let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            let other = if a == piece.0.id() { b } else { a };
            if faces.contains_key(&other)
                || by(asked, other) != by(asked, f)
                || !compared.insert(other)
            {
                continue;
            }
            let next = if let Some(&known) = read.get(&other) {
                known
            } else {
                let Some(face) = body.face(other) else {
                    continue;
                };
                let new = boxed(face, balance, cx)?;
                read.insert(other, new);
                new
            };
            let of = (next.0.surface(), piece.0.surface());
            poles(of.0, balance, cx)?;
            if of.0 == of.1 || one_surface(of, [next.1, piece.1], res) {
                faces.insert(other, next);
                todo.push(next);
            }
        }
    }
    // the records they lie on, each with the boxes of its pieces
    let mut records: Vec<(&Surface, Vec<Option<Extent3d>>)> = Vec::new();
    for (face, over) in faces.values() {
        let mut on = None;
        for (k, (s, _)) in records.iter().enumerate() {
            step(balance, cx)?;
            poles(s, balance, cx)?;
            if *s == face.surface() {
                on = Some(k);
                break;
            }
        }
        match on.and_then(|k| records.get_mut(k)) {
            Some((_, boxes)) => boxes.push(*over),
            None => records.push((face.surface(), vec![*over])),
        }
    }
    for (k, (a, over)) in records.iter().enumerate() {
        for (b, under) in records.iter().skip(k + 1) {
            for x in over.iter().chain(under) {
                step(balance, cx)?;
                if !one_surface((a, b), [*x], res) {
                    return Ok(None);
                }
            }
        }
    }
    Ok(Some(Pieces { faces }))
}

/// The two supports of a round from the faces `along` its sides, one piece of each; `None` where they
/// are not the pieces of two.
pub(super) fn supports(
    body: &Brep,
    along: &BTreeSet<FaceId>,
    asked: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Option<[FaceId; 2]>, OffsetError> {
    let mut balance = cx.budget();
    let mut left = along.clone();
    let mut on: Vec<FaceId> = Vec::new();
    while let Some(&f) = left.first() {
        if on.len() == 2 {
            return Ok(None);
        }
        let Some(all) = pieces(body, f, asked, &mut balance, cx)? else {
            return Ok(None);
        };
        left.retain(|g| !all.faces.contains_key(g));
        let Some(one) = all.stands(body, along, &mut balance, cx)? else {
            return Ok(None);
        };
        on.push(one);
    }
    Ok(on.try_into().ok())
}

/// The surface of the round `s` where it comes to rest, its supports moved as `asked` says.
///
/// Its centre stands under a support by its radius on a convex edge, over it by as much in a concave
/// one. It moves by the one step that puts it at the new radius from both supports where they come to
/// rest.
///
/// # Errors
///
/// [`BlendWhy::Supports`] for a support whose section is no line, or two that do not meet at an angle;
/// [`BlendWhy::NoSection`] where a normal is not read; [`BlendWhy::Size`] where there is no such round.
fn rolled(
    body: &Brep,
    s: &Stays,
    asked: &BTreeMap<FaceId, Length>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Surface, OffsetError> {
    let bad = |why| unsupported(s.face, why);
    let face = body.face(s.face).ok_or_else(|| bad(BlendWhy::Supports))?;
    scan(body, s.face, balance, cx)?;
    let side = nets::away_from_centre(body, s.face, s.on[0], cx)?;
    // how far the centre is to rise over the support `on`, from where it stands `high` over it now
    let rise = |on: FaceId, high: f64| by(asked, on) - side * s.to.mm() - high;
    let flat = |on: FaceId| body.face(on).and_then(outward_plane);
    if let Surface::Torus(t) = face.surface() {
        let (o, axis) = (t.frame().origin(), t.frame().z().as_vec());
        // each support's normal out from the axis and along it, and the rise over it
        let mut lines = [([0.0; 2], 0.0); 2];
        for (line, &on) in lines.iter_mut().zip(&s.on) {
            *line = if let Some((p, n)) = flat(on) {
                ([0.0, n.dot(axis)], rise(on, (o - p).dot(n)))
            } else {
                let lined = body.face(on).is_some_and(|x| {
                    matches!(x.surface(), Surface::Cylinder(_) | Surface::Cone(_))
                });
                if !lined {
                    return Err(bad(BlendWhy::Supports));
                }
                scan(body, s.face, balance, cx)?;
                let (at, _) = rail_middle(body, s.face, on, cx)?;
                let n = normal_at(face, at).ok_or_else(|| bad(BlendWhy::NoSection))?;
                let n = n * outward_sign(face);
                let out = t.point(at) - o;
                let out = out - axis * out.dot(axis);
                (
                    [n.dot(out) / out.length(), n.dot(axis)],
                    rise(on, -side * s.from.mm()),
                )
            };
        }
        let [out, up] = crossing(lines).ok_or_else(|| bad(BlendWhy::Supports))?;
        let major = Length::from_mm(t.major().mm() + out);
        return Frame::new(o + axis * up, axis, t.frame().x().as_vec())
            .and_then(|f| Torus::new(f, major, s.to, t.sense()).ok())
            .map(Surface::Torus)
            .ok_or_else(|| bad(BlendWhy::Size));
    }
    let [Some((p1, n1)), Some((p2, n2))] = s.on.map(flat) else {
        return Err(bad(BlendWhy::Supports));
    };
    let along = n1.cross(n2);
    let (o, z, x, sense) = if let Surface::Cylinder(c) = face.surface() {
        let f = c.frame();
        (f.origin(), f.z().as_vec(), f.x().as_vec(), c.sense())
    } else {
        // a net: its axis at the middle of a rail, and its natural normal kept
        scan(body, s.face, balance, cx)?;
        let (at, _) = rail_middle(body, s.face, s.on[0], cx)?;
        let sense = if side * outward_sign(face) > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let o = face.surface().point(at) - n1 * (side * s.from.mm());
        (o, along, n1, sense)
    };
    let across = along.cross(n1) * (1.0 / along.length());
    let lines = [
        ([1.0, 0.0], rise(s.on[0], (o - p1).dot(n1))),
        (
            [n1.dot(n2), across.dot(n2)],
            rise(s.on[1], (o - p2).dot(n2)),
        ),
    ];
    let [out, up] = crossing(lines).ok_or_else(|| bad(BlendWhy::Supports))?;
    Frame::new(o + n1 * out + across * up, z, x)
        .and_then(|f| Cylinder::new(f, s.to, sense).ok())
        .map(Surface::Cylinder)
        .ok_or_else(|| bad(BlendWhy::Size))
}

/// The S that the round `f` on the supports `on` makes with one of them, with the other, its flat;
/// `None` where neither is a round it runs into ([`scx_local::s_joint`]).
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(super) fn s_of(
    body: &Brep,
    f: FaceId,
    on: [FaceId; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(SJoint, FaceId)>, OffsetError> {
    let before = budget.used();
    let mut found = Ok(None);
    for (far, flat) in [(on[0], on[1]), (on[1], on[0])] {
        found = scx_local::s_joint(body, f, far, &mut Meter::new(budget, cx.stop))
            .map(|s| s.map(|s| (s, flat)));
        if !matches!(found, Ok(None)) {
            break;
        }
    }
    // (a look that ended early is noted too)
    cx.scratch.note_charged(budget.used() - before);
    found.map_err(OffsetError::of_read)
}

/// `body` with its nets read as the planes and rounds they are ([`scx_boolean::with_rounds`]), where a net
/// beside one of the faces `asked`, or one of them itself, makes an S with the round it runs into: what is
/// made there is the same as on those. `None` where there is none, or geometry promotion is off.
///
/// perf: a step for each use of an asked face and of a net beside it; then the reading of the body.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]; those of the reading.
pub(crate) fn read_in_s(
    body: &Brep,
    asked: impl Iterator<Item = FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    if !cx.promotes() {
        return Ok(None);
    }
    // all of it noted, what the reading of the body charges too
    cx.counted(|cx| {
        let before = budget.used();
        let made = nets_in_s(body, asked, budget, cx);
        (made, budget.used() - before)
    })
}

/// [`read_in_s`], with geometry promotion on.
fn nets_in_s(
    body: &Brep,
    asked: impl Iterator<Item = FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let surface = |f: FaceId| body.face(f).map(Face::surface);
    let curved = |f: FaceId| {
        matches!(
            surface(f),
            Some(Surface::Cylinder(_) | Surface::Torus(_) | Surface::Nurbs(_))
        )
    };
    let net = |f| matches!(surface(f), Some(Surface::Nurbs(_)));
    // each round beside an asked face with a round beside it, one of the two a net; an asked round stands
    // in the asked face's place too
    let mut pairs: BTreeSet<[FaceId; 3]> = BTreeSet::new();
    let pay = |edge, budget: &mut Budget, cx: &mut Cx<'_>| {
        (0..scx_local::edge_look(edge)).try_for_each(|_| step(budget, cx))
    };
    for flat in asked {
        // one walk round each round, however many edges it shares with the flat
        let mut walked: BTreeSet<FaceId> = BTreeSet::new();
        if curved(flat) {
            for v in body.face(flat).into_iter().flat_map(Face::uses) {
                pay(v.edge(), budget, cx)?;
                for far in v.edge().fins().map(|n| n.face) {
                    if far != flat && curved(far) && (net(flat) || net(far)) {
                        pairs.insert([flat, flat, far]);
                    }
                }
            }
        }
        for u in body.face(flat).into_iter().flat_map(Face::uses) {
            pay(u.edge(), budget, cx)?;
            for r in u.edge().fins().map(|n| n.face) {
                if r == flat || !curved(r) || !walked.insert(r) {
                    continue;
                }
                for v in body.face(r).into_iter().flat_map(Face::uses) {
                    pay(v.edge(), budget, cx)?;
                    for far in v.edge().fins().map(|n| n.face) {
                        if far != r && far != flat && curved(far) && (net(r) || net(far)) {
                            pairs.insert([flat, r, far]);
                        }
                    }
                }
            }
        }
    }
    if pairs.is_empty() {
        return Ok(None);
    }
    let rounds: BTreeSet<FaceId> = pairs.iter().flat_map(|p| [p[1], p[2]]).collect();
    let proofs = cx.settings.proofs;
    let read =
        scx_boolean::with_rounds(body, &rounds, cx.doc, proofs, budget, cx.stop).map_err(|e| {
            match e {
                scx_boolean::BooleanError::Cancelled => OffsetError::Stopped,
                e => OffsetError::of_read(LocalError::Boolean(e)),
            }
        })?;
    let Some(read) = read else {
        return Ok(None);
    };
    for [flat, r, far] in pairs {
        if let Some((s, _)) = s_of(&read, r, [far, far], budget, cx)?
            && (flat == r || read.face(flat).is_some_and(|f| s.rests_on(f).is_some()))
        {
            return Ok(Some(read));
        }
    }
    Ok(None)
}

/// The round `s` where it comes to rest beside the round it runs into in an S, and the wall that opens
/// between them; `None` where it runs into none.
///
/// # Errors
///
/// [`BlendWhy::WhichHolds`]; [`BlendWhy::Size`] where the flats close up on the rounds; [`BlendWhy::PastEnd`]
/// where the joint would run off the far one; [`BlendWhy::InDoubt`] where rounding hides whether a wall opens; [`BlendWhy::Supports`] where the section is not read, or one of
/// the two rounds rests on something else beside the other along their joint; stopped or exhausted.
fn in_an_s(
    body: &Brep,
    s: &Stays,
    (stays, asked): (&BTreeMap<FaceId, [FaceId; 2]>, &BTreeMap<FaceId, Length>),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Rolled>, OffsetError> {
    let Some((joint, flat)) = s_of(body, s.face, s.on, budget, cx)? else {
        return Ok(None);
    };
    let bad = |why| Err(unsupported(s.face, why));
    if by(asked, joint.far()) != 0.0 {
        return bad(BlendWhy::WhichHolds);
    }
    if !joint.free(body, flat, |g| by(asked, g) == by(asked, flat)) {
        return bad(BlendWhy::Supports);
    }
    // the far round's own flat, where that round stays too
    let on = stays.get(&joint.far()).copied();
    let beyond = on.and_then(|on| on.into_iter().find(|&g| g != s.face));
    let beyond = beyond.map(|g| (g, by(asked, g)));
    match joint.rolled(body, (flat, by(asked, flat)), s.to, beyond) {
        Ok(made) => Ok(Some(made)),
        Err(NoRoll::WhichHolds) => bad(BlendWhy::WhichHolds),
        Err(NoRoll::UsedUp) => bad(BlendWhy::Size),
        Err(NoRoll::PastEnd) => bad(BlendWhy::PastEnd),
        Err(NoRoll::InDoubt) => bad(BlendWhy::InDoubt),
        Err(NoRoll::Unread | NoRoll::Shared) => bad(BlendWhy::Supports),
    }
}

/// Where two lines cross, each by its unit normal and its height along it; `None` for lines less than
/// the pin's 2 degree tangency from parallel, as two supports are that no round lies between.
fn crossing([([a1, b1], h1), ([a2, b2], h2)]: [([f64; 2], f64); 2]) -> Option<[f64; 2]> {
    let det = a1 * b2 - a2 * b1;
    let apart = det.abs() > fmath::sin(PIN_TANGENCY_DEG.to_radians());
    apart.then(|| [(h1 * b2 - h2 * b1) / det, (a1 * h2 - a2 * h1) / det])
}

/// The route of the round `f`, picked, to the radius `to`. One that closes up comes off, which joins
/// the pieces beside it.
///
/// # Errors
///
/// [`BlendWhy::Supports`] where it closes up and the pieces are asked too.
pub(super) fn route(
    f: FaceId,
    on: [FaceId; 2],
    to: Option<Length>,
    asked: &BTreeMap<FaceId, Length>,
) -> Result<Route, OffsetError> {
    match to {
        Some(to) => Ok(Route::Stays(to)),
        None if on.iter().any(|&s| by(asked, s) != 0.0) => Err(unsupported(f, BlendWhy::Supports)),
        None => Ok(Route::Exact(None)),
    }
}

/// `body` with the rounds `stays` where they come to rest and the pieces of their supports moved as
/// `asks` says, and the asks this leaves.
///
/// # Errors
///
/// Those of [`rolled`], and of the replacement: it names the faces where a piece no longer ends on its
/// round, as where a split ran into the corner the round's rail ends in.
pub(super) fn put(
    body: &Brep,
    stays: &[Stays],
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Put, OffsetError> {
    cx.own_budget(|budget, cx| {
        let Some(still) = as_cylinders(body, stays, budget, cx)? else {
            return put_on(body, stays, asks, budget, cx);
        };
        let (done, left) = put_on(&still.body, stays, asks, budget, cx)?;
        Ok((settled(still.then(done), budget)?, left))
    })
}

/// `body` with the rounds of `stays` stored as nets on their cylinders, where they are; `None` where
/// none is a net.
///
/// The replacement turns a new surface to face as the old one did. For two of one kind their senses
/// tell it. For a net and a cylinder it is read at the foot of an old corner, which lies on the far
/// side of the new round where the round is carried about its radius or more: a lid and a front moved out
/// by 3 with a round of 3 took the other three quarters of the circle away, 29151.770 for 30282.743,
/// clean. In its own place the foot is the corner itself.
///
/// perf: a replacement of its own for each move with such a round.
pub(super) fn as_cylinders(
    body: &Brep,
    stays: &[Stays],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let mut with: Vec<(FaceId, Surface)> = Vec::new();
    for s in stays {
        let net = |f: Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
        if body.face(s.face).is_some_and(net) {
            // Read as a round at samples ([`super::rebuild`]). The debt says so; it gives no distance
            // from the net to the cylinder, and none is claimed.
            cx.scratch.owe(Owed::FilletRibs, Some(Entity::Face(s.face)));
            let here = Stays { to: s.from, ..*s };
            with.push((s.face, rolled(body, &here, &BTreeMap::new(), budget, cx)?));
        }
    }
    if with.is_empty() {
        return Ok(None);
    }
    let known = (
        BTreeMap::new(),
        Vec::new(),
        BTreeMap::new(),
        BTreeMap::new(),
    );
    let done = counted(
        budget,
        cx,
        |cx| {
            let (given, faces) = ((BTreeMap::new(), BTreeMap::new()), Offsetting::Faces);
            scx_local::replace_faces_opened(body, &with, given, known, BTreeMap::new(), faces, cx)
        },
        |d| Some(&d.report),
    )?
    .map_err(|e| crate::join::replaced(body, &[], e, budget))?;
    Ok(Some(done.kind()))
}

/// Whether the pieces `all` of the support `on` of the round `f` still lie on one surface where they came
/// to rest, each over its own new box, its rail in it: the rail is made on `on` alone. A face may reach
/// farther than it did, and one that leans is farther off there. Up to twice [`alike`], half of what an
/// edge written on a piece may be off it.
///
/// # Errors
///
/// [`BlendWhy::Supports`] where one does not, or where that is not told.
fn holds(
    body: &Brep,
    (f, on): (FaceId, FaceId),
    all: &[FaceId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let bad = || unsupported(f, BlendWhy::Supports);
    let most = alike(body)
        .and_then(|r| Resolution::new(r.zone() * 2.0))
        .ok_or_else(bad)?;
    let made = body.face(on).ok_or_else(bad)?;
    for &g in all.iter().filter(|g| **g != on) {
        let piece = body.face(g).ok_or_else(bad)?;
        poles(made.surface(), budget, cx)?;
        if piece.surface() == made.surface() {
            step(budget, cx)?;
            continue;
        }
        let (_, over) = boxed(piece, budget, cx)?;
        if !one_surface((piece.surface(), made.surface()), [over], most) {
            return Err(bad());
        }
    }
    Ok(())
}

/// [`put`], no round of which is stored as a net, all its work on `budget`.
pub(super) fn put_on(
    body: &Brep,
    stays: &[Stays],
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Put, OffsetError> {
    let asked: BTreeMap<FaceId, Length> = asks.iter().copied().collect();
    let mut with: Vec<(FaceId, Surface)> = Vec::new();
    let mut walls: BTreeMap<EdgeId, Opening> = BTreeMap::new();
    let mut moved: BTreeMap<FaceId, Length> = BTreeMap::new();
    // each round, a piece it is made on, and all the pieces of that support
    let mut on_pieces: Vec<(FaceId, FaceId, Vec<FaceId>)> = Vec::new();
    let mut supports: BTreeMap<FaceId, [FaceId; 2]> = BTreeMap::new();
    for s in stays {
        step(budget, cx)?;
        supports.insert(s.face, s.on);
    }
    for s in stays {
        let new = if let Some(made) = in_an_s(body, s, (&supports, &asked), budget, cx)? {
            walls.extend(made.walls);
            made.surface
        } else {
            rolled(body, s, &asked, budget, cx)?
        };
        with.push((s.face, new));
        for on in s.on {
            let d = Length::from_mm(by(&asked, on));
            let all = pieces(body, on, &asked, budget, cx)?
                .ok_or_else(|| unsupported(s.face, BlendWhy::Supports))?;
            let all: Vec<FaceId> = all.faces.into_keys().collect();
            if d.mm() != 0.0 {
                moved.extend(all.iter().map(|&f| (f, d)));
            }
            on_pieces.push((s.face, on, all));
        }
    }
    let supports: Vec<(FaceId, Length)> = moved.into_iter().collect();
    let aim = body.resolution().xsect().mm();
    let made =
        offset_surfaces(body, &supports, aim, budget, cx.stop).map_err(OffsetError::Faces)?;
    let alongs: BTreeMap<FaceId, f64> = made.iter().map(|m| (m.face, m.along.mm())).collect();
    with.extend(made.into_iter().map(|m| (m.face, m.offset.surface)));
    let new: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
    // the edges and corners inside a moved support, which no two surfaces cross in
    let (given, records) = crate::smooth::moved_edges(
        body,
        &alongs,
        (&new, &BTreeMap::new()),
        cx.settings.proofs,
        budget,
        cx.stop,
    );
    let images = crate::smooth::vertex_images(body, &alongs);
    let known = (BTreeMap::new(), Vec::new(), BTreeMap::new(), alongs);
    let done = counted(
        budget,
        cx,
        |cx| {
            let how = (Offsetting::Faces, walls);
            scx_local::replace_faces_walled(body, &with, (given, records), known, images, how, cx)
        },
        |d| Some(&d.report),
    )?
    .map_err(|e| crate::join::replaced(body, &supports, e, budget))?;
    for (round, on, all) in &on_pieces {
        holds(&done.body, (*round, *on), all, budget, cx)?;
    }
    let left = asks
        .iter()
        .copied()
        .filter(|(f, _)| !new.contains_key(f))
        .collect();
    Ok((settled(done.kind(), budget)?, left))
}
