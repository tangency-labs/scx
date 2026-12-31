// Written for solidcorex. Apache-2.0.
//! What stands on a wall that a cut leaves the part through (row `PF8065`).
//!
//! A chamfer or round wider than the face beside its edge comes out through the wall past that face.
//! Its cut is a prism that goes on beyond the wall, where the part has nothing, and took a peg standing
//! there with it, or a part of it. Where the prism meets something that rises from such a wall, the cut
//! is ended at the wall's plane.
//!
//! **What is a wall past the faces.** A flat face along the edge, reached from the edge's two faces over
//! sharp convex edges, with all of those two faces behind its plane, and all of the wall it was reached
//! over. So ending the cut at the plane takes nothing from it on the faces it is made on, nor on a wall
//! before this one. A pocket's side in any of them is none: the face goes on at both sides of its plane.
//!
//! Under [`crate::WallFoot::CutUnder`] an overflow's cut is not ended: the whole section is asked for.
//!
//! **What rises.** The face across a sharp concave edge of the wall, or of a face that carries it on in
//! its plane, over the edge and in the prism's box. The boxes only pick what is asked: the cut ends at
//! the wall where what it takes of the part has some of that face past the wall's plane ([`meets`]). A
//! boss beside the prism, in its box or not, changes nothing. A curved wall is not read: a peg there is
//! cut as before.
//!
//! **What stands on the wall, and what is the part itself.** The floor of a groove or the tread of a step
//! rises from the wall too, and past it the part goes on: the cut takes that as if the groove were not
//! there (row `PF12822`). Two things tell a peg from it ([`standing`]). The wall goes on under a peg, farther
//! from one of the edge's faces beside it than the peg's foot does, and ends at a floor. And from a peg no way over faces past
//! the wall leads to a face level with one of the edge's own two, as the far side of a groove does. Where a
//! cut takes some of both, no plane ends it rightly, and that is not told either.
//!
//! Where the record of what the cut takes does not say what face a piece past the plane is of, the cut is
//! not said to be clear of it: the blend is refused, or left to answer ([`Meets::NotTold`]).
//!
//! An edge is read over the part of its curve it is ([`range`]), so where a closed foot has its seam, or
//! how it is divided, makes no difference.
//!
//! perf: PF8065: a blend by a run-out or an overflow reads the edges of its two faces, and those of the
//! walls whose edges are in its cut's box. An overflow with something on such a wall in that box is met
//! with the part once, and one that takes some of it makes a Boolean more, on the cut alone.

use std::collections::BTreeSet;

use scx_brep::{Brep, Changes, Edge, EdgeShape, FaceId, Origin};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::InsertError;
use crate::plan::{Bend, Character, character};

/// How far a wall may lean against the edge, as a sine.
const SQUARE: f64 = 1e-9;

/// The edge a cut runs along.
pub(crate) struct Run<'a> {
    /// The faces the cut is made on.
    pub(crate) sides: &'a BTreeSet<FaceId>,
    pub(crate) origin: Point3,
    /// The edge's unit direction.
    pub(crate) along: Vec3,
    /// Where the edge starts and ends along it from the origin.
    pub(crate) picks: [f64; 2],
    /// How far the cut reaches from the edge.
    pub(crate) size: f64,
}

/// A wall something rises from.
pub(crate) struct Wall {
    pub(crate) face: FaceId,
    /// A point of its plane.
    pub(crate) at: Point3,
    /// The plane's normal out of the part.
    pub(crate) out: Vec3,
    /// The face it was reached over.
    from: FaceId,
    /// The faces that rise from it.
    risers: BTreeSet<FaceId>,
}

/// Pays for some work and asks the stop.
pub(crate) type Pay<'a> = dyn FnMut(usize) -> Result<(), InsertError> + 'a;

/// The most of a list that is read on one payment.
const BLOCK: usize = 256;

/// Pays for `n` units in blocks, so that a stop is heard on the way.
pub(crate) fn pay_blocks(n: usize, pay: &mut Pay<'_>) -> Result<(), InsertError> {
    let mut left = n;
    while left > 0 {
        let block = left.min(BLOCK);
        pay(block)?;
        left -= block;
    }
    Ok(())
}

/// The least and the most of `e` along `n` from `o`, over its own part of its curve: of a line, a circle or
/// an ellipse as computed, of another curve enclosed ([`Curve::reach_along_within`]). A curve's box is read
/// first, and taken where that is `enough`. So it is where the search gives no answer, and without a box
/// all there is: such a range can hold more than the edge, and what is asked of it then says that the edge
/// may be there, not that it is.
pub(crate) fn range(
    e: Edge<'_>,
    (o, n): (Point3, Vec3),
    enough: impl Fn([f64; 2]) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[f64; 2], InsertError> {
    let shape = match e.shape() {
        EdgeShape::Curve { curve, interval } => Some((curve, interval)),
        EdgeShape::Collapsed => None,
    };
    if let Some((curve, interval)) = shape
        && let Some((lo, hi)) = scx_curve::circle_gap::distance_range(curve, *interval, o, n)
    {
        return Ok([lo, hi]);
    }
    let all = [f64::NEG_INFINITY, f64::INFINITY];
    let boxed = e.bounding_box().map_or(all, |b| {
        b.corners()
            .map(|p| (p - o).dot(n))
            .into_iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], d| {
                [lo.min(d), hi.max(d)]
            })
    });
    let Some((curve, interval)) = shape.filter(|_| !enough(boxed)) else {
        return Ok(boxed);
    };
    match curve.reach_along_within((interval.min(), interval.max()), n, o, budget, stop) {
        Ok(Some([lo, hi])) => Ok([lo.lo.max(boxed[0]), hi.hi.min(boxed[1])]),
        Err(CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(InsertError::Stopped),
        Ok(None) | Err(_) => Ok(boxed),
    }
}

/// Adds to `to` the faces of the body given that the face `f` of a result is of: itself where it kept its
/// id, else its origins, and what a merge joined to it. Whether the record traces all of it: a face made
/// with no origin declared, or a merge that took in such a one, is of what is not known. Each entry of the
/// record is paid for before it is read, whether it names a face or not.
pub(crate) fn given(
    changes: &Changes,
    f: FaceId,
    to: &mut Vec<FaceId>,
    pay: &mut Pay<'_>,
) -> Result<bool, InsertError> {
    let mut traced = true;
    match changes.faces.origins(f) {
        None => {
            pay(1)?;
            to.push(f);
        }
        Some(from) => traced &= faces_in(from.as_slice(), to, pay)?,
    }
    if let Ok(k) = changes
        .faces
        .merged
        .binary_search_by_key(&f, |m| m.survivor)
        && let Some(m) = changes.faces.merged.get(k)
    {
        for some in m.absorbed.chunks(BLOCK) {
            pay(some.len())?;
            to.extend(some);
        }
        traced &= faces_in(&m.taken, to, pay)?;
    }
    Ok(traced)
}

/// Adds the faces `from` names to `to`, and tells whether none of it is [`Origin::Free`].
fn faces_in(from: &[Origin], to: &mut Vec<FaceId>, pay: &mut Pay<'_>) -> Result<bool, InsertError> {
    let mut traced = true;
    for some in from.chunks(BLOCK) {
        pay(some.len())?;
        for o in some {
            match *o {
                Origin::Face(f) => to.push(f),
                Origin::Free => traced = false,
                _ => {}
            }
        }
    }
    Ok(traced)
}

/// Whether a cut takes some of what rises from a plane ([`meets`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Meets {
    /// It takes none.
    No,
    /// It takes some.
    Yes,
    /// It takes something there whose record does not say what face it is of.
    NotTold,
}

/// Whether `taken`, what a cut takes of the part, has some of one of `risers`, faces of `body`: past the
/// plane through a point with a normal, where one is given. `steps` lead from it back to `body`, the last
/// first.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn meets(
    body: &Brep,
    (taken, steps): (&Brep, &[&Changes]),
    risers: &BTreeSet<FaceId>,
    past: Option<(Point3, Vec3)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Meets, InsertError> {
    let zone = taken.resolution().zone().mm();
    let mut answer = Meets::No;
    for f in taken.faces() {
        let (from, traced) = {
            let pay: &mut Pay<'_> = &mut |n| {
                stop.check()?;
                budget.charge(n as u64).map_err(InsertError::Exhausted)
            };
            pay(1)?;
            let (mut from, mut traced) = (vec![f.id()], true);
            for step in steps {
                let mut before = Vec::new();
                for w in from {
                    traced &= given(step, w, &mut before, pay)?;
                }
                from = before;
            }
            pay_blocks(from.len(), pay)?;
            (from, traced)
        };
        let hit = from.iter().any(|w| risers.contains(w));
        if !hit && traced && from.iter().all(|&w| body.face(w).is_some()) {
            continue;
        }
        let mut there = past.is_none();
        if let Some(plane) = past {
            for e in f.uses().map(scx_brep::Use::edge) {
                pay_edge(e, budget, stop)?;
                if range(e, plane, |[_, hi]| hi <= zone, budget, stop)?[1] > zone {
                    there = true;
                    break;
                }
            }
        }
        if there && hit {
            return Ok(Meets::Yes);
        }
        if there {
            answer = Meets::NotTold;
        }
    }
    Ok(answer)
}

/// Whether what a cut takes of the part ([`meets`]'s `taken`) has some of what stands on `wall`, a wall of
/// `run`: not of the part's own stock past it (module docs).
///
/// # Errors
///
/// A spent budget and a stop.
// perf: PF12822: only where the cut takes some of what rises from the wall: the edges of the faces past the
// wall that are reached from there, and those of the faces on its plane beside them, once for each riser
pub(crate) fn takes_standing(
    body: &Brep,
    run: &Run<'_>,
    wall: &Wall,
    taken: (&Brep, &[&Changes]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Meets, InsertError> {
    let past = Some((wall.at, wall.out));
    let all = meets(body, taken, &wall.risers, past, budget, stop)?;
    if all == Meets::No {
        return Ok(Meets::No);
    }
    let Some(ways) = ways(body, run, wall, budget, stop)? else {
        return Ok(Meets::NotTold);
    };
    let (pegs, theirs) = standing(body, run, (wall, &ways), budget, stop)?;
    if pegs.is_empty() {
        return Ok(Meets::No);
    }
    let peg = if pegs == wall.risers {
        all
    } else {
        meets(body, taken, &pegs, past, budget, stop)?
    };
    if peg != Meets::Yes {
        return Ok(peg);
    }
    // the part's own stock past the wall shows a face of its own in what is taken
    budget
        .charge(body.faces().count() as u64)
        .map_err(InsertError::Exhausted)?;
    let stock = (body.faces().map(scx_brep::Face::id))
        .filter(|f| !theirs.contains(f))
        .collect();
    Ok(match meets(body, taken, &stock, past, budget, stop)? {
        Meets::Yes => Meets::NotTold,
        Meets::No | Meets::NotTold => Meets::Yes,
    })
}

/// The risers of `wall` that stand on it (module docs), and all the faces they reach past it; the others are
/// the part's own stock going on there. `ways` the ways on it from the edge's faces.
fn standing(
    body: &Brep,
    run: &Run<'_>,
    (wall, ways): (&Wall, &[Vec3]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(BTreeSet<FaceId>, BTreeSet<FaceId>), InsertError> {
    let zone = body.resolution().zone().mm();
    let on = |(o, n): (Point3, Vec3), (q, m): (Point3, Vec3)| {
        (q - o).dot(n).abs() <= zone && (m - n).length() <= SQUARE
    };
    let mut levels = Vec::with_capacity(run.sides.len());
    for &f in run.sides {
        levels.extend(plane(body, f, budget, stop)?);
    }
    let own = (wall.at, wall.out);
    let (mut pegs, mut theirs) = (BTreeSet::new(), BTreeSet::new());
    for &riser in &wall.risers {
        let (mut todo, mut seen) = (vec![riser], BTreeSet::from([riser]));
        // the faces on the wall's plane beside it
        let mut flat: BTreeSet<FaceId> = BTreeSet::new();
        // how far its foot goes each way, and those faces
        let mut reach = vec![[f64::NEG_INFINITY; 2]; ways.len()];
        let mut level = false;
        while let Some(f) = todo.pop() {
            let read = plane(body, f, budget, stop)?;
            level = read.is_some_and(|p| levels.iter().any(|l| on(*l, p)));
            if level {
                break;
            }
            for e in edges(body, f) {
                pay_edge(e, budget, stop)?;
                let next = e.fins().map(|x| x.face).filter(|g| *g != f);
                if range(e, own, |[_, hi]| hi <= zone, budget, stop)?[1] > zone {
                    todo.extend(next.filter(|g| seen.insert(*g)));
                    continue;
                }
                for g in next {
                    if !flat.contains(&g) {
                        if !plane(body, g, budget, stop)?.is_some_and(|p| on(own, p)) {
                            continue;
                        }
                        flat.insert(g);
                        for x in edges(body, g) {
                            pay_edge(x, budget, stop)?;
                            for (w, [_, ground]) in ways.iter().zip(&mut reach) {
                                let to = range(x, (wall.at, *w), |_| false, budget, stop)?;
                                *ground = ground.max(to[1]);
                            }
                        }
                    }
                    for (w, [foot, _]) in ways.iter().zip(&mut reach) {
                        let to = range(e, (wall.at, *w), |_| false, budget, stop)?;
                        *foot = foot.max(to[1]);
                    }
                }
            }
        }
        if !level && reach.iter().any(|[foot, ground]| *ground > foot + zone) {
            pegs.insert(riser);
            theirs.append(&mut seen);
        }
    }
    Ok((pegs, theirs))
}

/// The ways on `wall`'s plane from the faces of `run` beside it and from the one it was reached over: a
/// side by the part's end lies beside the end too. `None` where one is not read.
fn ways(
    body: &Brep,
    run: &Run<'_>,
    wall: &Wall,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Vec3>>, InsertError> {
    let mut out = Vec::new();
    for e in edges(body, wall.face) {
        pay_edge(e, budget, stop)?;
        let from = (e.fins().map(|x| x.face)).find(|f| *f == wall.from || run.sides.contains(f));
        if let Some(from) = from {
            let Some(way) = down_from(body, (e, from), wall.out, budget, stop)? else {
                return Ok(None);
            };
            out.push(way);
        }
    }
    Ok(Some(out))
}

/// The unit way on the plane with the normal `n` from the face `from` over the edge `e`.
fn down_from(
    body: &Brep,
    (e, from): (Edge<'_>, FaceId),
    n: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, InsertError> {
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return Ok(None);
    };
    let read = match crate::chain::read(body, e.id(), interval.mid(), budget, stop) {
        Ok(read) => read,
        Err(crate::TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let up = (read.faces.into_iter().zip(read.n))
        .find(|(f, _)| *f == from)
        .and_then(|(f, m)| crate::chain::outward(body, f, m));
    Ok(up
        .and_then(|m| (n * m.dot(n) - m).length_and_unit())
        .map(|(_, u)| Vec3::from(u)))
}

/// The price of reading `e`, its box and its fins: a unit, one for each pole its curve has, and one for
/// each fin past two.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn pay_edge(e: Edge<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    let poles = match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => n.points().len(),
        _ => 0,
    };
    pay_blocks(1 + poles + e.fins().len().saturating_sub(2), &mut |n| {
        stop.check()?;
        budget.charge(n as u64).map_err(InsertError::Exhausted)
    })
}

/// The walls past the faces of `run` that something rises from inside `reach`, the box of what the cut
/// takes or of its prism (module docs), one for each plane. Whether the cut takes any of it is for
/// [`meets`].
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn walls(
    body: &Brep,
    run: &Run<'_>,
    reach: &Extent3d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Wall>, InsertError> {
    let zone = body.resolution().zone().mm();
    let clear = |[lo, hi]: [f64; 2]| hi <= run.picks[0] + zone || lo >= run.picks[1] - zone;
    let over = |e: Edge<'_>, budget: &mut Budget| {
        range(e, (run.origin, run.along), clear, budget, stop).map(|r| !clear(r))
    };
    let near = |e: Edge<'_>| {
        e.bounding_box()
            .is_none_or(|b| !b.are_disjoint(reach, zone))
    };
    let bend = |e: Edge<'_>, budget: &mut Budget| {
        character(body, e.id(), run.size, budget, stop).map_err(InsertError::Plan)
    };
    let mut found: Vec<Wall> = Vec::new();
    let mut seen: BTreeSet<FaceId> = run.sides.clone();
    let mut todo: Vec<FaceId> = run.sides.iter().copied().collect();
    while let Some(from) = todo.pop() {
        for e in edges(body, from) {
            pay_edge(e, budget, stop)?;
            if !near(e) || !over(e, budget)? {
                continue;
            }
            let next: Vec<FaceId> = e
                .fins()
                .map(|f| f.face)
                .filter(|f| !seen.contains(f))
                .collect();
            if next.is_empty() || bend(e, budget)? != Character::Sharp(Bend::Convex) {
                continue;
            }
            for wall in next {
                if !seen.insert(wall) {
                    continue;
                }
                let Some((at, n)) = plane(body, wall, budget, stop)? else {
                    continue;
                };
                if n.dot(run.along).abs() > SQUARE
                    || !behind(body, run.sides, (at, n), budget, stop)?
                    || !behind(body, &BTreeSet::from([from]), (at, n), budget, stop)?
                {
                    continue;
                }
                todo.push(wall);
                // the wall, and the faces that carry it on in its plane
                let mut flat = vec![wall];
                let mut risers: BTreeSet<FaceId> = BTreeSet::new();
                while let Some(f) = flat.pop() {
                    for e in edges(body, f) {
                        pay_edge(e, budget, stop)?;
                        if !near(e) || !over(e, budget)? {
                            continue;
                        }
                        match bend(e, budget)? {
                            Character::Sharp(Bend::Concave) => {
                                risers.extend(e.fins().map(|x| x.face).filter(|&g| g != f));
                            }
                            Character::Sharp(Bend::Convex) => {}
                            Character::Smooth => {
                                for g in e.fins().map(|x| x.face) {
                                    if seen.contains(&g) {
                                        continue;
                                    }
                                    if let Some((q, m)) = plane(body, g, budget, stop)?
                                        && (q - at).dot(n).abs() <= zone
                                        && (m - n).length() <= SQUARE
                                    {
                                        seen.insert(g);
                                        flat.push(g);
                                        todo.push(g);
                                    }
                                }
                            }
                        }
                    }
                }
                if !risers.is_empty() {
                    found.push(Wall {
                        face: wall,
                        at,
                        out: n,
                        from,
                        risers,
                    });
                }
            }
        }
    }
    Ok(found)
}

fn edges(body: &Brep, f: FaceId) -> impl Iterator<Item = Edge<'_>> {
    body.face(f)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
}

/// A point of the plane `f` is, or is proved to be, and its normal out of the part.
fn plane(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3)>, InsertError> {
    let near = 1e-3 * body.resolution().zone().mm();
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let read = crate::flat::read_as(body, f, near, budget, stop)
        .map_err(|h| InsertError::Plan(h.into()))?;
    let (Some(Surface::Plane(p)), Some(face)) = (read, body.face(f)) else {
        return Ok(None);
    };
    Ok(crate::gap_under::out_of(&face, &p).map(|n| (p.frame().origin(), n)))
}

/// Whether every edge of `faces` lies behind the plane through `at` with the normal `n`. Where a
/// curve's range holds more than the curve ([`range`]) a wall can be missed, never taken wrongly.
fn behind(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    (at, n): (Point3, Vec3),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let zone = body.resolution().zone().mm();
    for e in faces.iter().flat_map(|&f| edges(body, f)) {
        pay_edge(e, budget, stop)?;
        if range(e, (at, n), |[_, hi]| hi <= zone, budget, stop)?[1] > zone {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{Cx, PlainCx};
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_planar::{Region, Segment};

    use super::*;

    fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        f(&mut PlainCx::new().cx(&doc))
    }

    /// A block 10 x 10 x 12 at the origin, with a pin of radius 0.8 on its side at x = 0, about z = 7.4
    /// and with its seam turned `seam` degrees from there; the foot's circle.
    fn pinned(seam: f64) -> (Brep, scx_brep::EdgeId) {
        let block = with(|cx| {
            let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, [10.0, 10.0, 12.0].map(Length::from_mm), cx)
        });
        let (sin, cos) = fmath::sin_cos(seam.to_radians());
        let pin = with(|cx| {
            let at = Point3::new(0.0, 5.0, 7.4);
            let at = Frame::new(at, -Vec3::X, Vec3::Z * cos + Vec3::Y * sin).unwrap();
            scx_make::cylinder(&at, Length::from_mm(0.8), Length::from_mm(2.0), cx)
        });
        let (block, pin) = (block.unwrap().body, pin.unwrap().body);
        let b = with(|cx| boolean(&block, &pin, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let foot = b
            .edges()
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                    if c.frame().origin().x.abs() < 1e-9)
            })
            .unwrap()
            .id();
        (b, foot)
    }

    /// How many walls something rises from past the block's side at y = 0, for a cut along its edge at
    /// the origin over `picks`.
    fn found(b: &Brep, picks: [f64; 2]) -> usize {
        let side =
            |f: &scx_brep::Face<'_>| f.uses().all(|u| u.edge().start().point().y.abs() < 1e-9);
        let sides: BTreeSet<FaceId> = b.faces().filter(side).map(scx_brep::Face::id).collect();
        assert_eq!(sides.len(), 1);
        let run = Run {
            sides: &sides,
            origin: Point3::ORIGIN,
            along: Vec3::Z,
            picks,
            size: 9.0,
        };
        let mut boxes = b.faces().filter_map(scx_brep::Face::bounding_box);
        let first = boxes.next().unwrap();
        let reach = boxes.fold(first, Extent3d::union);
        let mut budget = Budget::unlimited();
        walls(b, &run, &reach, &mut budget, &Stop::new())
            .unwrap()
            .len()
    }

    /// A round foot from 6.6 to 8.2 stands over the picks up to 7 wherever its seam is, also where both
    /// ends of its circle, or of each arc it is divided into, are past them; and over none that end at 6.
    #[test]
    fn a_round_foot_is_read_over_all_of_its_arc() {
        for seam in [0.0, 30.0, 90.0, 180.0, 217.0, 270.0] {
            let (b, foot) = pinned(seam);
            let EdgeShape::Curve { interval, .. } = b.edge(foot).unwrap().shape() else {
                panic!("a circle")
            };
            let mut divided = Vec::new();
            for part in [0.05, 0.5, 0.9] {
                let t = interval.min() + part * (interval.max() - interval.min());
                let cut = with(|cx| scx_local::split_edge(&b, foot, t, cx)).unwrap();
                divided.push(cut.done.body);
            }
            for b in divided.iter().chain([&b]) {
                assert_eq!(found(b, [0.0, 7.0]), 1, "{seam}");
                assert_eq!(found(b, [8.0, 12.0]), 1, "{seam}");
                assert_eq!(found(b, [0.0, 6.0]), 0, "{seam}");
                assert_eq!(found(b, [8.5, 12.0]), 0, "{seam}");
            }
        }
    }

    /// A foot of two splines, on a part whose edge runs along (1, 1, 1): its box reaches farther along the
    /// edge than the foot does, and what the box alone has over the picks is not found.
    #[test]
    fn a_curved_foot_beside_the_picks_is_not_found_for_its_box() {
        let z = Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3.0_f64.sqrt());
        let x = Vec3::new(1.0, -1.0, 0.0) * core::f64::consts::FRAC_1_SQRT_2;
        let y = z.cross(x);
        let mm = Length::from_mm;
        let block = with(|cx| {
            let at = Frame::new(Point3::ORIGIN, z, x).unwrap();
            scx_make::block(&at, [10.0, 10.0, 12.0].map(mm), cx)
        });
        // a chord of 1.6 across the edge, bowed 0.6 along it to either side
        let p = scx_num::vector2d::Point2::new;
        let third = 0.8 / 3.0;
        let lens = vec![
            Segment::cubic(p(0.0, -0.8), p(0.8, -third), p(0.8, third), p(0.0, 0.8)),
            Segment::cubic(p(0.0, 0.8), p(-0.8, third), p(-0.8, -third), p(0.0, -0.8)),
        ];
        let lens = Region::new(lens, Vec::new(), Document::default().resolution()).unwrap();
        let pin = with(|cx| {
            let at = Frame::new(Point3::ORIGIN + y * 5.0 + z * 7.4, -x, z).unwrap();
            scx_make::extrude(&lens, &at, scx_make::Span::new(mm(0.0), mm(2.0)), cx)
        });
        let (block, pin) = (block.unwrap().body, pin.unwrap().body);
        let b = with(|cx| boolean(&block, &pin, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let on = |p: Point3, n: Vec3| (p - Point3::ORIGIN).dot(n).abs() < 1e-6;
        let low = b
            .edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(_),
                        ..
                    }
                ) && on(e.start().point(), x)
            })
            .flat_map(|e| e.bounding_box().unwrap().corners())
            .map(|p| (p - Point3::ORIGIN).dot(z))
            .fold(f64::INFINITY, f64::min);
        assert!(low < 6.6, "the boxes show nothing: {low}");
        let side = |f: &scx_brep::Face<'_>| f.uses().all(|u| on(u.edge().start().point(), y));
        let sides: BTreeSet<FaceId> = b.faces().filter(side).map(scx_brep::Face::id).collect();
        assert_eq!(sides.len(), 1);
        let mut boxes = b.faces().filter_map(scx_brep::Face::bounding_box);
        let first = boxes.next().unwrap();
        let reach = boxes.fold(first, Extent3d::union);
        let found = |picks| {
            let run = Run {
                sides: &sides,
                origin: Point3::ORIGIN,
                along: z,
                picks,
                size: 9.0,
            };
            walls(&b, &run, &reach, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .len()
        };
        assert_eq!(found([0.0, 6.9]), 1);
        assert_eq!(found([0.0, 6.7]), 0);
        assert_eq!(found([7.9, 12.0]), 1);
        assert_eq!(found([8.1, 12.0]), 0);
    }

    /// A tall peg on the block's side, its side face parted by a slot and joined again: what a third cut
    /// takes of it is still told as the peg's, back through both steps. Where the record names no face, what
    /// lies past the wall is not told, and what lies short of it does not matter.
    #[test]
    fn a_peg_is_told_through_the_cuts_before() {
        let boxed = |p: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(Point3::new(p[0], p[1], p[2]), Vec3::Z, Vec3::X).unwrap();
            with(|cx| scx_make::block(&at, size.map(Length::from_mm), cx))
                .unwrap()
                .body
        };
        let run = |a: &Brep, b: &Brep, how| with(|cx| boolean(a, b, how, cx)).unwrap();
        let peg = boxed([-2.0, 4.6, 5.0], [2.0, 0.8, 4.0]);
        let body = run(&boxed([0.0; 3], [10.0, 10.0, 12.0]), &peg, BooleanOp::Union).body;
        let below = body.faces().find(|f| {
            f.uses()
                .all(|u| (u.edge().start().point().y - 4.6).abs() < 1e-9)
        });
        let risers = BTreeSet::from([below.unwrap().id()]);
        let slot = boxed([-3.0, 4.0, 6.5], [3.0, 2.0, 1.0]);
        let parted = run(&body, &slot, BooleanOp::Subtract);
        let split = &parted.changes.faces.split;
        let cut = split.iter().find(|s| risers.contains(&s.from));
        let pieces = &cut.expect("the slot parts the riser").pieces;
        let fill = boxed([-2.0, 4.6, 6.5], [2.0, 0.8, 1.0]);
        let joined = run(&parted.body, &fill, BooleanOp::Union);
        let mut merged = joined.changes.faces.merged.iter();
        assert!(
            merged.any(|m| {
                let into = |p: &&FaceId| m.survivor == **p || m.absorbed.contains(p);
                pieces.iter().filter(into).count() == pieces.len()
            }),
            "the fill joins the riser's pieces"
        );
        let twice = parted
            .changes
            .clone()
            .then(joined.changes.clone(), &joined.body, |o| o);
        let past = Some((Point3::ORIGIN, -Vec3::X));
        let ask = |taken: &Brep, steps: &[&Changes]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            meets(&body, (taken, steps), &risers, past, &mut budget, &stop).unwrap()
        };
        let through = boxed([-3.0, -1.0, 4.0], [4.0, 6.0, 6.0]);
        let short = boxed([-3.0, -1.0, 4.0], [4.0, 5.0, 6.0]);
        for (from, before) in [(&parted.body, &parted.changes), (&joined.body, &twice)] {
            for (tool, want) in [(&through, Meets::Yes), (&short, Meets::No)] {
                let met = run(from, tool, BooleanOp::Intersect);
                assert_eq!(ask(&met.body, &[&met.changes, before]), want);
                let mut lost = Changes::default();
                let free = || scx_brep::Origins::new(vec![Origin::Free]);
                lost.faces.created = met.body.faces().map(|f| (f.id(), free())).collect();
                let untold = if want == Meets::Yes {
                    Meets::NotTold
                } else {
                    Meets::No
                };
                assert_eq!(ask(&met.body, &[&lost, before]), untold);
            }
        }
        let met = run(&joined.body, &through, BooleanOp::Intersect);
        assert_eq!(
            ask(&met.body, &[&met.changes, &joined.changes, &parted.changes]),
            Meets::Yes
        );
    }

    /// A record of five thousand entries that name no face is paid for by the entry, and a stop or a spent
    /// budget ends the read on the way.
    #[test]
    fn a_long_record_is_paid_for_though_it_names_no_face() {
        let f = FaceId::from_raw(1);
        let edges = (0..5_000).map(|k| Origin::Edge(scx_brep::EdgeId::from_raw(k)));
        let mut changes = Changes::default();
        changes.faces.created = vec![(f, scx_brep::Origins::new(edges.collect()))];
        let read = |limit: usize| {
            let (mut to, mut used, mut calls) = (Vec::new(), 0, 0);
            let told = given(&changes, f, &mut to, &mut |n| {
                calls += 1;
                used += n;
                if used > limit {
                    return Err(InsertError::Stopped);
                }
                Ok(())
            });
            (told, to.len(), used, calls)
        };
        let (told, faces, used, calls) = read(5_000);
        assert!(matches!(told, Ok(true)));
        assert_eq!((faces, used), (0, 5_000));
        assert!(calls > 10, "{calls}");
        let (told, _, used, _) = read(2_000);
        assert!(matches!(told, Err(InsertError::Stopped)));
        assert!(used < 2_500, "{used}");
    }
}
