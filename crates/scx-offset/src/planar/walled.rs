// Written for solidcorex. Apache-2.0.
//! Whether the hollow of a finished shell ends where nothing asks for a wall (#4980, #5043).
//!
//! Every flat face of an inward shell with sharp joins is a piece of the body, or lies where a face of the body is after
//! its move, an open one where it was, and looks into the hollow. Where slots cross, a route may leave another face, and that alone is no fault: a
//! corner that comes out under the floor of another slot ends at that floor, moved, from below. So each such face is looked
//! at from a point within it, but for one through the line where an open face runs on, flat, into a closed one: the hollow
//! comes up square there. The shell is refused by name where
//! - the point is nearer to the body's walls than the wall is thick: the hollow before the face goes too far; or
//! - no wall is that near and the point lies in no pocket grown by the wall ([`Pocket`]): nothing asks for the solid behind.
//!
//! Neither is asked where the nearest face is a ledge beside an opening that is narrower than the wall: what is owed there is
//! told by [`crate::ledge`].
//!
//! Only faces on no wall are looked at, and each at one point. A face on the plane of a wall at a place where that wall does
//! not belong is not told, nor is a drawn-out corner that is missing where the wall is thick enough.
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_bodyq::{
    BodyqError, Convexity, PointClass, classify_point_under, closest_to_point, convex_mid,
};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Face, FaceId};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use super::{spend, topology};
use crate::between::flat_face;
use crate::error::{OffsetDefect, OffsetError};
use crate::ledge::{self, Ledge};
use crate::shell::{Shelled, on_balance};

/// The part of the resolution within which a spline face is flat here.
const FLAT: f64 = 1e-2;

/// How far the normal of a face made may be from that of the wall it is on, for the two to be held against each other.
/// Whether it is on that wall is told by its corners.
const TURNED: f64 = 1e-4;

/// The least turn of the normals over an edge that is one, in radians.
const SMOOTH: f64 = 1e-6;

/// How many times the resolution a wall may be short of its thickness at a face on no wall, or a point past all that asks
/// for it, before that is a fault: where a strip closes just before the wall is done, a sliver that narrow is left.
const SLIGHT: f64 = 10.0;

/// A wall, or an open face, whose plane the hollow ends on inside the body too: the face, the normal away from the material
/// and the height along it over [`Walls::from`] after the move.
#[derive(Clone, Copy)]
struct Wall {
    id: FaceId,
    n: Vec3,
    h: f64,
    /// How far it went in: an open face not at all.
    by: f64,
}

/// The walls after their move and the open faces, in the order of their heights.
struct Walls {
    from: Point3,
    all: Vec<Wall>,
}

/// Walls that meet, one after the other, in corners of the space outside the body, as the sides and the floor of a slot
/// do. Where that space is convex, the pocket grown by the wall is what lies before all of them, moved: with the corners
/// that another slot hides.
struct Pocket {
    walls: Vec<Wall>,
    corners: Vec<Point3>,
}

/// What a face on no wall is held against.
struct Around {
    /// The faces that move.
    moved: Vec<FaceId>,
    /// Those of them beside an open face that are narrower than the wall ([`ledge::narrow`]).
    ledges: Vec<FaceId>,
    /// The ends of the edges [`splits`] finds.
    splits: Vec<[Point3; 2]>,
    /// The pockets between the walls ([`pockets`]).
    pockets: Option<Vec<Pocket>>,
}

impl Around {
    fn read(
        walls: &Walls,
        body: &Brep,
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, OffsetError> {
        spend(budget, cx.stop, walls.all.len())?;
        let (moved, open): (Vec<&Wall>, Vec<&Wall>) = walls.all.iter().partition(|w| w.by > 0.0);
        let by = moved.iter().map(|w| w.by).fold(0.0, f64::max);
        let open: BTreeSet<FaceId> = open.iter().map(|w| w.id).collect();
        let ledges = ledge::narrow(body, &open, -by, *cx.doc, budget, cx.stop)?;
        Ok(Self {
            moved: moved.iter().map(|w| w.id).collect(),
            ledges: ledges.iter().map(Ledge::face).collect(),
            splits: splits(walls, body, budget, cx)?,
            pockets: pockets(walls, body, tol, budget, cx)?,
        })
    }
}

impl Pocket {
    /// Whether the `corners` lie before the `walls` as they stood.
    fn before(
        walls: &[Wall],
        corners: &[Point3],
        (from, tol): (Point3, f64),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, OffsetError> {
        for w in walls {
            spend(budget, cx.stop, corners.len())?;
            if corners
                .iter()
                .any(|&x| w.n.dot(x - from) < w.h + w.by - tol)
            {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// The finished shell `done` of `body`, open at `open`, its walls in by `thickness`: refused by name where its hollow ends
/// where nothing asks for it ([`misplaced`]). The shell of a body that is not all flat is not read. The look is on what the
/// shell's work leaves of the grant.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`](crate::OffsetUnsupported::TopologyChanges), of the faces that move; else as
/// [`misplaced`].
pub(crate) fn ends_on_walls(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    done: Done<Shelled>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let (done, ()) = on_balance(done, cx, |done, budget, cx| {
        spend(budget, cx.stop, open.len())?;
        let open: BTreeSet<FaceId> = open.iter().copied().collect();
        spend(budget, cx.stop, body.faces().len())?;
        let asks: Vec<(FaceId, Length)> = (body.faces().map(Face::id))
            .filter(|f| !open.contains(f))
            .map(|f| (f, thickness))
            .collect();
        if let Some(walls) = moved(body, &asks, budget, cx)?
            && misplaced(&walls, body, &done.body, budget, cx)?
        {
            return Err(topology(&asks));
        }
        Ok(())
    })?;
    Ok(done)
}

/// The planes the faces of `body` are on after the move of `asks`. `None` where a face of the body is not flat.
fn moved(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Walls>, OffsetError> {
    let within = FLAT * body.resolution().zone().mm();
    spend(budget, cx.stop, asks.len())?;
    let by: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let (mut from, mut all) = (None, Vec::new());
    for f in body.faces() {
        spend(budget, cx.stop, 1)?;
        let Some((at, n)) = flat_face(f, within, budget, cx.stop)? else {
            return Ok(None);
        };
        let from = *from.get_or_insert(at);
        let by = by.get(&f.id()).map_or(0.0, |d| -d);
        all.push(Wall {
            id: f.id(),
            n,
            h: n.dot(at - from) - by,
            by,
        });
    }
    spend(budget, cx.stop, all.len())?;
    all.sort_by(|a, b| a.h.total_cmp(&b.h));
    Ok(from.map(|from| Walls { from, all }))
}

/// Whether the shell `made` has a face where nothing asks for it (module docs): one that is neither on one of the `walls`,
/// looking into the hollow, nor a piece of the `body`. A face is on a plane where all its corners are, within the
/// resolution.
///
/// perf: a wall is looked at only where it is about as high as the face, and a face of the body that is there with a corner
/// it had is told by that; only one on no wall and with none of its corners is held against the whole body, and the pockets
/// are read at the first face that is on neither.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`]; a defect of a read.
fn misplaced(
    walls: &Walls,
    body: &Brep,
    made: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let tol = body.resolution().zone().mm();
    spend(budget, cx.stop, walls.all.len())?;
    let by = walls.all.iter().map(|w| w.by).fold(0.0, f64::max);
    let mut around = None;
    for f in made.faces() {
        spend(budget, cx.stop, 1)?;
        let Some((plane, n)) = flat_face(f, FLAT * tol, budget, cx.stop)? else {
            continue;
        };
        if on_a_wall(walls, f, (plane, -n), tol, budget, cx)? || of_body(f, body, budget, cx)? {
            continue;
        }
        let look = |n: u64| spend(budget, cx.stop, usize::try_from(n).unwrap_or(usize::MAX));
        let Some(at) = f.inner_point_by(look)? else {
            continue;
        };
        if around.is_none() {
            around = Some(Around::read(walls, body, tol, budget, cx)?);
        }
        let Some(Around {
            moved,
            ledges,
            splits,
            pockets,
        }) = &around
        else {
            continue;
        };
        spend(budget, cx.stop, splits.len())?;
        let on = |p: &Point3| n.dot(*p - plane).abs() <= tol;
        if splits.iter().any(|ends| ends.iter().all(on)) {
            continue;
        }
        let mut nearest = |faces: &[FaceId]| {
            let near = closest_to_point(body, faces, &[], at, budget, cx.stop);
            Ok::<_, OffsetError>(or_none(near)?.flatten().map(|near| near.distance.mm()))
        };
        let Some(near) = nearest(moved)? else {
            continue;
        };
        if nearest(ledges)?.is_some_and(|ledge| ledge <= near + tol) {
            continue;
        }
        if near < by - SLIGHT * tol {
            return Ok(true);
        }
        if near > by + SLIGHT * tol
            && let Some(pockets) = pockets
            && !in_a_pocket(pockets, at, (walls.from, tol), budget, cx)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The ends of the edges where an open face of `body` runs on, flat, into one that moves: the hollow comes up square there,
/// on no wall.
fn splits(
    walls: &Walls,
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<[Point3; 2]>, OffsetError> {
    spend(budget, cx.stop, walls.all.len())?;
    let of: BTreeMap<FaceId, &Wall> = walls.all.iter().map(|w| (w.id, w)).collect();
    let mut found = Vec::new();
    for e in body.edges() {
        spend(budget, cx.stop, 1)?;
        let mut sides = e.fins().filter_map(|f| of.get(&f.face));
        if let (Some(a), Some(b), None) = (sides.next(), sides.next(), sides.next())
            && (a.by > 0.0) != (b.by > 0.0)
            && (a.n - b.n).length() <= SMOOTH
        {
            found.push([e.start().point(), e.end().point()]);
        }
    }
    Ok(found)
}

/// The pockets of `body` between its `walls`. `None` where one is not convex: what it is grown by the wall is not told.
fn pockets(
    walls: &Walls,
    body: &Brep,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Pocket>>, OffsetError> {
    spend(budget, cx.stop, walls.all.len())?;
    let place: BTreeMap<FaceId, usize> = (walls.all.iter().enumerate())
        .filter(|(_, w)| w.by > 0.0)
        .map(|(k, w)| (w.id, k))
        .collect();
    let mut with: Vec<usize> = (0..walls.all.len()).collect();
    let mut joined = BTreeSet::new();
    for e in body.edges() {
        spend(budget, cx.stop, 1)?;
        let mut sides = e.fins().filter_map(|f| place.get(&f.face).copied());
        let (Some(a), Some(b), None) = (sides.next(), sides.next(), sides.next()) else {
            continue;
        };
        if a != b && or_none(convex_mid(body, e.id(), SMOOTH))? == Some(Convexity::Concave) {
            union_find::join(&mut with, a, b);
            joined.extend([a, b]);
        }
    }
    let mut all = Vec::new();
    for of in union_find::groups(&mut with, joined.into_iter().map(|k| (k, k))) {
        let (mut sides, mut corners) = (Vec::new(), Vec::new());
        for w in of.iter().filter_map(|&k| walls.all.get(k)) {
            sides.push(*w);
            for u in body.face(w.id).iter().flat_map(|f| f.uses()) {
                spend(budget, cx.stop, 1)?;
                corners.push(u.start().point());
            }
        }
        if !Pocket::before(&sides, &corners, (walls.from, tol), budget, cx)? {
            return Ok(None);
        }
        all.push(Pocket {
            walls: sides,
            corners,
        });
    }
    Ok(Some(all))
}

/// Whether the point `at` lies in one of the `pockets` grown by the wall. A slot that another one cuts in two is a pocket in
/// pieces, each without the other's end: so a pocket ends at the walls of each one it has a plane in common with, too, where
/// the two together are convex.
fn in_a_pocket(
    pockets: &[Pocket],
    at: Point3,
    (from, tol): (Point3, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let within = |p: &Pocket| p.walls.iter().all(|w| w.n.dot(at - from) >= w.h - tol);
    let one = |a: &Wall, b: &Wall| (a.n - b.n).length() <= SMOOTH && (a.h - b.h).abs() <= tol;
    for p in pockets {
        spend(budget, cx.stop, p.walls.len())?;
        if !within(p) {
            continue;
        }
        let mut ends = false;
        for q in pockets {
            spend(budget, cx.stop, p.walls.len() * q.walls.len())?;
            if within(q) || !(p.walls.iter()).any(|a| q.walls.iter().any(|b| one(a, b))) {
                continue;
            }
            let zone = (from, tol);
            if Pocket::before(&p.walls, &q.corners, zone, budget, cx)?
                && Pocket::before(&q.walls, &p.corners, zone, budget, cx)?
            {
                ends = true;
                break;
            }
        }
        if !ends {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether all corners of the face `f`, which lies at `at` and looks against `n`, are on one of the `walls`.
fn on_a_wall(
    walls: &Walls,
    f: Face<'_>,
    (at, n): (Point3, Vec3),
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let arm = at - walls.from;
    let (h, off) = (n.dot(arm), 2.0 * tol + TURNED * arm.length());
    let first = walls.all.partition_point(|w| w.h < h - off);
    for &Wall { n: m, h: wall, .. } in walls.all.iter().skip(first) {
        spend(budget, cx.stop, 1)?;
        if wall > h + off {
            break;
        }
        if (m - n).length() > TURNED {
            continue;
        }
        let mut on = true;
        for u in f.uses() {
            spend(budget, cx.stop, 1)?;
            on = (m.dot(u.start().point() - walls.from) - wall).abs() <= tol;
            if !on {
                break;
            }
        }
        if on {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the face `f` of a shell is a piece of a face of `outer`, the body it was made of: it has the name of one
/// and a corner that one has, or a point within it is on the body's boundary. Where neither can be read it counts as one.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`]; a defect of a read.
fn of_body(
    f: Face<'_>,
    outer: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let tol = outer.resolution().zone().mm();
    if let Some(was) = outer.face(f.id())
        && let Some(u) = f.uses().next()
    {
        for v in was.uses() {
            spend(budget, cx.stop, 1)?;
            if (v.start().point() - u.start().point()).length() <= tol {
                return Ok(true);
            }
        }
    }
    let look = |n: u64| spend(budget, cx.stop, usize::try_from(n).unwrap_or(usize::MAX));
    let Some(at) = f.inner_point_by(look)? else {
        return Ok(true);
    };
    let at = classify_point_under(outer, at, cx.settings.proofs, budget, cx.stop);
    Ok(!matches!(or_none(at)?, Some(PointClass::In(_))))
}

/// The value read, `None` where the read is refused: a stop, a spent budget and a defect end the look.
fn or_none<T>(x: Result<T, BodyqError>) -> Result<Option<T>, OffsetError> {
    match x {
        Ok(x) => Ok(Some(x)),
        Err(e) => match e.kind() {
            ErrorKind::Exhausted => Err(OffsetError::Exhausted),
            ErrorKind::Cancelled => Err(OffsetError::Stopped),
            ErrorKind::Defect => Err(OffsetError::Defect(OffsetDefect::Query(e))),
            _ => Ok(None),
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;

    fn block(at: Point3, size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let on = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&on, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    }

    /// A block 20 x 20 x 10 at `at`, its faces but the top to go in by 1, and a shell of it with one wall `beyond` too thick.
    fn shelled(at: Point3, beyond: f64, cx: &mut Cx<'_>) -> (Brep, Vec<(FaceId, Length)>, Brep) {
        let body = block(at, [20.0, 20.0, 10.0], cx);
        let walls = body.faces().filter(|f| {
            let (_, n) = scx_local::flat_face(*f, 1e-7).unwrap();
            n.dot(Vec3::Z) < 0.5
        });
        let asks: Vec<_> = walls.map(|f| (f.id(), Length::from_mm(-1.0))).collect();
        assert_eq!(asks.len(), 5);
        let low = at + Vec3::new(1.0 + beyond, 1.0, 1.0);
        let hollow = block(low, [18.0 - beyond, 18.0, 12.0], cx);
        let made = boolean(&body, &hollow, BooleanOp::Subtract, cx).unwrap();
        (body, asks, made.body)
    }

    fn told(
        (body, asks, made): &(Brep, Vec<(FaceId, Length)>, Brep),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, OffsetError> {
        let walls = moved(body, asks, budget, cx)?.unwrap();
        misplaced(&walls, body, made, budget, cx)
    }

    /// A wall too thick or too thin by more than ten times the resolution is told: near the origin and far from it,
    /// whichever face is asked first, and with the faces handed over as splines.
    #[test]
    fn a_wall_too_thick_or_too_thin_is_told() {
        let doc = Document::default();
        let plain = &mut PlainCx::new();
        let cx = &mut plain.cx(&doc);
        for at in [Point3::ORIGIN, Point3::new(-3000.0, 500.0, 70.0)] {
            for (beyond, off) in [
                (0.0, false),
                (0.9e-4, false),
                (1.1e-4, true),
                (-1.1e-4, true),
                (-0.9e-4, false),
                (0.5, true),
                (-0.5, true),
            ] {
                let (body, mut asks, made) = shelled(at, beyond, cx);
                for _ in 0..asks.len() {
                    asks.rotate_left(1);
                    let case = (body.clone(), asks.clone(), made.clone());
                    let found = told(&case, &mut Budget::unlimited(), cx).unwrap();
                    assert_eq!(found, off, "{beyond} at {at:?}");
                }
                let net = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
                let case = (net(&body), asks, net(&made));
                let found = told(&case, &mut Budget::unlimited(), cx).unwrap();
                assert_eq!(found, off, "{beyond} at {at:?}, splines");
            }
        }
    }

    /// A step asked open: the hollow ends on its plane under the higher part too, and below that plane it ends where nothing
    /// asks for it.
    #[test]
    fn a_hollow_ends_on_the_plane_of_an_open_step() {
        let doc = Document::default();
        let plain = &mut PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let low = block(Point3::ORIGIN, [30.0, 20.0, 10.0], cx);
        let high = block(Point3::new(0.0, 0.0, 10.0), [12.0, 20.0, 1.5], cx);
        let body = boolean(&low, &high, BooleanOp::Union, cx).unwrap().body;
        let step = |f: &Face<'_>| {
            let (at, n) = scx_local::flat_face(*f, 1e-7).unwrap();
            n.dot(Vec3::Z) > 0.5 && (at.z - 10.0).abs() < 1e-9
        };
        let walls = body.faces().filter(|f| !step(f));
        let asks: Vec<_> = walls.map(|f| (f.id(), Length::from_mm(-2.0))).collect();
        assert_eq!(asks.len(), body.faces().len() - 1);
        for (top, off) in [(10.0, false), (9.0, true)] {
            // under the higher part up to `top`, and out at the step
            let under = block(Point3::new(2.0, 2.0, 2.0), [14.0, 16.0, top - 2.0], cx);
            let out = block(Point3::new(14.0, 2.0, 2.0), [14.0, 16.0, 12.0], cx);
            let made = boolean(&body, &under, BooleanOp::Subtract, cx).unwrap();
            let made = boolean(&made.body, &out, BooleanOp::Subtract, cx).unwrap();
            let case = (body.clone(), asks.clone(), made.body);
            let found = told(&case, &mut Budget::unlimited(), cx).unwrap();
            assert_eq!(found, off, "{top}");
        }
    }

    /// The look is on the caller's work: what it takes is enough, and with any grant below it ends out of work. A stop set
    /// before ends it at once.
    #[test]
    fn the_look_for_walls_is_paid_for() {
        let doc = Document::default();
        let plain = &mut PlainCx::new();
        let ask = |case: &(Brep, Vec<(FaceId, Length)>, Brep), grant: u64, stop: &Stop| {
            let (settings, mut scratch) = (Settings::new(), Scratch::new());
            let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let mut budget = Budget::new(grant);
            let found = told(case, &mut budget, &cx);
            (found, budget.used())
        };
        for (beyond, off) in [(0.0, false), (0.5, true)] {
            let case = shelled(Point3::ORIGIN, beyond, &mut plain.cx(&doc));
            let go = Stop::new();
            let (found, whole) = ask(&case, u64::MAX, &go);
            assert_eq!(found.unwrap(), off);
            assert_eq!(ask(&case, whole, &go).0.unwrap(), off);
            for grant in 0..whole {
                let e = ask(&case, grant, &go).0.unwrap_err();
                assert!(matches!(e, OffsetError::Exhausted), "{grant}: {e:?}");
            }
            let halt = Stop::new();
            halt.set();
            assert!(matches!(
                ask(&case, whole, &halt),
                (Err(OffsetError::Stopped), 0)
            ));
        }
    }
}
