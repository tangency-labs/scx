// Written for solidcorex. Apache-2.0.
//! A replacement whose crossings the caller reads itself, and the flat faces in it that go past
//! the end of an edge (row PF11250).

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanError, BooleanRefusal};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId, Vertex};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::{Expansion, cross3, difference3, dot3, vec3};
use scx_num::interval::Ivl;
use scx_num::tol::zone_reach_3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{MoveRefusal, Moved, Sweep, settled, something_left};
use crate::error::{LocalError, LocalRefusal};
use crate::replace::{Replaced, once_each};
use crate::swept::{Apart, Search, Swept};
use crate::told::Since;

/// [`replace_faces`](crate::replace_faces), for a caller that reads the result's crossings itself
/// (`scx-offset`'s direct edit), as [`move_faces_unread`](super::move_faces_unread) is of a
/// motion. The replacement keeps every edge, so a flat face put past the far end of an edge it
/// stands on (the wall a bevel ends on, where a step beside it is higher) leaves that edge nowhere
/// to run: it closes on nothing, or runs on to where two planes a hair off parallel meet. Such a
/// face takes the space it sweeps instead, tilted or not, as one moved or turned there does (row
/// PF11250, [`passes_an_end`]). Any other is the replacement's, with what
/// [`move_faces_unread`](super::move_faces_unread) puts right after it.
///
/// The space is given up for the replacement in two cases only: it was not made, or it does not
/// represent the move ([`not_the_move`]). Whatever else is found on the way there is the answer.
///
/// The reading, the space and the replacement share one budget, and the work of all of them is
/// in the report, or noted in the scratch where the edit fails.
///
/// perf: the far ends of the edges the faces stand on are read for every replacement, one unit a
/// face, a use, an edge, a side and a face asked at a far end; one past such an end pays the space and a Boolean.
///
/// # Errors
///
/// As [`replace_faces`](crate::replace_faces), and [`MoveRefusal::NoSolid`] where nothing is left;
/// of a face past an end also the space's refusals ([`MoveRefusal::Separates`],
/// [`MoveRefusal::Touches`], [`MoveRefusal::SweepsOverlap`]) and [`LocalError::Boolean`].
pub fn replace_faces_unread(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let once = once_each(with)?;
    let with = once.as_deref().unwrap_or(with);
    let (began, since) = (Since::of(cx), cx.scratch.unreported());
    let mut budget = cx.budget();
    let mut made = on_budget(body, with, &mut budget, cx);
    // Every step's work is on the budget: it is counted there, once, on either way out.
    cx.scratch.take_unreported(since);
    match &mut made {
        Ok(done) => done.report.work = budget.used(),
        Err(_) => cx.scratch.note_unreported(budget.used()),
    }
    drop(budget);
    began.settled(made.map_err(|e| began.named(e, cx))?, cx)
}

/// [`replace_faces_unread`] on `budget`.
fn on_budget(
    body: &Brep,
    with: &[(FaceId, Surface)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    let faces: Vec<FaceId> = with.iter().map(|w| w.0).collect();
    let mut clear = false;
    if passes_an_end(body, with, budget, cx.stop)? {
        let swept = step(
            budget,
            cx,
            |cx| {
                let mut search = Search::new(cx.budget());
                crate::swept::read_through(body, with, Apart::Left, &mut search, cx)
            },
            |swept| match swept {
                Swept::Made(done) => done.report.work,
                Swept::Clear | Swept::Unread => 0,
            },
        );
        match swept {
            Ok(Swept::Made(done)) => {
                something_left(&done.body, &faces)?;
                return Ok(*done);
            }
            Ok(Swept::Clear) => clear = true,
            Ok(Swept::Unread) => {}
            Err(e) if not_the_move(&e) => {}
            Err(e) => return Err(e),
        }
    }
    let mut done: Done<Replaced> = step(
        budget,
        cx,
        |cx| crate::replace::replace_faces(body, with, cx),
        |done| done.report.work,
    )?;
    // Paid: what follows reports its own work alone.
    done.report.work = 0;
    step(
        budget,
        cx,
        |cx| settled(body, &faces, done.kind(), Sweep::Unread, clear, cx),
        |done| done.report.work,
    )
}

/// Whether the space's error says that the space does not represent the move, and nothing of the
/// body the move makes. [`MoveRefusal::PassesEnd`]: it leaves a step standing over the end of a
/// hole or at the foot of a wall, where the wall itself runs on in the replacement.
/// [`BooleanRefusal::ChainCutTwice`]: its corners lie so near the body's that what is between them
/// is a sliver no body holds, so it can't be added or cut. Each other error is evidence the
/// replacement's success would not take back (a body in pieces, one that touches itself, nothing
/// left, crossed loops, a Boolean's defect), or the stop or the spent budget.
const fn not_the_move(e: &LocalError) -> bool {
    matches!(
        e,
        LocalError::Refused(LocalRefusal::Move(MoveRefusal::PassesEnd { .. }))
            | LocalError::Boolean(BooleanError::Refused(BooleanRefusal::ChainCutTwice { .. }))
    )
}

/// Runs `op` on what `budget` has left and charges it all the work done: what its constructors
/// charged, or what `reported` reads of its result and what it noted as in no report, where that
/// is more.
///
/// # Errors
///
/// `op`'s, and the budget spent: no step succeeds past it.
pub(super) fn step<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    op: impl FnOnce(&mut Cx<'_>) -> Result<T, LocalError>,
    reported: impl FnOnce(&T) -> u64,
) -> Result<T, LocalError> {
    let (used, lost) = (budget.used(), cx.scratch.unreported());
    let made = cx.metered(budget, op);
    let told = cx
        .scratch
        .unreported()
        .saturating_sub(lost)
        .saturating_add(made.as_ref().map_or(0, reported));
    let charged = budget.used().saturating_sub(used);
    let spent = budget.charge(told.saturating_sub(charged));
    let made = made?;
    spent.map_err(CurveError::from)?;
    Ok(made)
}

/// Asks the stop and charges one unit.
pub(super) fn pay(budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(budget.charge(1).map_err(CurveError::from)?)
}

/// Whether one of the flat faces `with` goes past the far end of an edge that ends on it: that
/// end is left on the side of the new plane the near one is on, and is nearer to it. An end on
/// another face of `with`, or of an edge on one, is read where it stands and where the move puts it
/// ([`Picks::carried`]). An end left within the zone of the new plane is landed on, which is no
/// pass: with one of those the whole edit is the replacement's to make or name.
///
/// Every height is enclosed from its exact sum, so the point a plane is stored at decides nothing;
/// one that may be within the zone counts as landed on, and one not surely nearer as not passed.
///
/// # Errors
///
/// The stop, or the budget spent.
fn passes_an_end(
    body: &Brep,
    with: &[(FaceId, Surface)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let zone = body.resolution().zone();
    let Some(picks) = Picks::read(body, with, budget, stop)? else {
        return Ok(false);
    };
    let mut passed = false;
    for (f, _) in with {
        let (Some(face), Some(&to)) = (body.face(*f), picks.to.get(f)) else {
            return Ok(false);
        };
        let over = |p: Point3| Expansion::height(to.0, to.1, p);
        let mut read = BTreeSet::new();
        let mut stars = BTreeMap::new();
        for near in face.uses().map(scx_brep::Use::start) {
            pay(budget, stop)?;
            if !read.insert(near.id()) {
                continue;
            }
            let from = over(near.point());
            let below = from.hi < 0.0;
            let side = |h: Ivl| if below { -h } else { h };
            for e in near.edges() {
                pay(budget, stop)?;
                let mut sides = Vec::with_capacity(2);
                for fin in e.fins() {
                    pay(budget, stop)?;
                    sides.push(fin.face);
                }
                if sides.contains(f) {
                    continue;
                }
                let far = if e.start().id() == near.id() {
                    e.end()
                } else {
                    e.start()
                };
                let mut left = side(over(far.point()));
                if far.id() == near.id() || left.hi >= side(from).lo {
                    continue;
                }
                if with.len() > 1 {
                    let star = match stars.entry(far.id()) {
                        Entry::Occupied(star) => star.into_mut(),
                        Entry::Vacant(at) => at.insert(picks.star(*f, far, budget, stop)?),
                    };
                    let there =
                        picks.carried((*f, to, below), &sides, star, far.point(), budget, stop)?;
                    if let Some(there) = there {
                        // The faces take their spaces one after another, so an end carried off is
                        // also passed, or landed on, where it stands: there as a Boolean tells two
                        // places apart, or the space would leave what is between them.
                        let at = far.point();
                        let size = at.x.abs().max(at.y.abs()).max(at.z.abs());
                        if left.mig() <= zone_reach_3d(zone, size).mm() {
                            return Ok(false);
                        }
                        passed |= left.lo > 0.0;
                        left = there;
                    }
                }
                if left.mig() <= zone.mm() {
                    return Ok(false);
                }
                passed |= left.lo > 0.0;
            }
        }
    }
    Ok(passed)
}

/// A plane: a point on it and its normal.
type Flat = (Point3, Vec3);

fn flat(s: &Surface) -> Option<Flat> {
    match s {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec())),
        _ => None,
    }
}

/// The faces at the end of an edge.
struct Star {
    all: Vec<FaceId>,
    /// Those of them the edit moves, without the one the edge leaves.
    moved: Vec<FaceId>,
}

/// The faces an edit moves, each with its new plane.
struct Picks<'a> {
    body: &'a Brep,
    to: BTreeMap<FaceId, Flat>,
}

impl<'a> Picks<'a> {
    /// The faces of `with`, one unit each; `None` where one is not flat, before or after.
    fn read(
        body: &'a Brep,
        with: &[(FaceId, Surface)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LocalError> {
        let mut to = BTreeMap::new();
        for (f, new) in with {
            pay(budget, stop)?;
            let old = body.face(*f).and_then(|old| flat(old.surface()));
            let (Some(_), Some(new)) = (old, flat(new)) else {
                return Ok(None);
            };
            to.insert(*f, new);
        }
        Ok(Some(Self { body, to }))
    }

    /// The plane face `g` ends on, where it is flat.
    fn plane(&self, g: FaceId) -> Option<Flat> {
        let stays = || self.body.face(g).and_then(|g| flat(g.surface()));
        self.to.get(&g).copied().or_else(stays)
    }

    /// The faces at `far`, one unit an edge and a side read.
    fn star(
        &self,
        f: FaceId,
        far: Vertex<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Star, LocalError> {
        let mut all = BTreeSet::new();
        for e in far.edges() {
            pay(budget, stop)?;
            for fin in e.fins() {
                pay(budget, stop)?;
                all.insert(fin.face);
            }
        }
        let moves = |g: &FaceId| *g != f && self.to.contains_key(g);
        let moved = all.iter().copied().filter(moves).collect();
        let all = all.into_iter().collect();
        Ok(Star { all, moved })
    }

    /// How far over the new plane `to` of `f` (under it for `below`, the side the near end is on)
    /// the edge between the two flat faces `sides` ends once the faces are moved: for each flat face of the `star` at its end `far` where the three planes
    /// meet, the first of these it comes to. Only where one of the three other than `f` moves;
    /// `None` where none does, or they do not meet in a point. One unit a face asked.
    fn carried(
        &self,
        (f, to, below): (FaceId, Flat, bool),
        sides: &[FaceId],
        star: &Star,
        far: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Ivl>, LocalError> {
        let &[a, b] = sides else {
            return Ok(None);
        };
        // With both sides standing only a face that moves carries the end off.
        let asked = if self.to.contains_key(&a) || self.to.contains_key(&b) {
            &star.all
        } else {
            &star.moved
        };
        let (Some(on), Some(by)) = (self.plane(a), self.plane(b)) else {
            return Ok(None);
        };
        let mut first: Option<Ivl> = None;
        for &g in asked {
            pay(budget, stop)?;
            if [a, b, f].contains(&g) {
                continue;
            }
            let there = self
                .plane(g)
                .and_then(|c| height_of_meet(to, [on, by, c], far))
                .map(|h| if below { -h } else { h });
            first = match (first, there) {
                (Some(x), Some(y)) => Some(Ivl::new(x.lo.max(y.lo), x.hi.max(y.hi))),
                (x, y) => x.or(y),
            };
        }
        Ok(first)
    }
}

/// How far over the plane `to` the point on three planes stands, enclosed from exact sums taken
/// from `near`; `None` where the planes have no one point or it has no finite height.
fn height_of_meet(to: Flat, planes: [Flat; 3], near: Point3) -> Option<Ivl> {
    let [a, b, c] = planes.map(|(_, n)| vec3(n));
    let n = vec3(to.1);
    let across = [cross3(&b, &c), cross3(&c, &a), cross3(&a, &b)];
    let det = dot3(&a, across.first()?);
    if det.sign() == 0 {
        return None;
    }
    let mut up = dot3(&difference3(near, to.0), &n).mul(&det);
    for ((o, m), x) in planes.iter().zip(&across) {
        let rise = dot3(&difference3(*o, near), &vec3(*m));
        up = up.add(&rise.mul(&dot3(x, &n)));
    }
    let h = up.enclosure() / det.enclosure() / dot3(&n, &n).enclosure().sqrt();
    h.is_finite().then_some(h)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, Face};
    use scx_num::error::ErrorKind;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::Plane;

    use super::*;

    fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&at, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    }

    fn end_of(b: &Brep) -> FaceId {
        let end = |f: &Face<'_>| f.outward_flat().is_some_and(|(_, n)| n.x > 0.999);
        b.faces().find(end).unwrap().id()
    }

    /// The plane through (c, 0, 0) across x, tilted by `ty` over y and by `tz` over z.
    fn plane(c: f64, ty: f64, tz: f64) -> Surface {
        let n = Vec3::new(1.0, ty, tz).normalized().unwrap().as_vec();
        let at = Frame::new(Point3::new(c, 0.0, 0.0), n, n.cross(Vec3::Y)).unwrap();
        Surface::Plane(Plane::new(at))
    }

    /// A block of 20 about the origin, its end at x = 10 bevelled along x + z = 19, with a pocket
    /// from x = 8.5 out through the end and from y = 5 out through the side, 7 to 9.5 high.
    fn pocketed(cx: &mut Cx<'_>) -> Brep {
        let whole = block([-10.0; 3], [20.0; 3], cx);
        let (out, up) = (Vec3::new(1.0, 0.0, 1.0), Vec3::new(-1.0, 0.0, 1.0));
        let far = 100.0 * std::f64::consts::FRAC_1_SQRT_2;
        let at = Frame::new(Point3::new(10.0 + far, 100.0, 9.0 - far), out, up).unwrap();
        let bevel = scx_make::block(&at, [Length::from_mm(200.0); 3], cx)
            .unwrap()
            .body;
        let pocket = block([8.5, 5.0, 7.0], [20.0, 10.0, 2.5], cx);
        let b = boolean(&whole, &bevel, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let b = boolean(&b, &pocket, BooleanOp::Subtract, cx).unwrap().body;
        b.compact().0
    }

    /// The reading pays where it finds nothing: the face and, at each of its 4 corners, the use,
    /// the 3 edges and their 6 sides.
    #[test]
    fn a_miss_is_paid_and_polled() {
        let doc = Document::default();
        let b = block([0.0; 3], [10.0; 3], &mut PlainCx::new().cx(&doc));
        let with = [(end_of(&b), plane(5.0, 0.0, 0.0))];
        let read = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = passes_an_end(&b, &with, &mut budget, stop);
            (got.map_err(|e| e.kind()), budget.used())
        };
        assert_eq!(read(41, &Stop::new()), (Ok(false), 41));
        assert_eq!(read(40, &Stop::new()), (Err(ErrorKind::Exhausted), 41));
        let stop = Stop::new();
        stop.set();
        assert_eq!(read(41, &stop), (Err(ErrorKind::Cancelled), 0));
    }

    /// The plane x + y = c, stored at (`x`, c - `x`, 0).
    fn slanted(c: f64, x: f64) -> Surface {
        let n = Vec3::new(1.0, 1.0, 0.0).normalized().unwrap().as_vec();
        let at = Frame::new(Point3::new(x, c - x, 0.0), n, n.cross(Vec3::Y)).unwrap();
        Surface::Plane(Plane::new(at))
    }

    /// One plane stored at two points, 2^30 apart: 9.947e-6 off the end at (0, 10, 0), which is
    /// landed on from either; and a plane 1.2e-5 off, passed from either.
    #[test]
    fn where_a_plane_is_stored_decides_nothing() {
        let doc = Document::default();
        let b = block([0.0; 3], [10.0; 3], &mut PlainCx::new().cx(&doc));
        let u = 1.0 / 4_194_304.0;
        let read = |c: f64, x: f64| {
            assert!(x + (c - x) == c, "one plane");
            let with = [(end_of(&b), slanted(c, x))];
            passes_an_end(&b, &with, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        let far = 1_073_741_824.0 + u;
        let near = 10.0 - 59.0 * u;
        assert_eq!([read(near, near), read(near, far)], [false; 2]);
        let past = 10.0 - 72.0 * u;
        assert_eq!([read(past, past), read(past, far)], [true; 2]);
    }

    /// The end where three planes meet, read over a fourth: one height from planes stored near and
    /// from the same ones stored 2^30 off along themselves.
    #[test]
    fn a_carried_end_is_read_the_same_from_far_origins() {
        let n = Vec3::new(1.0, 1.0, 0.0).normalized().unwrap().as_vec();
        let (u, k) = (1.0 / 4_194_304.0, 1_073_741_824.0);
        let height = |x: f64| {
            let slant = |c: f64| (Point3::new(x, c - x, 0.0), n);
            let planes = [
                slant(10.0),
                (Point3::new(0.0, 0.0, x), Vec3::X),
                (Point3::new(x, x, 3.0), Vec3::Z),
            ];
            height_of_meet(slant(10.0 - 59.0 * u), planes, Point3::new(0.0, 9.0, 3.0)).unwrap()
        };
        let (near, far) = (height(0.0), height(k + u));
        assert_eq!((near.lo, near.hi), (far.lo, far.hi));
        let want = 59.0 * u * std::f64::consts::FRAC_1_SQRT_2;
        assert!((near.lo - want).abs() < 1e-18 && near.hi < 1e-5, "{near:?}");
    }

    /// The whole reading of `with` and its cost, and that each unit of it is asked of the budget.
    fn cost(b: &Brep, with: &[(FaceId, Surface)]) -> (bool, u64) {
        let mut budget = Budget::unlimited();
        let got = passes_an_end(b, with, &mut budget, &Stop::new()).unwrap();
        let all = budget.used();
        for limit in (0..all).step_by(1 + usize::try_from(all / 500).unwrap()) {
            let mut budget = Budget::new(limit);
            let e = passes_an_end(b, with, &mut budget, &Stop::new()).unwrap_err();
            let end = (e.kind(), budget.used());
            assert_eq!(end, (ErrorKind::Exhausted, limit + 1));
        }
        assert!(passes_an_end(b, with, &mut Budget::new(all), &Stop::new()).is_ok());
        (got, all)
    }

    /// Ends of blocks apart, all moved at once: what one costs does not grow with the others.
    #[test]
    fn unrelated_picks_cost_no_more_each() {
        let doc = Document::default();
        let row = |k: u32| {
            let (mut set, mut b) = (PlainCx::new(), None);
            let cx = &mut set.cx(&doc);
            for i in 0..k {
                let one = block([0.0, 20.0 * f64::from(i), 0.0], [10.0; 3], cx);
                b = Some(match b {
                    None => one,
                    Some(b) => boolean(&b, &one, BooleanOp::Union, cx).unwrap().body,
                });
            }
            let b = b.unwrap();
            let end = |f: &Face<'_>| f.outward_flat().is_some_and(|(_, n)| n.x > 0.999);
            let with: Vec<_> = b
                .faces()
                .filter(end)
                .map(|f| (f.id(), plane(5.0, 0.0, 0.0)))
                .collect();
            assert_eq!(with.len(), k as usize);
            cost(&b, &with)
        };
        let ((_, two), (_, four), (_, sixteen)) = (row(2), row(4), row(16));
        // 41 a face as alone, and the 3 edges with 6 sides at each of the 4 far ends.
        assert_eq!([two, four, sixteen], [2 * 77, 4 * 77, 16 * 77]);
    }

    /// The base of a pyramid moved with one of its sides: every edge from the base ends at the
    /// apex, whose faces are read once, and each edge pays for those it asks.
    #[test]
    fn a_shared_far_end_is_read_once() {
        let doc = Document::default();
        let sides = 12_u32;
        let mut corners = vec![Point3::new(0.0, 0.0, 10.0)];
        for i in 0..sides {
            let t = f64::from(i) * std::f64::consts::TAU / f64::from(sides);
            let (x, y) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
            corners.push(Point3::new(10.0 * x, 10.0 * y, 0.0));
        }
        let n = corners.len() - 1;
        let mut rings: Vec<Vec<usize>> = (1..=n).map(|i| vec![0, i, i % n + 1]).collect();
        rings.push((1..=n).rev().collect());
        let b = scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let base = b
            .faces()
            .find(|f| f.outward_flat().is_some_and(|(_, n)| n.z < -0.999))
            .unwrap();
        let side = b.faces().find(|f| f.id() != base.id()).unwrap();
        let up = |f: &Face<'_>, by: Vec3| {
            let by = scx_num::math::Affine::translation(by);
            (f.id(), f.surface().transformed(&by).unwrap().0)
        };
        let base = up(&base, Vec3::Z);
        let alone = cost(&b, std::slice::from_ref(&base)).1;
        // The base: a face, and at each corner a use, 3 edges and 6 sides.
        assert_eq!(alone, 1 + 12 * 10);
        let with = [
            base.clone(),
            up(&side, side.outward_flat().unwrap().1 * -0.1),
        ];
        let picks = Picks::read(&b, &with, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        let apex = b.vertices().find(|v| v.point().z > 9.0).unwrap();
        let mut budget = Budget::unlimited();
        let star = picks.star(base.0, apex, &mut budget, &Stop::new()).unwrap();
        assert_eq!((star.all.len(), star.moved.len()), (12, 1));
        assert_eq!(budget.used(), 12 * 3);
        // The two faces. The base's reading, the apex once, one face asked by each of the 10 edges
        // off the moved side and all 12 by each of the 2 on it. The side's: at the apex a use and
        // 12 edges of 2 sides, at its other corners as the base's; the 10 corners off it once,
        // which ask for the base alone; and the base's two edges beside it, for 3 faces each.
        let by_base = 120 + 36 + 10 + 2 * 12;
        let by_side = 37 + 2 * 10 + 10 * 9 + 10 + 2 * 3;
        assert_eq!(cost(&b, &with), (false, 2 + by_base + by_side));
        // A stop is asked for at a face asked, too.
        let stop = Stop::new();
        stop.set();
        let to = flat(&base.1).unwrap();
        let mut budget = Budget::unlimited();
        let sides = [star.all[0], star.all[1]];
        let at = (base.0, to, false);
        let e = picks
            .carried(at, &sides, &star, apex.point(), &mut budget, &stop)
            .unwrap_err();
        assert_eq!((e.kind(), budget.used()), (ErrorKind::Cancelled, 0));
        let e = picks.star(base.0, apex, &mut budget, &stop).err().unwrap();
        assert_eq!((e.kind(), budget.used()), (ErrorKind::Cancelled, 0));
    }

    /// The end tilted in past the bevel's far rail: its space leaves a step over the pocket's end,
    /// so the replacement makes the body, on what the reading and the space left of one budget.
    #[test]
    fn one_budget_pays_the_reading_the_space_and_the_replacement() {
        let doc = Document::default();
        let b = pocketed(&mut PlainCx::new().cx(&doc));
        let with = [(end_of(&b), plane(9.001, -0.05, 0.0))];
        let space = |set: &mut PlainCx| {
            let cx = &mut set.cx(&doc);
            let mut search = Search::new(cx.budget());
            let e = crate::swept::read_through::<Moved>(&b, &with, Apart::Left, &mut search, cx);
            assert!(e.is_err_and(|e| not_the_move(&e)));
        };
        let alone = |set: &mut PlainCx| {
            crate::replace::replace_faces(&b, &with, &mut set.cx(&doc)).map(|d| d.report.work)
        };
        let whole = |set: &mut PlainCx| {
            replace_faces_unread(&b, &with, &mut set.cx(&doc)).map(|d| d.report.work)
        };
        // The space's own Boolean is paid though the space is refused after it.
        let mut set = PlainCx::new();
        space(&mut set);
        let swept = set.cx(&doc).scratch.unreported();
        let replaced = alone(&mut PlainCx::new()).unwrap();
        let mut set = PlainCx::new();
        let all = whole(&mut set).unwrap();
        assert_eq!(set.cx(&doc).scratch.unreported(), 0);
        assert!(
            swept > 0 && all > swept + replaced,
            "{swept} {replaced} {all}"
        );
        // Enough for either, and for both one unit short.
        let either = swept.max(replaced);
        space(&mut PlainCx::with_budget(either));
        assert!(alone(&mut PlainCx::with_budget(either)).is_ok());
        for limit in [either, swept + replaced, all - 1] {
            let mut set = PlainCx::with_budget(limit);
            let e = whole(&mut set).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
            assert!(set.cx(&doc).scratch.unreported() >= swept, "{limit}");
        }
        assert_eq!(whole(&mut PlainCx::with_budget(all)).unwrap(), all);
    }

    /// A Boolean's defect on the way to the space is the answer, not the name the replacement
    /// would then give.
    #[test]
    fn a_defect_in_the_space_is_the_answer() {
        let doc = Document::default();
        let b = pocketed(&mut PlainCx::new().cx(&doc));
        let with = [(end_of(&b), plane(8.99999, 0.0, 1e-9))];
        let mut own = PlainCx::new();
        let cx = &mut own.cx(&doc);
        let mut search = Search::new(cx.budget());
        let space = crate::swept::read_through::<Moved>(&b, &with, Apart::Left, &mut search, cx);
        let Err(space) = space else {
            unreachable!("the space is made: this needs another edit whose Boolean fails");
        };
        assert_eq!(space.kind(), ErrorKind::Defect, "{space:?}");
        let mut set = PlainCx::new();
        let e = replace_faces_unread(&b, &with, &mut set.cx(&doc)).unwrap_err();
        assert_eq!(e, space);
        assert!(set.cx(&doc).scratch.unreported() > 0);
    }

    /// Only the two that say nothing of the body are given up for the replacement.
    #[test]
    fn what_the_space_finds_wrong_is_not_given_up() {
        let faces = || vec![FaceId::from_raw(0)];
        assert!(not_the_move(
            &MoveRefusal::PassesEnd { faces: faces() }.into()
        ));
        for found in [
            MoveRefusal::Separates { faces: faces() }.into(),
            MoveRefusal::Touches { faces: faces() }.into(),
            MoveRefusal::SweepsOverlap { faces: faces() }.into(),
            LocalError::Stopped,
            LocalError::Boolean(BooleanError::Exhausted { limit: 1 }),
        ] {
            assert!(!not_the_move(&found), "{found:?}");
        }
    }
}
