// Written for solidcorex. Apache-2.0.
//! The flat faces a closure's new rail may eat into (row `PF11984`): a hole that widens or an
//! outline that shrinks, so that the rail may run into the face's other loops, or out over them (a
//! boss's chamfer run down past the sides of the plate it stands on).
//!
//! [`eats_flat`] marks such a face while the closure is planned, unless the new rail is shown to
//! leave it more than it had. The region a marked face bounds is read once the body is made
//! ([`bounds_region`]): the heal stands only where that is shown to be one, and an outline that
//! cannot be read is told from one whose loops cross ([`Bounds`]).
//!
//! A gap that closes to an edge or a point moves a flat's corner instead (row `PF13934`: the rounds
//! of a post that stands on a band, whose sharp corner lies past the band's rounded one).
//! [`near_outlines`] marks the flats where such a change, whatever closure made it, comes near
//! another edge of the same face ([`Plan::near`]); they are read the same way.

use std::collections::BTreeSet;

use scx_algo::box_tree::BoxTree;
use scx_brep::{Brep, Changes, EdgeShape, FaceId};
use scx_check::CheckError;
use scx_curve::{Curve, CurveError};
use scx_num::budget::Exhausted;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Drawn, PlanarError, Region};
use scx_surface::Surface;

use super::{Bound, Held, Ins, LoopEdit, Plan, edges_box, exact, growth, nth, pay};
use crate::error::{LocalDefect, LocalError};
use crate::loops::{flat_net, paid_region_loops, plane_frame, plane_point};
use crate::replace::{Work, absent};

/// What a flat face's loops are shown to be ([`bounds_region`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Bounds {
    /// They bound a region.
    Region,
    /// Two of them cross, or come within the resolution of each other, or one lies outside
    /// another.
    Crossed,
    /// They touch at a point, or one of them passes a point twice, and no more is wrong
    /// ([`loops_cross`] says whether the change is to blame).
    Pinched,
    /// Not decided: the face is no flat one, an edge is of a kind the reading does not take, or
    /// the plane's own check does not settle it.
    Unread,
}

/// A point where a flat face's loops touch ([`Bounds::Pinched`]).
#[derive(Clone, Copy, Debug)]
struct Touch {
    /// In the plane's own frame ([`FlatRead::frame`]).
    at: Point2,
    /// How often the loops pass it.
    times: usize,
}

/// A flat face as [`flat_read`] reads it.
struct FlatRead {
    bounds: Bounds,
    /// The plane's, `None` where the face was not read.
    frame: Option<Frame>,
    /// Where the loops touch; none unless they are [`Bounds::Pinched`].
    touches: Vec<Touch>,
}

/// What the loops of face `f` of `made`, a plane's or a flat net's, are shown to bound: its edges are
/// lines, conics and NURBS edges that are straight, quadratic, or polynomial of a degree a plane
/// segment holds ([`crate::loops::plane_region_loops`]: a recorded body's straight edges are often
/// such curves).
///
/// Paid on the deletion's grant before each loop, use and block of a spline, then for every piece
/// the region is made of; the stop is asked again when that is done.
///
/// # Errors
///
/// The stop and the budget.
pub(super) fn bounds_region(
    work: &mut Work<'_, '_>,
    made: &Brep,
    f: FaceId,
) -> Result<Bounds, LocalError> {
    flat_read(work, made, f).map(|read| read.bounds)
}

/// [`bounds_region`], with the points where the loops touch.
fn flat_read(work: &mut Work<'_, '_>, made: &Brep, f: FaceId) -> Result<FlatRead, LocalError> {
    let unread = FlatRead {
        bounds: Bounds::Unread,
        frame: None,
        touches: Vec::new(),
    };
    let tol = made.resolution().xsect().mm();
    let Some(face) = made.face(f) else {
        return Ok(unread);
    };
    let read = paid_region_loops(face, tol, &mut |units| pay(work, units))?;
    let frame = plane_frame(face).copied();
    let frame = frame.or_else(|| flat_net(face.surface(), tol));
    let (Some(mut loops), Some(frame)) = (read.filter(|l| !l.is_empty()), frame) else {
        return Ok(unread);
    };
    // perf: the region finds its contacts in one call that has no stop of its own
    for lp in &loops {
        pay(work, lp.len())?;
    }
    let outer = loops.remove(0);
    let mut touches = Vec::new();
    let bounds = judged(work, || {
        let drawn = Region::drawn(outer, loops, made.resolution())?;
        drawn
            .region()
            .stands_in(core::slice::from_ref(&frame), 0.0)?;
        touches = touched(&drawn);
        Ok(drawn)
    })?;
    Ok(FlatRead {
        bounds,
        frame: Some(frame),
        touches,
    })
}

/// The points where the loops of `drawn` touch, each loop's two segments there one pass of it.
fn touched(drawn: &Drawn) -> Vec<Touch> {
    let region = drawn.region();
    let own = region.pinches().iter().enumerate().map(|(k, &at)| Touch {
        at,
        times: region.pinch_rays(k).len() / 2,
    });
    let lobes = drawn.joints().iter().map(|j| Touch {
        at: j.at,
        times: j.rays.len() / 2,
    });
    own.chain(lobes).collect()
}

/// What `region` says of the loops it was made of, the stop asked before it is taken: one set while
/// the region was made ends the deletion, whatever came of it.
pub(super) fn judged(
    work: &Work<'_, '_>,
    region: impl FnOnce() -> Result<Drawn, PlanarError>,
) -> Result<Bounds, LocalError> {
    let made = region();
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(match made {
        // A loop that passes a point twice is held in lobes: here it touches itself.
        Ok(d) if d.lobes().is_empty() && d.region().pinches().is_empty() => Bounds::Region,
        Ok(_) => Bounds::Pinched,
        Err(
            PlanarError::Crossing { .. }
            | PlanarError::Touching { .. }
            | PlanarError::HoleOutside { .. }
            | PlanarError::HoleInHole { .. },
        ) => Bounds::Crossed,
        Err(_) => Bounds::Unread,
    })
}

/// Marks the flat face of the rail `b`, `rest` for [`bounds_region`] ([`Plan::rings`]) unless the
/// new rail `curve` is shown to leave it more than it had ([`leaves_more`]).
///
/// The rail is one whole curve, in however many arcs: where a vertex cuts it says nothing of the
/// face.
pub(super) fn eats_flat(
    work: &mut Work<'_, '_>,
    (b, rest): (&Bound, &[Bound]),
    curve: &Curve,
    plan: &mut Plan,
) -> Result<(), LocalError> {
    let body = work.body;
    let face = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
    let flat = match face.surface() {
        Surface::Plane(plane) => plane.frame(),
        // A flat net's normal says nothing of its loops' sense here.
        s @ Surface::Nurbs(net) => {
            pay(work, net.points().points().len())?;
            if flat_net(s, work.tol).is_some() {
                plan.rings.insert(b.face);
            }
            return Ok(());
        }
        _ => return Ok(()),
    };
    let mut old: Option<(&Curve, Sense)> = None;
    for x in std::iter::once(b).chain(rest) {
        pay(work, 1)?;
        let rail = face
            .record()
            .loops
            .get(x.lp)
            .and_then(|l| l.uses.get(x.pos))
            .ok_or(LocalDefect::Boundary)?;
        let edge = body
            .edge(rail.edge)
            .ok_or_else(|| absent(rail.edge.into()))?;
        // One curve and one way round to the last bit: arcs of two that are only near each other
        // bound neither's disc. No other kind is shown clear, so no spline's record is compared.
        let one = match edge.shape() {
            EdgeShape::Curve {
                curve: curve @ (Curve::Circle(_) | Curve::Ellipse(_)),
                ..
            } => Some((curve, rail.sense)),
            _ => None,
        };
        if one.is_none() || old.is_some_and(|o| Some(o) != one) {
            plan.rings.insert(b.face);
            return Ok(());
        }
        old = one;
    }
    if let Curve::Nurbs(n) = curve {
        pay(work, n.points().len())?;
    }
    if !old.is_some_and(|o| leaves_more(flat, o, curve)) {
        plan.rings.insert(b.face);
    }
    Ok(())
}

/// The first of the flats `near` ([`near_outlines`]), by the input's id, whose loops cross on the made
/// body.
pub(super) fn runs_past(
    work: &mut Work<'_, '_>,
    (made, changes): (&Brep, &Changes),
    near: &BTreeSet<FaceId>,
) -> Result<Option<FaceId>, LocalError> {
    let given = work.body;
    let mut kept = None;
    for &n in near {
        pay(work, 1)?;
        let mut stands = vec![n];
        if made.face(n).is_none() {
            // the one it was merged into
            if kept.is_none() {
                kept = Some(changes.faces.kept_index(|k| pay(work, k))?);
            }
            stands = kept.iter().flat_map(|k| k.of(n)).collect();
        }
        for f in stands {
            let was = |work: &mut Work<'_, '_>| {
                let kept = changes.faces.kept_index(|k| pay(work, k))?;
                let mut from = Vec::new();
                for g in given.faces() {
                    pay(work, 1)?;
                    if kept.of(g.id()).any(|to| to == f) {
                        from.push((given, g.id()));
                    }
                }
                Ok(from)
            };
            if loops_cross(work, made, f, was)? {
                return Ok(Some(n));
            }
        }
    }
    Ok(None)
}

/// Whether the loops of the flat face `f` of `made` are shown to cross, to lie outside one another, or to
/// touch where nothing held them together before.
///
/// The plane's own reading ([`bounds_region`]) settles lines, arcs and most splines. Loops that touch at
/// a point and are right otherwise are no crossing where the body has one vertex there that they all
/// pass, or where a face `f` was made of, asked of `was` with its body, had loops that touch there
/// already ([`touch_made`]).
///
/// What the plane's reading does not take, a spline with a span shorter than the resolution or a place
/// more than 1e9 out, is asked of the full check's search over the edges in space. That proves a crossing
/// where it finds one; none found is no proof that there is none, and the body stands as it does where
/// nobody asked.
// perf: PF13934: the pairs of a flat's edges whose boxes meet, only where the plane's reading is open.
pub(super) fn loops_cross<'b>(
    work: &mut Work<'_, '_>,
    made: &Brep,
    f: FaceId,
    was: impl FnOnce(&mut Work<'_, '_>) -> Result<Vec<(&'b Brep, FaceId)>, LocalError>,
) -> Result<bool, LocalError> {
    let read = flat_read(work, made, f)?;
    match read.bounds {
        Bounds::Region => return Ok(false),
        Bounds::Crossed => return Ok(true),
        Bounds::Pinched => return touch_made(work, (made, f), &read, was),
        Bounds::Unread => {}
    }
    let Some(face) = made.face(f) else {
        return Ok(false);
    };
    let (stop, limit) = (work.stop, work.budget.limit());
    let told = |e| match e {
        CheckError::Cancelled => LocalError::Stopped,
        _ => CurveError::Exhausted(Exhausted { limit }).into(),
    };
    Ok(
        scx_check::loops_unnested_paid(face, work.budget, stop).map_err(told)?
            || scx_check::loops_touching(made, face, work.budget, stop)
                .map_err(told)?
                .is_some(),
    )
}

/// Whether the loops of `f` of `made`, `read` as [`Bounds::Pinched`], touch at a point that is no vertex
/// of theirs and where the faces `was` tells of did not touch as often. A corner that comes to stand on
/// an arc is such a point: nothing in the body says that the arc passes it.
///
/// The places are compared in the plane of `f`, so that a flat moved along its normal meanwhile is still
/// known by its own touch. A face of before that is not read had none.
// perf: PF13934: both faces' vertices sorted, only where loops touch.
fn touch_made<'b>(
    work: &mut Work<'_, '_>,
    (made, f): (&Brep, FaceId),
    read: &FlatRead,
    was: impl FnOnce(&mut Work<'_, '_>) -> Result<Vec<(&'b Brep, FaceId)>, LocalError>,
) -> Result<bool, LocalError> {
    let Some(frame) = read.frame else {
        return Ok(true);
    };
    let loose = no_vertex(work, (made, f), &frame, &read.touches)?;
    if loose.is_empty() {
        return Ok(false);
    }
    let mut before = Vec::new();
    for (body, g) in was(work)? {
        let read = flat_read(work, body, g)?;
        let Some(own) = read.frame else { continue };
        for t in no_vertex(work, (body, g), &own, &read.touches)? {
            pay(work, 1)?;
            let at = plane_point(&frame, own.to_world(Point3::new(t.at.x, t.at.y, 0.0)));
            before.push((at, t.times));
        }
    }
    let zone = work.res.zone().mm();
    let before = Places::new(before);
    for t in loose {
        let mut known = false;
        before.near(work, t.at, zone, |&times| known |= times >= t.times)?;
        if !known {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Those of `touches` of the flat face `f` of `body` where its loops do not all pass one vertex.
fn no_vertex(
    work: &mut Work<'_, '_>,
    (body, f): (&Brep, FaceId),
    frame: &Frame,
    touches: &[Touch],
) -> Result<Vec<Touch>, LocalError> {
    let Some(face) = body.face(f).filter(|_| !touches.is_empty()) else {
        return Ok(touches.to_vec());
    };
    let mut starts = Vec::new();
    for u in face.uses() {
        pay(work, 1)?;
        let v = u.start();
        starts.push((plane_point(frame, v.point()), v.id()));
    }
    let (starts, zone) = (Places::new(starts), work.res.zone().mm());
    let mut loose = Vec::new();
    for &t in touches {
        let (mut one, mut alike, mut passes) = (None, true, 0);
        starts.near(work, t.at, zone, |&v| {
            alike &= *one.get_or_insert(v) == v;
            passes += 1;
        })?;
        if !alike || passes < t.times {
            loose.push(t);
        }
    }
    Ok(loose)
}

/// Points of a plane, each with what stands there, in order along x.
struct Places<T>(Vec<(Point2, T)>);

impl<T> Places<T> {
    fn new(mut all: Vec<(Point2, T)>) -> Self {
        all.sort_by(|a, b| a.0.x.total_cmp(&b.0.x));
        Self(all)
    }

    /// Tells `each` of those within `zone` of `at`; a unit for the search and one for every place passed.
    fn near(
        &self,
        work: &mut Work<'_, '_>,
        at: Point2,
        zone: f64,
        mut each: impl FnMut(&T),
    ) -> Result<(), LocalError> {
        pay(work, 1)?;
        let from = self.0.partition_point(|(p, _)| p.x < at.x - zone);
        for (p, what) in self.0.iter().skip(from) {
            if p.x > at.x + zone {
                break;
            }
            pay(work, 1)?;
            if p.distance(at) <= zone {
                each(what);
            }
        }
        Ok(())
    }
}

/// Marks every flat face an edit of `plan` changes near another edge of it ([`Plan::near`]), for
/// [`bounds_region`] once the body is made. A face marked already is left to its own mark.
///
/// What a loop's change takes from the face or gives to it lies between the uses taken out and what
/// takes their place: the box over both, in the face's own plane, is held to the box of each edge
/// that stays and to the other changes' boxes. Only the two uses beside the change, which run on to
/// it, are left out. Apart by more than the resolution, the change meets nothing of the face: no edge
/// is crossed and no loop is swallowed.
// perf: PF13934: a unit for each use of an edited flat and its box, and the steps of one join of the
// changes' boxes with the others'.
pub(super) fn near_outlines(work: &mut Work<'_, '_>, plan: &mut Plan) -> Result<(), LocalError> {
    let body = work.body;
    let faces: BTreeSet<FaceId> = plan.edits.keys().map(|(f, _)| *f).collect();
    let zone = work.res.zone().mm();
    let kept = work.held;
    for f in faces {
        pay(work, 1)?;
        if plan.rings.contains(&f) || plan.apart.contains_key(&f) {
            continue;
        }
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        if let Surface::Nurbs(net) = face.surface() {
            pay(work, net.points().points().len())?;
        }
        let frame = plane_frame(face).copied();
        let Some(frame) = frame.or_else(|| flat_net(face.surface(), work.tol)) else {
            continue;
        };
        work.held = Held::along([*frame.x(), *frame.y(), *frame.z()]);
        let near = changed_near(work, f, plan, zone);
        work.held = kept;
        if near? {
            plan.near.insert(f);
        }
    }
    Ok(())
}

/// Whether a change `plan` makes to flat face `f` comes within `zone` of an edge that stays, or of
/// another change ([`near_outlines`]), boxes read in the frame `work` holds.
fn changed_near(
    work: &mut Work<'_, '_>,
    f: FaceId,
    plan: &Plan,
    zone: f64,
) -> Result<bool, LocalError> {
    let body = work.body;
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let dropped = plan.drops.get(&f);
    // The changes' boxes, and with each the two uses beside it.
    let mut changes: Vec<(Extent3d, [(usize, usize); 2])> = Vec::new();
    let (mut stay, mut stays) = (Vec::new(), Vec::new());
    for (lp, l) in face.record().loops.iter().enumerate() {
        if dropped.is_some_and(|d| d.contains(&lp)) {
            continue;
        }
        let edit = plan.edits.get(&(f, lp));
        let n = l.uses.len();
        for (pos, u) in l.uses.iter().enumerate() {
            pay(work, 1)?;
            if edit.is_none_or(|e| !e.out.contains(&pos)) {
                // (and its place in the tree below)
                pay(work, 1)?;
                stay.push(edges_box(body, work.held, std::slice::from_ref(u))?);
                stays.push((lp, pos));
            }
        }
        let Some(edit) = edit else { continue };
        for run in taken(edit, n) {
            let beside = [(run.0 + n - 1) % n, (run.0 + run.1) % n];
            let over = change_box(work, (f, lp), edit, run, beside, plan)?;
            pay(work, 1)?;
            changes.push((over, beside.map(|pos| (lp, pos))));
        }
    }
    let boxes: Vec<Extent3d> = changes.iter().map(|c| c.0).collect();
    let (changed, others) = (BoxTree::new(&boxes), BoxTree::new(&stay));
    let met = changed.pairs_until(&others, zone, || pay(work, 1))?;
    let beside = |(i, j): &(usize, usize)| {
        changes
            .get(*i)
            .zip(stays.get(*j))
            .is_some_and(|(c, at)| c.1.contains(at))
    };
    if !met.iter().all(beside) {
        return Ok(true);
    }
    Ok(!changed.self_pairs_until(zone, || pay(work, 1))?.is_empty())
}

/// The runs of uses `edit` takes out of a loop of `n`, each its first place and its length; a run
/// over the loop's start is one.
fn taken(edit: &LoopEdit, n: usize) -> Vec<(usize, usize)> {
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for &pos in edit.out.iter().filter(|&&pos| pos < n) {
        match runs.last_mut() {
            Some((from, len)) if *from + *len == pos => *len += 1,
            _ => runs.push((pos, 1)),
        }
    }
    if runs.len() > 1
        && let (Some(&(0, first)), Some(&(from, len))) = (runs.first(), runs.last())
        && from + len == n
    {
        runs.pop();
        if let Some(r) = runs.first_mut() {
            *r = (from, len + first);
        }
    }
    runs
}

/// The box over what the run `(from, len)` of loop `lp` of `f` was and what takes its place: the uses
/// taken out, the edges put in, the places the run's vertices move to, and what the two uses
/// `beside` it gain.
fn change_box(
    work: &mut Work<'_, '_>,
    (f, lp): (FaceId, usize),
    edit: &LoopEdit,
    (from, len): (usize, usize),
    beside: [usize; 2],
    plan: &Plan,
) -> Result<Extent3d, LocalError> {
    let body = work.body;
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let uses = &nth(&face.record().loops, lp)?.uses;
    let mut over: Option<Extent3d> = None;
    let mut add = |b: Extent3d| over = Some(over.map_or(b, |o| o.union(b)));
    for k in 0..len {
        pay(work, 1)?;
        let pos = (from + k) % uses.len();
        let u = nth(uses, pos)?;
        add(edges_box(body, work.held, std::slice::from_ref(u))?);
        let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        for v in edge.ends() {
            let v = plan.merges.get(&v).unwrap_or(&v);
            if let Some(b) = plan.points.get(v).and_then(|p| work.held.hull([*p])) {
                add(b);
            }
        }
        for (ins, _) in edit.new.get(&pos).into_iter().flatten() {
            pay(work, 1)?;
            if let Ins::New(i) = ins {
                let (curve, ivl, _) = nth(&plan.edges, *i)?;
                add(work.held.curve(curve, ivl.min(), ivl.max())?);
            }
        }
    }
    for pos in beside {
        pay(work, 1)?;
        let e = nth(uses, pos)?.edge;
        let Some((curve, now)) = plan.spokes.get(&e) else {
            continue;
        };
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        if let EdgeShape::Curve {
            curve: own,
            interval: old,
        } = edge.shape()
        {
            // A spoke run on along another curve has no old run to take off: all of it counts.
            if own == curve {
                for (.., part) in growth(work, curve, *now, *old)? {
                    add(part);
                }
            } else {
                add(work.held.curve(curve, now.min(), now.max())?);
            }
        }
    }
    over.ok_or_else(|| LocalDefect::NoBox.into())
}

/// Whether the rail `new`, in the place of the whole curve `old` that a face on the plane of `flat`
/// runs along in `sense`, is shown to leave the face more than it had: within the hole `old` closes,
/// or round the outline it is. It is the outline where it runs the way the plane's frame turns.
///
/// Shown for a circle or an ellipse in the place of another, and for a polynomial spline whose poles
/// lie in the hole; in intervals, so `false` is also said where rounding leaves it open.
fn leaves_more(flat: &Frame, (old, sense): (&Curve, Sense), new: &Curve) -> bool {
    let Some((old, turn)) = Oval::of(old, flat) else {
        return false;
    };
    let turn = turn * Ivl::from(sense.sign());
    let (outline, hole) = (turn.lo > 0.0, turn.hi < 0.0);
    match (new, Oval::of(new, flat)) {
        (_, Some((new, _))) => (outline && old.within(&new)) || (hole && new.within(&old)),
        (Curve::Nurbs(n), None) => {
            hole && !n.is_rational()
                && n.points()
                    .iter()
                    .all(|p| old.holds(seen(flat, Point3::new(p[0], p[1], p[2]))))
        }
        _ => false,
    }
}

/// A vector in the plane, in intervals.
type Flat = [Ivl; 2];

/// `p` in the coordinates of the plane frame `flat`.
fn seen(flat: &Frame, p: Point3) -> Flat {
    let o = flat.origin();
    let d = Vec3::new(
        Ivl::difference(p.x, o.x),
        Ivl::difference(p.y, o.y),
        Ivl::difference(p.z, o.z),
    );
    along(flat, d)
}

/// The part of `v` along each axis of the plane frame `flat`.
fn along(flat: &Frame, v: Vec3<Ivl>) -> Flat {
    [flat.x(), flat.y()].map(|axis| v.dot(exact(axis.as_vec())))
}

/// `sqrt(x^2 + y^2)`.
fn length([x, y]: Flat) -> Ivl {
    (x.square() + y.square()).sqrt()
}

/// A whole circle or ellipse seen in a plane's coordinates: the points `centre + cos t a + sin t b`.
#[derive(Clone, Copy, Debug)]
struct Oval {
    centre: Flat,
    a: Flat,
    b: Flat,
}

impl Oval {
    /// The oval `curve` is, seen in `flat`, with a number of the sign it turns by there. `None` for any
    /// other curve.
    fn of(curve: &Curve, flat: &Frame) -> Option<(Self, Ivl)> {
        let (f, sense, [a, b]) = match curve {
            Curve::Circle(c) => (c.frame(), c.sense(), [c.radius().mm(); 2]),
            Curve::Ellipse(c) => (c.frame(), c.sense(), [c.semi_x().mm(), c.semi_y().mm()]),
            _ => return None,
        };
        let axis = |v: Vec3, by: f64| along(flat, exact(v)).map(|x| x * Ivl::from(by));
        let oval = Self {
            centre: seen(flat, f.origin()),
            a: axis(f.x().as_vec(), a),
            b: axis(f.y().as_vec(), b),
        };
        Some((oval, oval.area() * Ivl::from(sense.sign())))
    }

    /// The signed area `a` and `b` span.
    fn area(&self) -> Ivl {
        self.a[0] * self.b[1] - self.a[1] * self.b[0]
    }

    /// `v` in units of `a` and `b`: the oval itself is the unit circle there.
    fn units(&self, [x, y]: Flat) -> Flat {
        let area = self.area();
        [
            (x * self.b[1] - y * self.b[0]) / area,
            (y * self.a[0] - x * self.a[1]) / area,
        ]
    }

    /// Whether the oval's disc is shown to hold the point `p`.
    fn holds(&self, p: Flat) -> bool {
        let d = [p[0] - self.centre[0], p[1] - self.centre[1]];
        length(self.units(d)).hi <= 1.0
    }

    /// Whether this one's disc is shown to lie within `o`'s: how far from `o`'s centre a point of it
    /// gets at the most, `o` itself one away, is the centres' distance and the greatest stretch of the
    /// map of the unit circle, `[p q; r s]`. The stretch is half the sum of two lengths, which keeps
    /// what is past 1 where the squares' own sum would round it off.
    fn within(&self, o: &Self) -> bool {
        let off = [self.centre[0] - o.centre[0], self.centre[1] - o.centre[1]];
        let ([p, r], [q, s]) = (o.units(self.a), o.units(self.b));
        let stretch = (length([p + s, r - q]) + length([p - s, r + q])) * Ivl::from(0.5);
        (length(o.units(off)) + stretch).hi <= 1.0
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_curve::{Circle, Ellipse};
    use scx_num::fmath;
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// A circle or an ellipse of semi-axes `a` and `b` about `(x, 0)` in a frame turned by `turn`,
    /// `out` from the origin.
    fn oval([a, b]: [f64; 2], x: f64, turn: f64, out: f64) -> Curve {
        let at = Point3::new(out + x, out, out);
        let away = Vec3::X * fmath::cos(turn) + Vec3::Y * fmath::sin(turn);
        let f = Frame::new(at, Vec3::Z, away).unwrap();
        let mm = Length::from_mm;
        if a == b {
            Curve::Circle(Circle::new(f, mm(a), Sense::Forward).unwrap())
        } else {
            Curve::Ellipse(Ellipse::new(f, mm(a), mm(b), Sense::Forward).unwrap())
        }
    }

    fn plane(out: f64) -> Frame {
        Frame::new(Point3::new(out, out, out), Vec3::Z, Vec3::X).unwrap()
    }

    /// `inner` is shown to lie in `outer`: as the new rail of the hole `outer`, and as the old outline
    /// under the new one `outer`, alike.
    fn inside(inner: &Curve, outer: &Curve, out: f64) -> bool {
        let hole = leaves_more(&plane(out), (outer, Sense::Reversed), inner);
        let outline = leaves_more(&plane(out), (inner, Sense::Forward), outer);
        assert_eq!(hole, outline, "{inner:?} {outer:?}");
        hole
    }

    /// An ellipse whose long tip is past the circle by far less than its size is never said to lie in
    /// it, however little that is; nor the circle in the ellipse, whose short tip is as far within.
    #[test]
    fn a_tip_past_the_rim_by_a_last_bit_is_never_within() {
        for turn in [0.0, 0.7] {
            for out in [0.0, 1e5] {
                for k in [5, 13, 15, 20, 30, 38] {
                    let (r, d) = (8192.0, fmath::powi(0.5, k));
                    let circle = oval([r, r], 0.0, turn, out);
                    let ellipse = oval([r + d, r - d], 0.0, turn, out);
                    assert!(!inside(&ellipse, &circle, out), "{turn} {out} {k}");
                    assert!(!inside(&circle, &ellipse, out), "{turn} {out} {k}");
                    // The same circle but off its middle.
                    let off = oval([r, r], d, turn, out);
                    assert!(!inside(&off, &circle, out) && !inside(&circle, &off, out));
                }
            }
        }
        // One curve is not shown to lie in itself: the flat is read.
        let c = oval([3.0, 2.0], 0.0, 0.3, 0.0);
        assert!(!inside(&c, &c, 0.0));
    }

    /// Rails that do leave more material are shown to, down to a gap a last bit cannot hide.
    #[test]
    fn a_rail_with_room_is_within() {
        for turn in [0.0, 0.7] {
            for out in [0.0, 1e5] {
                for d in [1e-3, 1.0] {
                    let circle = oval([10.0; 2], 0.0, 0.0, out);
                    let ellipse = oval([10.0 - d, 7.0], 0.0, turn, out);
                    assert!(inside(&ellipse, &circle, out), "{turn} {out} {d}");
                    assert!(!inside(&circle, &ellipse, out), "{turn} {out} {d}");
                    let long = oval([20.0, 10.0 + d], 0.0, turn, out);
                    assert!(inside(&circle, &long, out), "{turn} {out} {d}");
                    let off = oval([10.0 - 2.0 * d; 2], d, turn, out);
                    assert!(inside(&off, &circle, out), "{turn} {out} {d}");
                }
            }
        }
    }

    /// A spline is within a hole where its poles are, the rim's own points left open; an outline it
    /// takes the place of is always read, and so is one of weights.
    #[test]
    fn a_spline_is_within_the_hole_that_holds_its_poles() {
        let hole = oval([8192.0; 2], 0.0, 0.0, 0.0);
        let square = |r: f64, weights: Option<Vec<f64>>| {
            let at = [[r, 0.0], [0.0, r], [-r, 0.0], [0.0, -r], [r, 0.0]];
            let points = at.map(|[x, y]| [x, y, 0.0]).to_vec();
            let knots = vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0];
            let knots = KnotVector::new(1, knots).unwrap();
            Curve::Nurbs(NurbsCurve::new(knots, points, weights).unwrap().into())
        };
        let says = |new: &Curve, sense| leaves_more(&plane(0.0), (&hole, sense), new);
        assert!(says(&square(8191.0, None), Sense::Reversed));
        assert!(!says(&square(8191.0, None), Sense::Forward));
        let weights = vec![1.0, 2.0, 1.0, 2.0, 1.0];
        assert!(!says(&square(8191.0, Some(weights)), Sense::Reversed));
        for k in [5, 20, 38] {
            let r = 8192.0 + fmath::powi(0.5, k);
            assert!(!says(&square(r, None), Sense::Reversed), "{k}");
        }
    }
}
