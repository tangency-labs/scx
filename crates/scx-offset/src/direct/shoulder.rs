// Written for solidcorex. Apache-2.0.
//! Advance a planar support through a step. At contact the adjacent
//! treads become one face.
//!
//! A support that grows the solid sweeps its own footprint the whole
//! way: past the contact the tread it met, which nobody picked, stays
//! where it is (row PF7508; what ruling D108 says of growing a sheet,
//! read for direct moves of a solid). The body is united with that
//! prism once.
//!
//! A support pulled back into the stock keeps its own footprint too
//! ([`super::pull`]).
use core::f64::consts::TAU;

use super::{BTreeSet, Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use crate::thin::outward_plane;
use scx_bodyq::Convexity;
use scx_brep::op::{Closure, Mm, UsedUp};
use scx_brep::{EdgeShape, Entity, Face, FaceSide, Loop, Merge, Origin, RegionId, Use};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::{budget::Budget, extent3d::Extent3d, units::Length};
use scx_planar::{CurveRegion, Region};
use std::collections::BTreeMap;

pub(super) fn neighbours(face: Face<'_>) -> BTreeSet<FaceId> {
    face.uses()
        .flat_map(|u| u.edge().fins())
        .map(|f| f.face)
        .filter(|&id| id != face.id())
        .collect()
}

/// An edge of a wall and the wall's surface.
type Walled<'b> = (Use<'b>, &'b Surface);

/// A curve and the stretch of it used.
pub(super) type Piece = (Curve, Extent1d);

/// A pull can reach a shelf at one end of a sloping edge before it
/// reaches any parallel plane. The wall of the cut then starts to
/// stand beside the new end. This is the outer outline (D129), not a
/// hole whose floor must follow the end.
///
/// Read the finite edges on the stationary wall. In the wall's plane,
/// project the nearer end of the shelf edge onto the picked rim. Only
/// an interior point witnesses contact, never an infinite extension.
pub(crate) fn at_shelf(
    b: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<FaceId>, OffsetError> {
    super::end::scan(cx, budget, |tick| reached(b, asks, tick))
}

fn reached(
    b: &Brep,
    asks: &[(FaceId, Length)],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<FaceId> {
    let zone = b.resolution().zone().mm();
    let eps = 64. * f64::EPSILON;
    if !matches!(asks.len(), 1 | 2)
        || !asks
            .iter()
            .all(|(_, d)| d.mm().is_finite() && d.mm() <= -zone)
    {
        return None;
    }
    let reaches = |&(id, d): &(FaceId, Length)| -> Option<FaceId> {
        let end = b.face(id)?;
        let (_, out) = outward_plane(end)?;
        if end.loops().count() != 1 {
            return None;
        }
        let other = |u: Use<'_>| {
            u.edge()
                .fins()
                .find(|f| f.face != u.face().id())
                .map(|f| f.face)
        };
        let mut met = false;
        for rim in end.uses() {
            tick()?;
            let wall = b.face(other(rim)?)?;
            let (_, normal) = outward_plane(wall)?;
            if normal.dot(out).abs() > eps {
                return None;
            }
            if met || asks.iter().any(|a| a.0 == wall.id()) {
                continue;
            }
            let a = rim.start().point();
            let span = rim.end().point() - a;
            let along = span.normalized()?.as_vec();
            for side in wall.uses() {
                tick()?;
                let left = side.start().point();
                let right = side.end().point();
                let h = (a - left).dot(out);
                let k = (a - right).dot(out);
                let first = h.min(k);
                // Only the direction of travel matters here. An unsplit
                // rim may still have a distinct tip a zone ahead, e.g.
                // after scaling. A tip already sewn into the rim is
                // excluded by the interior station check below.
                if first <= 0. || first > -d.mm() + zone || (h - k).abs() <= zone {
                    continue;
                }
                let near = if h < k { left } else { right };
                let station = (near - a).dot(along);
                if station <= zone || station >= span.length() - zone {
                    continue;
                }
                let next = other(side)?;
                if asks.iter().any(|f| f.0 == next) {
                    continue;
                }
                // Where the other pick is the wall at the far end of this
                // edge, the end runs to that wall at its new position.
                if asks.len() == 2 {
                    let foot = if h < k { side.next() } else { side.prev() };
                    let at = other(foot)?;
                    let Some(&(_, shift)) = asks.iter().find(|ask| ask.0 == at && at != id) else {
                        continue;
                    };
                    let (p, n) = outward_plane(b.face(at)?)?;
                    if (p - near).dot(n) + shift.mm() <= zone
                        || !rim
                            .edge()
                            .ends()
                            .iter()
                            .any(|v| foot.edge().ends().contains(v))
                    {
                        continue;
                    }
                }
                let (_, n) = outward_plane(b.face(next)?)?;
                if n.dot(out) > eps
                    && n.cross(out).length() > eps
                    && side.lp().record().is_outer(wall.surface()) == Some(true)
                {
                    met = true;
                    break;
                }
            }
        }
        met.then_some(id)
    };
    let mut ends = asks.iter().filter_map(reaches);
    let id = ends.next()?;
    (ends.next().is_none() && crate::planar::takes_counted(b, asks, tick)).then_some(id)
}

/// Where one pick is the end and the other the wall that bounds both
/// it and the shelf, trim the wall to its new support before sweeping
/// the end. Otherwise the sweep cuts stock beyond the new outline.
/// The two single-face joins cannot enter this two-pick rule again.
pub(crate) fn pull_pair(
    b: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<crate::Offset>>, OffsetError> {
    let [a, z] = asks else { return Ok(None) };
    let mut budget = cx.budget();
    let Some(id) = at_shelf(b, asks, cx, &mut budget)? else {
        cx.scratch.note_unreported(budget.used());
        return Ok(None);
    };
    let read = budget.used();
    let (end, wall) = if id == a.0 { (a, z) } else { (z, a) };
    let mut pull = |body: &Brep, ask| {
        super::stage(
            cx,
            &mut budget,
            |cx| crate::join::offset_faces_by(body, &[ask], crate::Join::Extend, cx),
            |d| Some(&d.report),
        )
    };
    let first = pull(b, *wall)?;
    let kept = first.changes.faces.kept(end.0);
    let [carried] = kept.as_slice() else {
        return Err(super::topology(&[a.0, z.0]));
    };
    let last = pull(&first.body, (*carried, end.1))?;
    let mut done = first.then(last);
    done.report = done.report.plus_work(read);
    Ok(Some(done))
}

/// The parallel ends across the walls beside a support, ahead of it.
pub(super) struct Levels {
    /// Positive distance to the next one, on either side of the material.
    /// A side can disappear as well as join another tread.
    pub(super) next: f64,
    /// The distances to those that face as the support does.
    pub(super) treads: Vec<f64>,
}

pub(super) fn level(end: Face<'_>, b: &Brep, direction: f64) -> Option<Levels> {
    let (p, out) = outward_plane(end)?;
    let eps = 64. * f64::EPSILON;
    let mut next = f64::INFINITY;
    let mut treads = Vec::new();
    for w in neighbours(end) {
        let wall = b.face(w)?;
        match wall.surface() {
            Surface::Plane(t) if t.frame().z().as_vec().dot(out).abs() <= eps => {}
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(out).length() <= eps => {}
            _ => return None,
        }
        for g in neighbours(wall) {
            if g == end.id() {
                continue;
            }
            let Some((q, n)) = outward_plane(b.face(g)?) else {
                continue;
            };
            let z = (q - p).dot(out) * direction;
            if n.cross(out).length() <= eps && z > b.resolution().zone().mm() {
                next = next.min(z);
                if n.dot(out) > 0. {
                    treads.push(z);
                }
            }
        }
    }
    // On a fresh gesture a side may vanish before the next tread.
    Some(Levels { next, treads })
}

/// The faces of `b` that `made`, the whole edit, has nothing left of, as they closed: each of
/// `ends` passed them on its way of so much along its outward normal (row `PF7500`). They are
/// read on the body the edit was given, so a wall cut up on the way is one face here. The ends
/// themselves are not among them.
///
/// A face closes at its point farthest along the way. What shows it closed is that `made` has
/// nothing of it; its highest vertex within the way is only necessary, as a curved rim can stand
/// higher between its vertices. For such a rim how far that was is not told, nor where several
/// ends come near the face and do not reach that point after the same distance.
pub(super) fn passed(b: &Brep, ends: &[(FaceId, f64)], made: &Done<Moved>) -> Vec<Closure> {
    let zone = b.resolution().zone().mm();
    // An end, its plane, the way it goes, how far, and the box it goes through.
    let ways: Vec<_> = ends
        .iter()
        .filter_map(|&(id, d)| {
            let end = b.face(id)?;
            let (p, out) = outward_plane(end)?;
            let from = end.bounding_box()?;
            let to = Affine::translation(out * d).transformed_box(from)?;
            Some((id, p, out * d.signum(), d.abs(), Extent3d::union(from, to)))
        })
        .collect();
    let (mut level, mut other) = (Vec::new(), Vec::new());
    let mut ups = BTreeMap::new();
    for &w in &made.changes.faces.removed {
        if ends.iter().any(|&(id, _)| id == w) || !made.changes.faces.kept(w).is_empty() {
            continue;
        }
        let Some(wall) = b.face(w) else { continue };
        // Those that come near it, or the one there is, each with the wall's height over it.
        let near = wall.bounding_box();
        let near: Vec<_> = ways
            .iter()
            .filter(|(.., over)| {
                ways.len() == 1 || near.is_none_or(|n| !n.are_disjoint(over, zone))
            })
            .map(|&(id, p, up, way, _)| {
                let height = move |q: Point3| (q - p).dot(up);
                let far = wall
                    .uses()
                    .map(|u| height(u.start().point()))
                    .fold(0., f64::max);
                (id, up, way, height, far)
            })
            .collect();
        let Some((id, up, _, height, far)) = near
            .iter()
            .find(|(_, _, way, _, far)| *far > zone && *far <= way + zone)
        else {
            continue;
        };
        let on_rim = |e: &scx_brep::Edge<'_>| {
            [e.start(), e.end()]
                .iter()
                .all(|v| far - height(v.point()) <= zone)
        };
        // A line is no higher than its ends, nor is an arc in a level plane.
        let straight = wall.uses().all(|u| match u.edge().shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => true,
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => c.frame().z().as_vec().cross(*up).length() <= 64. * f64::EPSILON,
            _ => false,
        });
        let told = straight && near.iter().all(|(.., f)| (f - far).abs() <= zone);
        let rim = wall.uses().map(Use::edge).find(on_rim);
        let top = wall
            .uses()
            .map(|u| u.start().point())
            .find(|&q| far - height(q) <= zone);
        let Some(at) = rim.and_then(scx_brep::Edge::middle).or(top) else {
            continue;
        };
        let across = rim.and_then(|e| e.fins().map(|x| x.face).find(|&f| f != w));
        let used = UsedUp {
            face: w,
            at: [at.x, at.y, at.z].map(Mm::new),
            met: across.map_or_else(Vec::new, |f| vec![*id, f]),
            asked: None,
        };
        ups.insert(w, *up);
        if told { &mut level } else { &mut other }.push((used, *far));
    }
    // A wall that ends at a round which goes too: the body closes over it where it closes over the
    // round, at the round's level on the wall (row `PF9309`).
    let closed: BTreeMap<FaceId, UsedUp> = level
        .iter()
        .chain(&other)
        .map(|(u, _)| (u.face, u.clone()))
        .collect();
    for (used, _) in level.iter_mut().chain(&mut other) {
        let next = used.met.get(1).and_then(|f| closed.get(f));
        let (Some(next), Some(&up)) = (next, ups.get(&used.face)) else {
            continue;
        };
        if next.met.get(1).is_none_or(|f| closed.contains_key(f)) {
            continue;
        }
        let point = |[x, y, z]: [Mm; 3]| Point3::new(x.mm(), y.mm(), z.mm());
        let from = point(used.at);
        let at = from + up * (point(next.at) - from).dot(up);
        used.at = [at.x, at.y, at.z].map(Mm::new);
        used.met.clone_from(&next.met);
    }
    let mut out = Closure::events(b, level, zone);
    out.extend(
        Closure::events(b, other, zone)
            .into_iter()
            .map(|c| Closure { after: None, ..c }),
    );
    out
}

pub(super) fn advance(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    distance: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let outline = b.face(id).map_or_default(|f| pieces(f.uses()));
    advance_over(b, (id, own), (&outline, &[]), distance, cx, budget)
}

/// The curves along `uses`.
pub(super) fn pieces<'b>(uses: impl Iterator<Item = Use<'b>>) -> Vec<Piece> {
    uses.filter_map(|u| match u.edge().shape() {
        EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
        EdgeShape::Collapsed => None,
    })
    .collect()
}

/// The one region `outline` bounds in `frame`'s plane. `id` is the face
/// a refusal names.
pub(super) fn profile(
    b: &Brep,
    id: FaceId,
    outline: &[Piece],
    frame: &Frame,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<CurveRegion, OffsetError> {
    let before = budget.used();
    let regions = scx_planar::regions_in_frame(outline, frame, b.resolution(), budget, cx.stop)
        .map_err(|_| {
            if cx.stop.is_set() {
                OffsetError::Stopped
            } else if budget.remaining() == 0 {
                OffsetError::Exhausted
            } else {
                super::topology(&[id])
            }
        })?;
    cx.scratch.note_charged(budget.used() - before);
    let mut regions = regions.into_iter();
    match (regions.next(), regions.next()) {
        (Some(one), None) => Ok(one),
        _ => Err(super::topology(&[id])),
    }
}

/// The prism a footprint sweeps.
pub(super) struct Prism {
    body: Brep,
    /// Its caps at the start and the end of the span.
    caps: [FaceId; 2],
    /// The sides in the holes of its region, by hole.
    gaps: Vec<Vec<FaceId>>,
    region: Region,
}

/// The prism over the one region `outline` bounds in `frame`'s plane.
/// `id` is the face a refusal names.
pub(super) fn prism(
    b: &Brep,
    id: FaceId,
    outline: &[Piece],
    frame: &Frame,
    span: scx_make::Span,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Prism, OffsetError> {
    let shape = profile(b, id, outline, frame, cx, budget)?;
    sweep_profile(shape, frame, span, cx, budget)
}

fn sweep_profile(
    CurveRegion { region, joins }: CurveRegion,
    frame: &Frame,
    span: scx_make::Span,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Prism, OffsetError> {
    let made = cx
        .metered(budget, |cx| {
            scx_make::extrude_joined(&region, &joins, frame, span, cx)
        })
        .map_err(|e| super::feature::construction(&e))?;
    Ok(Prism {
        caps: [made.faces.start, made.faces.end],
        gaps: made.faces.walls.into_iter().skip(1).collect(),
        body: made.body,
        region,
    })
}

/// The lump whose stock lies behind `face`.
pub(crate) fn lump(face: Face<'_>) -> Option<RegionId> {
    [FaceSide::Front, FaceSide::Back]
        .map(|side| face.shell(side).region())
        .into_iter()
        .find(|r| r.is_solid() && !r.is_outside())
        .map(scx_brep::Region::id)
}

/// The lumps that hold any face of `own`.
pub(crate) fn lumps(b: &Brep, own: &BTreeSet<FaceId>) -> BTreeSet<RegionId> {
    own.iter()
        .filter_map(|&f| b.face(f).and_then(lump))
        .collect()
}

/// The faces of the lump `end` bounds. A pull cuts that lump alone: what
/// else the footprint would sweep is stock nobody picked.
pub(super) fn own_faces(b: &Brep, end: Face<'_>) -> BTreeSet<FaceId> {
    let own = lump(end);
    b.faces()
        .filter(|&f| own.is_some() && lump(f) == own)
        .map(Face::id)
        .collect()
}

/// `b` less the part of `tool` in the lumps `own` bound, faces of what
/// is left of the end's lump, and each set of `tool`'s faces `named` as the
/// operand's that was taken off. `id` is the face a refusal names.
///
/// # Errors
///
/// The Booleans', and [`OffsetError::NoSolid`] where nothing is left.
pub(super) fn cut<const N: usize>(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    tool: &Prism,
    named: [&[FaceId]; N],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Done<Moved>, [BTreeSet<FaceId>; N]), OffsetError> {
    let invalid = || super::topology(&[id]);
    let lumps = lumps(b, own);
    let zone = b.resolution().zone().mm();
    let reach = tool.body.bounding_box().ok_or_else(invalid)?;
    // The prism holds stock of the end's lump, so it meets another only
    // across that one's faces.
    let meets = b.faces().any(|f| {
        lump(f).is_some_and(|l| !lumps.contains(&l))
            && f.bounding_box()
                .is_none_or(|e| !e.are_disjoint(&reach, zone))
    });
    // perf: one more Boolean where the prism comes near another lump.
    let inside = if meets {
        let lumps: Vec<RegionId> = lumps.into_iter().collect();
        let (alone, _) = b.part(&lumps, cx.doc).map_err(|_| invalid())?;
        Some(super::stage(
            cx,
            budget,
            |cx| {
                scx_boolean::boolean(&tool.body, &alone, scx_boolean::BooleanOp::Intersect, cx)
                    .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?)
    } else {
        None
    };
    let named = named.map(|faces| match &inside {
        Some(part) => faces
            .iter()
            .flat_map(|&c| part.changes.faces.kept(c))
            .collect(),
        None => faces.iter().copied().collect(),
    });
    let off = inside.as_ref().map_or(&tool.body, |part| &part.body);
    let made = super::stage(
        cx,
        budget,
        |cx| {
            crate::shell::solid_boolean(b, off, scx_boolean::BooleanOp::Subtract, cx)
                .map_err(OffsetError::Boolean)
        },
        |d| Some(&d.report),
    )?;
    let made: Done<Moved> = made.kind();
    if made.body.lumps().next().is_none() {
        return Err(OffsetError::NoSolid);
    }
    Ok((made, named))
}

/// The face of the end's own lump that the sweep of `region` stops on,
/// having come to it through a space: one in `plane` that faces as the
/// end does and shares area with the region.
fn stops_on(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    (region, frame): (&Region, &Frame),
    on: impl Fn(Face<'_>) -> bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<FaceId>, OffsetError> {
    let lumps = lumps(b, own);
    let holds = |f: Face<'_>| lump(f).is_some_and(|l| lumps.contains(&l));
    for face in b.faces().filter(|&f| f.id() != id && holds(f) && on(f)) {
        let f = face.id();
        let there = profile(b, f, &pieces(face.uses()), frame, cx, budget)?;
        let before = budget.used();
        let shared = scx_planar::boolean(
            &[region],
            &[&there.region],
            scx_planar::RegionOp::Intersect,
            b.resolution(),
            budget,
            cx.stop,
        )
        .map_err(|e| match e {
            scx_planar::RegionBooleanError::Stopped => OffsetError::Stopped,
            scx_planar::RegionBooleanError::Exhausted(_) => OffsetError::Exhausted,
            _ => super::topology(&[id, f]),
        })?;
        cx.scratch.note_charged(budget.used() - before);
        if !shared.is_empty() {
            return Ok(Some(f));
        }
    }
    Ok(None)
}

/// The sides of `tool` in the holes of the end `id`, but where what the hole shows is the stock the
/// post stands on ([`crate::planar::stock_behind`]); and apart from them those round something that
/// rises from the end, which keeps the stock under it (PF8813), or in a gap with a corner in `spared`,
/// where something stands that touches its wall (PF8810).
fn open_gaps(b: &Brep, id: FaceId, tool: &Prism, spared: &[Point3]) -> [Vec<FaceId>; 2] {
    if tool.gaps.is_empty() {
        return [Vec::new(), Vec::new()];
    }
    let zone = b.resolution().zone().mm();
    let points = |loops: Vec<Loop<'_>>| -> Vec<Point3> {
        let uses = loops.into_iter().flat_map(Loop::uses);
        uses.map(|u| u.start().point()).collect()
    };
    let kept = points(crate::planar::stock_behind(b, id));
    let rises = |l: &Loop<'_>| {
        l.uses().all(|u| {
            scx_bodyq::convex_mid(b, u.edge().id(), scx_num::math::EFF_ZERO_RAD)
                .is_ok_and(|c| c == Convexity::Concave)
        })
    };
    let risen = b.face(id).map_or_default(|f| {
        let holes = f
            .loops()
            .filter(|l| l.record().is_outer(f.surface()) == Some(false));
        points(holes.filter(rises).collect())
    });
    let on = |hole: &[FaceId], at: &[Point3]| {
        let sides = hole.iter().filter_map(|&f| tool.body.face(f));
        let mut starts = sides.flat_map(Face::uses).map(|u| u.start().point());
        starts.any(|q| at.iter().any(|&p| (q - p).length() <= zone))
    };
    let mut gaps = [Vec::new(), Vec::new()];
    let [open, under] = &mut gaps;
    for hole in tool.gaps.iter().filter(|hole| !on(hole, &kept)) {
        if on(hole, &risen) || on(hole, spared) {
            under.extend(hole);
        } else {
            open.extend(hole);
        }
    }
    gaps
}

/// The refusal of a move of `id` past an end it cannot take along.
pub(super) fn passes_end(id: FaceId) -> OffsetError {
    let refused = scx_local::MoveRefusal::PassesEnd { faces: vec![id] };
    OffsetError::Local(scx_local::LocalRefusal::Move(refused).into())
}

/// How far along `out` from `p` the edge at `u` lies at least and at most; `None` for a curve not read.
pub(super) fn heights(u: Use<'_>, p: Point3, out: Vec3) -> Option<[f64; 2]> {
    let at = |q: Point3| (q - p).dot(out);
    let (a, b) = (at(u.start().point()), at(u.end().point()));
    let mut span = [a.min(b), a.max(b)];
    let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
        return None;
    };
    let mid = match curve {
        Curve::Line(_) => return Some(span),
        Curve::Circle(c) => at(c.frame().origin()),
        Curve::Ellipse(c) => at(c.frame().origin()),
        _ => return None,
    };
    // The height is `mid + x cos t + y sin t`: its two turns, where the arc has them.
    let (x, y) = (
        at(curve.point(0.)) - mid,
        at(curve.point(core::f64::consts::FRAC_PI_2)) - mid,
    );
    let (reach, top) = ((x * x + y * y).sqrt(), scx_num::fmath::atan2(y, x));
    let has = |t: f64| (t - interval.min()).rem_euclid(TAU) <= interval.max() - interval.min();
    if has(top) {
        span[1] = span[1].max(mid + reach);
    }
    if has(top + core::f64::consts::PI) {
        span[0] = span[0].min(mid - reach);
    }
    Some(span)
}

/// The run of the edge at `u` along `wall`, a wall square to an end that looks along `out`, seen along
/// `out`: from where to where in mm, on a cylinder round its axis. `None` for one not read.
fn run(u: Use<'_>, wall: &Surface, out: Vec3) -> Option<[f64; 2]> {
    let EdgeShape::Curve { curve, .. } = u.edge().shape() else {
        return None;
    };
    let (from, to) = (u.start().point(), u.end().point());
    match wall {
        Surface::Plane(s) => {
            let along = s.frame().z().as_vec().cross(out);
            let [a, b] = [from, to].map(|q| (q - s.frame().origin()).dot(along));
            matches!(curve, Curve::Line(_)).then_some([a.min(b), a.max(b)])
        }
        Surface::Cylinder(s) => {
            let (f, r) = (s.frame(), s.radius().mm());
            let turn = |q: Point3| {
                let d = q - f.origin();
                scx_num::fmath::atan2(d.dot(f.y().as_vec()), d.dot(f.x().as_vec()))
            };
            let start = turn(from);
            if u.start().id() == u.end().id() {
                return Some([start * r, (start + TAU) * r]);
            }
            let on = |q: Point3| (turn(q) - start).rem_euclid(TAU);
            let (mid, end) = (on(u.edge().middle()?), on(to));
            Some(if mid < end {
                [start * r, (start + end) * r]
            } else {
                [(start + end) * r, (start + TAU) * r]
            })
        }
        _ => None,
    }
}

/// `uses`, each with the one of `walls` it bounds; `None` where one bounds none.
fn walled<'b>(
    b: &'b Brep,
    walls: &BTreeSet<FaceId>,
    uses: impl Iterator<Item = Use<'b>>,
) -> Option<Vec<Walled<'b>>> {
    uses.map(|u| {
        let wall = u.edge().fins().find(|f| walls.contains(&f.face))?;
        Some((u, b.face(wall.face)?.surface()))
    })
    .collect()
}

/// What the runs `by` leave of the run `of`.
fn uncovered(of: [f64; 2], by: &[[f64; 2]]) -> Vec<[f64; 2]> {
    by.iter().fold(vec![of], |left, c| {
        left.into_iter()
            .flat_map(|[a, b]| [[a, b.min(c[0])], [a.max(c[1]), b]])
            .filter(|r| r[0] < r[1])
            .collect()
    })
}

/// Whether the edges `these`, seen along `out`, lie on edges of `those` on the same wall, each edge given
/// with its wall, but for stretches within the zone. One may be split where the other is not: a stretch goes
/// on over the ends of the edges, so many short edges in a row are as long as they are together.
fn lies_on(these: &[Walled<'_>], those: &[Walled<'_>], out: Vec3, b: &Brep) -> bool {
    let (zone, Some(bounds)) = (b.resolution().zone().mm(), b.bounding_box()) else {
        return false;
    };
    these.iter().all(|&(_, wall)| {
        let on = |uses: &[Walled<'_>]| -> Option<Vec<[f64; 2]>> {
            uses.iter()
                .filter(|(_, w)| scx_surface::same_surface(w, wall, &bounds, b.resolution()))
                .map(|&(u, _)| run(u, wall, out))
                .collect()
        };
        let (Some(own), Some(runs)) = (on(these), on(those)) else {
            return false;
        };
        let turns: &[f64] = match wall {
            Surface::Cylinder(_) => &[-2., -1., 0., 1., 2.],
            _ => &[0.],
        };
        let round = match wall {
            Surface::Cylinder(s) => TAU * s.radius().mm(),
            _ => 0.,
        };
        let runs: Vec<[f64; 2]> = runs
            .iter()
            .flat_map(|r| turns.iter().map(|t| [r[0] + t * round, r[1] + t * round]))
            .collect();
        // Each stretch once more a turn on, for one that goes on over the seam.
        let mut left: Vec<[f64; 2]> = own
            .iter()
            .flat_map(|&r| uncovered(r, &runs))
            .flat_map(|r| [r, [r[0] + round, r[1] + round]])
            .collect();
        left.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut stretch: Option<[f64; 2]> = None;
        left.into_iter().all(|r| {
            // What covers less than the zone between two parts nothing.
            let now = match stretch {
                Some(s) if r[0] <= s[1] + zone => [s[0], s[1].max(r[1])],
                _ => r,
            };
            stretch = Some(now);
            now[1] - now[0] <= zone
        })
    })
}

/// `uses` in the chains they join up to at their vertices, each chain that closes and crosses itself
/// nowhere.
fn rings(uses: Vec<Use<'_>>) -> Vec<Vec<Use<'_>>> {
    let ends = |u: &Use<'_>| [u.start().id(), u.end().id()];
    let mut chains: Vec<Vec<Use<'_>>> = Vec::new();
    for u in uses {
        let meets = |c: &Vec<Use<'_>>| {
            c.iter()
                .any(|v| ends(v).iter().any(|e| ends(&u).contains(e)))
        };
        let (joined, apart): (Vec<_>, Vec<_>) = chains.into_iter().partition(meets);
        chains = apart;
        chains.push(joined.into_iter().flatten().chain([u]).collect());
    }
    chains.retain(|c| {
        let all: Vec<_> = c.iter().flat_map(ends).collect();
        all.iter()
            .all(|e| all.iter().filter(|o| *o == e).count() == 2)
    });
    chains
}

/// Whether the inner loop `gap` of an end is the foot of a boss the end does not pass by going `rise`
/// along `out`: another face shares with the walls that stand on `gap` a closed chain of edges
/// ([`rings`]), at that height or over it, in one plane that is not upright, and seen along `out` the
/// chain and `gap` lie on each other all round ([`lies_on`]): a wall can be wider above a ledge than at
/// its foot. So the walls reach up to it all round, whatever is on top. What is open in them below it is
/// a window, and stays so where the end comes to it (D129).
///
/// A window as wide as a wall cuts it in two. The piece over it counts as that wall, where the chain runs on
/// a wall that stands on `gap` too: that one ties the two over the window. A roof that hangs over the boss
/// from elsewhere has no such edge.
pub(super) fn over_all(gap: Loop<'_>, b: &Brep, out: Vec3, rise: f64) -> bool {
    let end = gap.face().id();
    let walls: BTreeSet<FaceId> = gap
        .uses()
        .flat_map(|u| u.edge().fins())
        .map(|f| f.face)
        .filter(|&f| f != end)
        .collect();
    let Some(p) = gap.uses().next().map(|u| u.start().point()) else {
        return false;
    };
    let (zone, Some(bounds)) = (b.resolution().zone().mm(), b.bounding_box()) else {
        return false;
    };
    let foot = walled(b, &walls, gap.uses());
    let pieces: BTreeSet<FaceId> = b
        .faces()
        .filter(|f| {
            walls.iter().filter_map(|&w| b.face(w)).any(|w| {
                scx_surface::same_surface(f.surface(), w.surface(), &bounds, b.resolution())
            })
        })
        .map(Face::id)
        .filter(|&f| f != end)
        .collect();
    let on = |u: &Use<'_>, of: &BTreeSet<FaceId>| u.edge().fins().any(|f| of.contains(&f.face));
    let covers = |ring: &[Use<'_>]| {
        foot.as_ref()
            .zip(walled(b, &pieces, ring.iter().copied()))
            .is_some_and(|(foot, ring)| {
                lies_on(&ring, foot, out, b) && lies_on(foot, &ring, out, b)
            })
    };
    let round = |ring: &[Use<'_>], leans: bool| {
        let spans: Option<Vec<_>> = ring.iter().map(|&u| heights(u, p, out)).collect();
        spans.is_some_and(|spans| {
            let low = spans.iter().map(|s| s[0]).fold(f64::INFINITY, f64::min);
            let high = spans.iter().map(|s| s[1]).fold(f64::NEG_INFINITY, f64::max);
            low + zone >= rise
                && (leans || high - low <= zone)
                && ring.iter().any(|u| on(u, &walls))
                && covers(ring)
        })
    };
    let tops: BTreeSet<FaceId> = pieces
        .iter()
        .filter_map(|&w| b.face(w))
        .flat_map(neighbours)
        .collect();
    tops.into_iter()
        .filter(|f| *f != end && !pieces.contains(f))
        .filter_map(|f| b.face(f))
        .any(|f| {
            let leans =
                outward_plane(f).is_some_and(|(_, n)| n.dot(out).abs() > 64. * f64::EPSILON);
            let on_walls = f.uses().filter(|u| on(u, &pieces));
            rings(on_walls.collect()).iter().any(|r| round(r, leans))
        })
}

/// The sides of `tool`, swept by `rise` out from the end `end`, but those on the wall of a hole in the
/// body or round a boss that is as high all over ([`over_all`]). Where one is left, the tool may have
/// passed the top of a boss and stand around a pit over it. A side goes by the edge of `end` it stands
/// on, read from its corners; where they fit several edges, or none, it stays among them unless all fit.
fn pit_sides(b: &Brep, end: Face<'_>, (out, rise): (Vec3, f64), tool: &Prism) -> Vec<FaceId> {
    let zone = b.resolution().zone().mm();
    let mut edges: Vec<([Point3; 2], bool)> = Vec::new();
    for l in end.loops() {
        let whole = over_all(l, b, out, rise);
        for u in l.uses() {
            let p = u.start().point();
            let rises =
                |wall: Face<'_>| wall.uses().any(|w| (w.start().point() - p).dot(out) > zone);
            let mut walls = u.edge().fins().filter_map(|f| b.face(f.face));
            let clear = whole || walls.all(|w| w.id() == end.id() || !rises(w));
            edges.push(([p, u.end().point()], clear));
        }
    }
    let clear = |side: FaceId| {
        let corners: Vec<Point3> = tool
            .body
            .face(side)
            .map_or_default(|f| f.uses().map(|u| u.start().point()).collect());
        let at = |p: &Point3| corners.iter().any(|q| (*q - *p).length() <= zone);
        let both: Vec<_> = edges.iter().filter(|e| e.0.iter().all(at)).collect();
        let on = if both.is_empty() {
            edges.iter().filter(|e| e.0.iter().any(at)).collect()
        } else {
            both
        };
        !on.is_empty() && on.iter().all(|e| e.1)
    };
    let sides = tool.gaps.iter().flatten().copied();
    sides.filter(|&f| !clear(f)).collect()
}

/// Whether a face of `made` came from one of `sides` of the tool.
fn stands(made: &Done<Moved>, sides: &BTreeSet<FaceId>) -> bool {
    let of = |o: &Origin| matches!(o, Origin::Operand(_, Entity::Face(f)) if sides.contains(f));
    let faces = &made.changes.faces;
    faces.created.iter().any(|c| c.1.iter().any(of))
        || faces.merged.iter().any(|m| m.taken.iter().any(of))
}

/// [`advance`] over `outline`, in the support's plane, for the support's
/// own. The gaps of it with a corner in `spared` have something standing in them that touches their walls.
///
/// # Errors
///
/// The Booleans, and [`scx_local::MoveRefusal::PassesEnd`] where the sweep would leave a post under a
/// hole of the end or a pit over a boss on it.
pub(super) fn advance_over(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    (outline, spared): (&[Piece], &[Point3]),
    distance: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    advance_in(b, (id, own), (outline, spared), None, distance, cx, budget)
}

fn advance_in(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    (outline, spared): (&[Piece], &[Point3]),
    frames: Option<(&Frame, &Frame)>,
    distance: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let invalid = || super::topology(&[id]);
    let face = b.face(id).ok_or_else(invalid)?;
    let Surface::Plane(s) = face.surface() else {
        return Err(invalid());
    };
    let (drawn, frame) = frames.unwrap_or_else(|| (s.frame(), s.frame()));
    let (_, out) = outward_plane(face).ok_or_else(invalid)?;
    let rise = distance * frame.z().as_vec().dot(out);
    let span = scx_make::Span::new(Length::from_mm(rise.min(0.)), Length::from_mm(rise.max(0.)));
    let plane = face
        .surface()
        .transformed(&Affine::translation(out * distance))
        .map_err(|_| invalid())?
        .0;
    let shape = profile(b, id, outline, drawn, cx, budget)?;
    let tool = sweep_profile(shape, frame, span, cx, budget)?;
    // The cap the end becomes, by its place in the span.
    let [start, stop] = tool.caps;
    let ahead = if rise > 0. { stop } else { start };
    let (mut made, caps, left) = if distance > 0. {
        let made = super::stage(
            cx,
            budget,
            |cx| {
                crate::shell::solid_boolean(b, &tool.body, scx_boolean::BooleanOp::Union, cx)
                    .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?;
        let pits = pit_sides(b, face, (out, distance), &tool)
            .into_iter()
            .collect();
        (made.kind(), BTreeSet::from([ahead]), pits)
    } else {
        let [open, under] = open_gaps(b, id, &tool, spared);
        let marked: [&[FaceId]; 3] = [&[ahead], &open, &under];
        let (made, [caps, open, under]) = cut(b, (id, own), &tool, marked, cx, budget)?;
        // What rises from the end keeps the stock under it, but may not come loose over a void there.
        let loose = || {
            let left = own
                .iter()
                .flat_map(|&f| made.changes.faces.kept(f))
                .collect();
            lumps(&made.body, &left).len() > lumps(b, own).len()
        };
        if stands(&made, &under) && loose() {
            return Err(passes_end(id));
        }
        (made, caps, open)
    };
    // A side of the tool in a hole of the end bounds stock only past the hole's own end, and one round
    // a boss only past its top.
    if stands(&made, &left) {
        return Err(passes_end(id));
    }
    // The end is what the cap left, by its lineage: another face of the
    // body may lie in the same plane.
    let of_cap = |o: &Origin| matches!(o, Origin::Operand(_, Entity::Face(f)) if caps.contains(f));
    let faces = &mut made.changes.faces;
    for (_, src) in &mut faces.created {
        if src.iter().any(of_cap) {
            *src = scx_brep::Origins::new(vec![Origin::Face(id)]);
        }
    }
    for m in &mut faces.merged {
        if m.taken.iter().any(of_cap) {
            m.taken.retain(|o| !matches!(o, Origin::Operand(..)));
            faces.removed.retain(|&g| g != id);
            m.absorbed.push(id);
            m.absorbed.sort_unstable();
        }
    }
    if faces.kept(id).is_empty() {
        // The cap bounds no stock. It lies on a face the pull came to
        // through a space, which takes the end in, or the end is gone.
        let bounds = b.bounding_box().ok_or_else(invalid)?;
        let slide = Affine::translation(out * distance);
        let (there, _) = frame.transformed(&slide).ok_or_else(invalid)?;
        let on = |f: Face<'_>| {
            scx_surface::same_surface(f.surface(), &plane, &bounds, b.resolution())
                && outward_plane(f).is_some_and(|(_, n)| n.dot(out) > 0.)
        };
        let met = stops_on(b, (id, own), (&tool.region, &there), on, cx, budget)?;
        if let Some(onto) = met.and_then(|f| faces.kept(f).first().copied()) {
            faces.removed.retain(|&g| g != id);
            if let Some(m) = faces.merged.iter_mut().find(|m| m.survivor == onto) {
                m.absorbed.push(id);
                m.absorbed.sort_unstable();
            } else {
                faces.merged.push(Merge {
                    survivor: onto,
                    absorbed: vec![id],
                    taken: Vec::new(),
                });
                faces.merged.sort_unstable();
            }
        } else if distance > 0. {
            return Err(invalid());
        }
    }
    if made.body.face(id).is_some() {
        return Err(invalid());
    }
    Ok(super::own(made))
}

pub(super) fn move_end(
    b: &Brep,
    id: FaceId,
    request: Request<'_>,
    target: Option<&Surface>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let invalid = || super::topology(&[id]);
    let end = b.face(id).ok_or_else(invalid)?;
    let Some((p, out)) = outward_plane(end) else {
        return Ok(None);
    };
    let signed = match (request, target) {
        (Request::Motion(Motion::Offset(d)), _) => d.mm(),
        (_, Some(Surface::Plane(t)))
            if t.frame().z().as_vec().cross(out).length() <= 64. * f64::EPSILON =>
        {
            (t.frame().origin() - p).dot(out)
        }
        _ => return Ok(None),
    };
    let zone = b.resolution().zone().mm();
    let travel = signed;
    if !travel.is_finite() || travel <= zone {
        return Ok(None);
    }
    let Some(Levels {
        next: first,
        treads,
    }) = level(end, b, 1.)
    else {
        return Ok(None);
    };
    if treads.is_empty() || travel + zone < first {
        return Ok(None);
    }
    let mut budget = cx.budget();
    // A tread within the zone of the end of the travel is landed on.
    let rise = treads
        .into_iter()
        .filter(|z| (z - travel).abs() <= zone)
        .min_by(|a, b| (a - travel).abs().total_cmp(&(b - travel).abs()))
        .unwrap_or(travel);
    let mut made = advance(b, (id, &own_faces(b, end)), rise, cx, &mut budget)?;
    made.report.closed = passed(b, &[(id, rise)], &made);
    cx.metered(&mut budget, |cx| {
        crate::join::gate_moved(&mut made.body, cx)
    })?;
    Ok(Some(made))
}

/// A straight span can be split where a shelf cuts across the moving
/// face. The two walls beside the split lie on the same plane but
/// need not face the same way. Extending their trims independently
/// cannot put the split back together as the end moves.
///
/// Look for a sloping face at the joint. At the far limit the slope
/// itself borders the end, at the other tip of one of those spans.
/// A bevel elsewhere on the rim must keep its own construction.
fn split_shelf(
    b: &Brep,
    end: Face<'_>,
    out: Vec3,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    let eps = 64. * f64::EPSILON;
    let other = |u: Use<'_>| {
        let f = u.edge().fins().find(|f| f.face != u.face().id())?;
        b.face(f.face)
    };
    let mut at_joint = false;
    let mut along = None;
    let mut tips = BTreeSet::new();
    for rim in end.uses() {
        tick()?;
        let wall = other(rim)?;
        let (_, n) = outward_plane(wall)?;
        if n.dot(out).abs() > eps {
            if along.replace(wall.id()).is_some() {
                return None;
            }
            continue;
        }
        let next = other(rim.next())?;
        if wall.id() == next.id() || n.cross(outward_plane(next)?.1).length() > eps {
            continue;
        }
        let joint = rim.end().id();
        for (part, tip) in [(wall, rim.start().id()), (next, rim.next().end().id())] {
            for edge in part.uses() {
                tick()?;
                let slant = other(edge)?;
                if slant.id() == end.id() {
                    continue;
                }
                let (_, slope) = outward_plane(slant)?;
                if slope.dot(out) <= eps || slope.cross(out).length() <= eps {
                    continue;
                }
                let ends = edge.edge().ends();
                at_joint |= ends.contains(&joint);
                if ends.contains(&tip) {
                    tips.insert(slant.id());
                }
            }
        }
    }
    along.map_or(at_joint, |f| tips.contains(&f)).then_some(())
}

/// Resume the sweep of a split rim in either direction, up to the
/// next parallel level. The ordinary step rules own that level.
pub(crate) fn across_shelf(
    b: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let &[(id, d)] = asks else { return Ok(None) };
    let Some(end) = b.face(id) else {
        return Ok(None);
    };
    let Some((_, out)) = outward_plane(end) else {
        return Ok(None);
    };
    let zone = b.resolution().zone().mm();
    let distance = d.mm();
    if !distance.is_finite() || distance.abs() <= zone || end.loops().count() != 1 {
        return Ok(None);
    }
    let mut budget = cx.budget();
    // An unfinished probe picked no construction. Leave the spent
    // work on the caller's meter, and always propagate a stop.
    match super::end::scan(cx, &mut budget, |tick| split_shelf(b, end, out, tick)) {
        Ok(Some(())) => {}
        Ok(None) | Err(OffsetError::Exhausted) => return Ok(None),
        Err(e) => return Err(e),
    }
    let planar = super::end::scan(cx, &mut budget, |tick| {
        crate::planar::takes_counted(b, asks, tick).then_some(())
    })?;
    if planar.is_none()
        || level(end, b, distance.signum())
            .is_some_and(|levels| levels.next <= distance.abs() + zone)
    {
        return Ok(None);
    }
    let outline = super::end::scan(cx, &mut budget, |tick| straight_spans(b, end, out, tick))?
        .ok_or_else(|| super::topology(&[id]))?;
    let mut made = advance_in(
        b,
        (id, &own_faces(b, end)),
        (&outline.pieces, &[]),
        Some((&outline.drawn, &outline.placed)),
        distance,
        cx,
        &mut budget,
    )?;
    made.report.closed = passed(b, &[(id, distance)], &made);
    cx.metered(&mut budget, |cx| {
        crate::join::gate_moved(&mut made.body, cx)
    })?;
    Ok(Some(made))
}

/// The same axes near zero for drawing and on the end for sweeping.
/// Keep the region in the placed frame for subsequent contact tests.
struct Shelf {
    pieces: Vec<Piece>,
    drawn: Frame,
    placed: Frame,
}

/// A joint marks a change of neighbour on the stock, not a corner of
/// the tool. Extruding it as a corner would leave a strip and two new
/// seams at the old location of the joint. Intersect each wall normal
/// with the end plane to read the direction even on very short spans.
/// Only the tool is drawn anew. The stock retains its complete history.
fn straight_spans(
    b: &Brep,
    end: Face<'_>,
    out: Vec3,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Shelf> {
    let Surface::Plane(plane) = end.surface() else {
        return None;
    };
    let frame = plane.frame();
    let z = frame.z().as_vec();
    let x = frame.x().as_vec();
    let first = end.uses().next()?.start().point();
    let here = first - out * (first - frame.origin()).dot(out);
    let line = |rim: Use<'_>| {
        let side = rim.edge().fins().find(|f| f.face != end.id())?;
        let (_, n) = outward_plane(b.face(side.face)?)?;
        Some(n.cross(out).normalized()?.as_vec())
    };
    // Two distant rounded vertices give a poor direction for a
    // short side. Meet the supporting lines in local coordinates so
    // the next edit still sees a straight run at a change of wall.
    let mut sides = Vec::new();
    for rim in end.uses() {
        tick()?;
        let next = line(rim.next())?;
        if line(rim)?.cross(next).length() > 64. * f64::EPSILON {
            sides.push((rim.end().point() - here, next));
        }
    }
    if sides.len() < 3 {
        return None;
    }
    let mut corners = Vec::with_capacity(sides.len());
    for (&(p, u), &(q, v)) in sides.iter().zip(sides.iter().cycle().skip(1)) {
        tick()?;
        let det = u.cross(v).dot(out);
        if det.abs() <= 64. * f64::EPSILON {
            return None;
        }
        let a = p + u * ((q - p).cross(v).dot(out) / det);
        let corner = a - out * a.dot(out);
        if (corner - q).length() > b.resolution().zone().mm() {
            return None;
        }
        corners.push(corner.to_point());
    }
    let unit = Extent1d::new(0., 1.)?;
    let pairs = corners.iter().zip(corners.iter().cycle().skip(1));
    let pieces = pairs
        .map(|(&p, &q)| {
            tick()?;
            let segment = scx_curve::Line::new(p, q - p).ok()?;
            Some((Curve::Line(segment), unit))
        })
        .collect::<Option<_>>()?;
    Some(Shelf {
        pieces,
        drawn: Frame::new(Point3::new(0., 0., 0.), z, x)?,
        placed: Frame::new(here, z, x)?,
    })
}

/// A box has no shelf. Both probes must still count the edges they
/// read, and a stopped probe must not select the next construction.
#[test]
#[allow(clippy::unwrap_used)]
fn a_declined_shelf_probe_counts_its_walk_and_obeys_a_stop() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::budget::Stop;
    let doc = Document::default();
    let frame = Frame::new(Point3::new(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
    let body = scx_make::block(
        &frame,
        [Length::from_mm(10.); 3],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let asks = [(body.faces().next().unwrap().id(), Length::from_mm(-1.))];
    let mut pc = PlainCx::new();
    let mut budget = Budget::unlimited();
    assert!(
        at_shelf(&body, &asks, &mut pc.cx(&doc), &mut budget)
            .unwrap()
            .is_none()
    );
    assert_eq!(budget.used(), 4 + 4 * 4);
    assert_eq!(pc.charged(), budget.used());
    assert!(
        across_shelf(&body, &asks, &mut pc.cx(&doc))
            .unwrap()
            .is_none()
    );
    assert_eq!(pc.charged(), budget.used() + 4);
    let mut limited = PlainCx::with_budget(1);
    assert!(
        across_shelf(&body, &asks, &mut limited.cx(&doc))
            .unwrap()
            .is_none()
    );
    assert_eq!(limited.charged(), 2);
    // On a hit the final planar scan visits six faces and twelve edges.
    // The last edge must not be read for free, nor must exhaustion look
    // like a declined probe.
    let mut metered = PlainCx::new();
    let mut remaining = Budget::new(17);
    assert!(matches!(
        super::end::scan(&mut metered.cx(&doc), &mut remaining, |tick| {
            crate::planar::takes_counted(&body, &asks, tick).then_some(())
        }),
        Err(OffsetError::Exhausted)
    ));
    assert_eq!(metered.charged(), 18);
    let mut exact = Budget::new(18);
    assert_eq!(
        super::end::scan(&mut metered.cx(&doc), &mut exact, |tick| {
            crate::planar::takes_counted(&body, &asks, tick).then_some(())
        })
        .unwrap(),
        Some(())
    );
    assert_eq!(exact.used(), 18);
    // Four sides, four corners and four segments in the outline.
    let end = body.face(asks[0].0).unwrap();
    let (_, out) = outward_plane(end).unwrap();
    let outline = |tick: &mut dyn FnMut() -> Option<()>| straight_spans(&body, end, out, tick);
    for last in [3, 7, 11] {
        let mut short = Budget::new(last);
        assert!(matches!(
            super::end::scan(&mut metered.cx(&doc), &mut short, outline),
            Err(OffsetError::Exhausted)
        ));
    }
    let mut full = Budget::new(12);
    assert!(
        super::end::scan(&mut metered.cx(&doc), &mut full, outline)
            .unwrap()
            .is_some()
    );
    assert_eq!(full.used(), 12);
    let stop = Stop::new();
    stop.set();
    let cx = &mut pc.cx_stopping(&doc, &stop);
    assert!(matches!(
        super::end::scan(cx, &mut budget, outline),
        Err(OffsetError::Stopped)
    ));
    assert!(matches!(
        across_shelf(&body, &asks, cx),
        Err(OffsetError::Stopped)
    ));
    assert!(matches!(
        at_shelf(&body, &asks, cx, &mut budget),
        Err(OffsetError::Stopped)
    ));
}
