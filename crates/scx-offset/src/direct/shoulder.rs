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
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::{budget::Budget, extent3d::Extent3d, units::Length};
use scx_planar::{CurveRegion, Region};
use std::collections::BTreeMap;
use std::sync::Arc;

pub(super) fn neighbours(face: Face<'_>) -> BTreeSet<FaceId> {
    face.uses()
        .flat_map(|u| u.edge().fins())
        .map(|f| f.face)
        .filter(|&id| id != face.id())
        .collect()
}

/// Asked for a unit of work before each read, by [`super::end::scan`]: `None` ends the read.
pub(super) type Tick<'t> = dyn FnMut() -> Option<()> + 't;

/// The faces beside each face of one body, read once. The first read of a face pays for every
/// side of its edges, a later one for the lookup; who walks the answer pays for each step.
#[derive(Default)]
pub(super) struct Beside(BTreeMap<FaceId, Arc<BTreeSet<FaceId>>>);

impl Beside {
    pub(super) fn of(
        &mut self,
        face: Face<'_>,
        tick: &mut Tick<'_>,
    ) -> Option<Arc<BTreeSet<FaceId>>> {
        tick()?;
        if let Some(near) = self.0.get(&face.id()) {
            return Some(Arc::clone(near));
        }
        let mut near = BTreeSet::new();
        for u in face.uses() {
            for f in u.edge().fins() {
                tick()?;
                if f.face != face.id() {
                    near.insert(f.face);
                }
            }
        }
        let near = Arc::new(near);
        self.0.insert(face.id(), Arc::clone(&near));
        Some(near)
    }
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
///
/// A gap of exactly the resolution is one, so an end that stops that far
/// short of a shelf has not reached it. Every shelf is read, not the
/// first one found alone: one the end just touches or passes by a film
/// says nothing of the next.
pub(crate) fn at_shelf(
    b: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Reached>, OffsetError> {
    super::end::scan(cx, budget, |tick| reached(b, asks, tick))
}

/// What rounding can add to the distance of two places by `p`.
fn rounding_at(p: Point3) -> f64 {
    2. * rounding_of_copies(p.x.abs().max(p.y.abs()).max(p.z.abs())).mm()
}

/// What storing two places in doubles can add to their distance along `n`:
/// half a last digit of each coordinate, by its share of `n`. A coordinate
/// across `n` adds nothing. This is far below [`rounding_at`], which also
/// covers what was computed on the way to a place.
fn stored_along(n: Vec3, places: [Point3; 2]) -> f64 {
    let one = |p: Point3| n.x.abs() * p.x.abs() + n.y.abs() * p.y.abs() + n.z.abs() * p.z.abs();
    0.5 * f64::EPSILON * places.map(one).iter().sum::<f64>()
}

/// The end that reaches a shelf ([`at_shelf`]).
#[derive(Clone, Copy)]
pub(crate) struct Reached {
    pub(crate) end: FaceId,
    /// It passes a shelf by more than the resolution, or stops at its
    /// tip. Where it passes none by more, what stands beside the shelf
    /// is a strip no higher than the resolution.
    pub(crate) clear: bool,
    /// The plain sweep can't be read beside a tip of a shelf: the end
    /// starts the resolution short of the near one, or stops just past it
    /// ([`corner_too_small`]) or where the wall under the shelf ends
    /// ([`scx_local::leaves_a_stub`]).
    /// Anywhere else the sweep is the move.
    pub(crate) near_tip: bool,
    /// Of an end and the wall at the shelf's far end pulled together: it
    /// passes the place where the shelf ends on that wall once moved, by
    /// the resolution or more. The shelf's edge is then gone from between
    /// the two, which one winding of the body can't close.
    pub(crate) crossed: bool,
}

/// Whether the corner of a wall that the end cuts off at the shelf's tip
/// `at` is too small for the Boolean. `legs` are the wall's two edges
/// there and `past` is how far the end goes past the tip. The new rim runs
/// across the corner from the one leg to the other, and is told in or out
/// of the body by its middle. Within the resolution of a leg that lies on
/// the body's own edge and says neither. This asks what the Boolean asks:
/// another place on the rim may well clear both legs.
///
/// Where a leg ends before the rim reaches it, the wall has another
/// corner in the way and the rim is not this one: the answer is no, and
/// the move is left to the plain sweep.
///
/// At a square corner whose shelf rises at an angle `t`, that is where
/// `past` is no more than twice the resolution times the greater of
/// `sin t` and `cos t`.
fn corner_too_small(at: Point3, legs: [Vec3; 2], out: Vec3, past: f64, zone: f64) -> bool {
    let cut = legs.map(|leg| {
        let rise = -leg.dot(out);
        (rise > 0. && past <= rise).then(|| leg * (past.max(0.) / rise))
    });
    // An edge that doesn't lead ahead, or not far enough, isn't cut.
    let [Some(p), Some(q)] = cut else {
        return false;
    };
    let reach = zone + rounding_at(at);
    let off = |a: Vec3, leg: Vec3| 0.5 * a.cross(leg).length() <= reach * leg.length();
    off(q, legs[0]) || off(p, legs[1])
}

fn reached(
    b: &Brep,
    asks: &[(FaceId, Length)],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Reached> {
    let zone = b.resolution().zone().mm();
    let eps = 64. * f64::EPSILON;
    if !matches!(asks.len(), 1 | 2)
        || !asks
            .iter()
            .all(|(_, d)| d.mm().is_finite() && d.mm() <= -zone)
    {
        return None;
    }
    let mut boxed = false;
    let mut reaches = |&(id, d): &(FaceId, Length)| -> Option<Reached> {
        let end = b.face(id)?;
        let (_, out) = outward_plane(end)?;
        if end.loops().nth(1).is_some() {
            return None;
        }
        let other = |u: Use<'_>| {
            u.edge()
                .fins()
                .find(|f| f.face != u.face().id())
                .map(|f| f.face)
        };
        let (mut met, mut clear, mut near_tip, mut crossed) = (false, false, false, false);
        for rim in end.uses() {
            tick()?;
            let wall = b.face(other(rim)?)?;
            let (_, normal) = outward_plane(wall)?;
            if normal.dot(out).abs() > eps {
                return None;
            }
            if (clear && near_tip && (crossed || asks.len() == 1))
                || asks.iter().any(|a| a.0 == wall.id())
            {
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
                let near = if h < k { left } else { right };
                // How far the end goes past the tip, and what the
                // rounding of the two points may add to that.
                let past = -d.mm() - first;
                let rounding = rounding_at(a).max(rounding_at(near));
                if first <= 0. || past < -rounding || (h - k).abs() <= zone {
                    continue;
                }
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
                let mut ends = f64::INFINITY;
                if asks.len() == 2 {
                    let foot = if h < k { side.next() } else { side.prev() };
                    let at = other(foot)?;
                    let Some(&(_, shift)) = asks.iter().find(|ask| ask.0 == at && at != id) else {
                        continue;
                    };
                    let (p, n) = outward_plane(b.face(at)?)?;
                    let run = (p - near).dot(n);
                    ends = first + (h - k).abs() * (1. + shift.mm() / run);
                    if run + shift.mm() <= zone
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
                if n.dot(out) <= eps || n.cross(out).length() <= eps {
                    continue;
                }
                // Which loop is the outer one is read round the loop.
                for _ in side.lp().uses() {
                    tick()?;
                }
                if side.lp().record().is_outer(wall.surface()) == Some(true) {
                    met = true;
                    crossed |= -d.mm() - ends >= zone - rounding;
                    // How far the end goes past the tip is how high the
                    // strip beside the shelf stands on it: more than the
                    // resolution is kept, wherever the body lies.
                    clear |= past <= rounding || past > zone + stored_along(out, [a, near]);
                    // A tip just the resolution ahead of where the end
                    // starts is one place with the tool's rim there.
                    near_tip |= first <= zone + rounding;
                    // The wall's edges on from the two tips.
                    let [on, foot] = if h < k {
                        [side.prev(), side.next()]
                    } else {
                        [side.next(), side.prev()]
                    };
                    let beyond = |u: Use<'_>, tip: Point3| {
                        let [p, q] = [u.start().point(), u.end().point()];
                        if p.distance(tip) > q.distance(tip) {
                            p - tip
                        } else {
                            q - tip
                        }
                    };
                    let tip = if h < k { right } else { left };
                    near_tip |=
                        corner_too_small(near, [tip - near, beyond(on, near)], out, past, zone);
                    // Where the wall leads back from the far tip to the
                    // end, no more of it is left past that tip. At the
                    // resolution whole, past the tip or short of it, the
                    // join can't tell what is left from nothing and could
                    // leave out a strip that has to stay: there the
                    // sweep's own refusal stands.
                    if beyond(foot, tip).dot(out) > 0. {
                        // The body's box is read for it, paid by what a
                        // first read of it reads, once for all corners.
                        if !boxed {
                            b.read_boxes_by(|n| (0..n).try_for_each(|_| tick().ok_or(())))
                                .ok()?;
                            boxed = true;
                        }
                        let reach = scx_local::resolution_along(b, out);
                        let left = h.max(k) + d.mm();
                        let more = rounding_at(a).max(rounding_at(tip));
                        near_tip |= left > more - zone
                            && (left - zone).abs() > more
                            && scx_local::leaves_a_stub([left - more, left + more], reach);
                    }
                    if clear && near_tip && (crossed || asks.len() == 1) {
                        break;
                    }
                }
            }
        }
        met.then_some(Reached {
            end: id,
            clear,
            near_tip,
            crossed,
        })
    };
    let mut ends = asks.iter().filter_map(&mut reaches);
    let one = ends.next()?;
    (ends.next().is_none() && crate::planar::takes_counted(b, asks, tick)).then_some(one)
}

/// Where one pick is the end and the other the wall that bounds both
/// it and the shelf, trim the wall to its new support before sweeping
/// the end. Otherwise the sweep cuts stock beyond the new outline.
/// The two single-face joins cannot enter this two-pick rule again.
/// Short of the place where the shelf ends on the moved wall one winding
/// moves both ([`Reached::crossed`]).
pub(crate) fn pull_pair(
    b: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<crate::Offset>>, OffsetError> {
    let [a, z] = asks else { return Ok(None) };
    let mut budget = cx.budget();
    let Some(Reached {
        end: id,
        crossed: true,
        ..
    }) = at_shelf(b, asks, cx, &mut budget)?
    else {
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

/// How the walls beside an end stand to it.
pub(super) enum Walls {
    /// One is not square to it, or a face there is not read.
    Leaning,
    Square(Levels),
}

impl Walls {
    pub(super) fn square(self) -> Option<Levels> {
        match self {
            Self::Leaning => None,
            Self::Square(levels) => Some(levels),
        }
    }
}

/// `None` where `tick` ended the read.
pub(super) fn level(
    end: Face<'_>,
    b: &Brep,
    direction: f64,
    beside: &mut Beside,
    tick: &mut Tick<'_>,
) -> Option<Walls> {
    let Some((p, out)) = outward_plane(end) else {
        return Some(Walls::Leaning);
    };
    let eps = 64. * f64::EPSILON;
    let mut next = f64::INFINITY;
    let mut treads = Vec::new();
    // Every wall is asked before the faces beyond any are read: an end with a leaning wall is
    // told by its own edges, however many faces its other walls meet.
    let mut walls = Vec::new();
    for &w in beside.of(end, tick)?.iter() {
        tick()?;
        let Some(wall) = b.face(w) else {
            return Some(Walls::Leaning);
        };
        match wall.surface() {
            Surface::Plane(t) if t.frame().z().as_vec().dot(out).abs() <= eps => {}
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(out).length() <= eps => {}
            _ => return Some(Walls::Leaning),
        }
        walls.push(wall);
    }
    for wall in walls {
        for &g in beside.of(wall, tick)?.iter() {
            tick()?;
            if g == end.id() {
                continue;
            }
            let Some(face) = b.face(g) else {
                return Some(Walls::Leaning);
            };
            let Some((q, n)) = outward_plane(face) else {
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
    Some(Walls::Square(Levels { next, treads }))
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
    own_faces_counted(b, end, &mut || Some(())).unwrap_or_default()
}

/// [`own_faces`], each face of the body paid for before it is read. `None` only where `tick` halts it.
fn own_faces_counted(
    b: &Brep,
    end: Face<'_>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<BTreeSet<FaceId>> {
    let own = lump(end);
    let mut faces = BTreeSet::new();
    for f in b.faces() {
        tick()?;
        if own.is_some() && lump(f) == own {
            faces.insert(f.id());
        }
    }
    Some(faces)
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

/// Asks whether the end `end`, the floor of a hollow, goes up onto `to` past the lowest place of a rim that a chamfer
/// or a round leads down to ([`scx_local::past_rim`]), in `made`, the body with `tool` added.
///
/// # Errors
///
/// [`scx_local::MoveRefusal::PastRim`] where it does; [`OffsetError::Stopped`] and the budget's exhaustion.
// perf: only where a wall round the end goes on past it, the faces beside that wall in `made`.
fn past_rim(
    b: &Brep,
    (end, to): (Face<'_>, &Surface),
    tool: &Prism,
    made: &Done<Moved>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(), OffsetError> {
    let along = end
        .uses()
        .filter(|u| scx_local::runs_along(b, u.edge().id(), true));
    let walls: BTreeSet<FaceId> = along
        .flat_map(|u| u.edge().fins())
        .map(|x| x.face)
        .filter(|&f| f != end.id())
        .collect();
    if walls.is_empty() {
        return Ok(());
    }
    let sides: BTreeSet<FaceId> = tool
        .body
        .faces()
        .map(Face::id)
        .filter(|f| !tool.caps.contains(f))
        .collect();
    let of = |o: &Origin| matches!(o, Origin::Operand(_, Entity::Face(f)) if sides.contains(f));
    let faces = &made.changes.faces;
    let mut fills: BTreeSet<FaceId> = walls.iter().flat_map(|&w| faces.kept(w)).collect();
    fills.extend(
        faces
            .created
            .iter()
            .filter(|c| c.1.iter().any(of))
            .map(|c| c.0),
    );
    let with = [(end.id(), to.clone())];
    let spent = budget.used();
    let mut meter = scx_local::Meter::new(budget, cx.stop);
    let rim = scx_local::past_rim(&made.body, &fills, &with, &mut meter);
    cx.scratch.note_charged(budget.used() - spent);
    match rim.map_err(OffsetError::Local)? {
        Some(rim) => Err(OffsetError::Local(
            scx_local::LocalRefusal::Move(scx_local::MoveRefusal::PastRim {
                faces: vec![end.id()],
                rim,
            })
            .into(),
        )),
        None => Ok(()),
    }
}

/// [`advance`] over `outline`, in the support's plane, for the support's
/// own. The gaps of it with a corner in `spared` have something standing in them that touches their walls.
///
/// # Errors
///
/// The Booleans, [`scx_local::MoveRefusal::PassesEnd`] where the sweep would leave a post under a
/// hole of the end or a pit over a boss on it, and [`scx_local::MoveRefusal::PastRim`] where the floor of a hollow
/// would go past the lowest place of a sloping rim.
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
    if distance > 0. {
        past_rim(b, (face, &plane), &tool, &made, cx, budget)?;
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
    let mut budget = cx.budget();
    let read = super::end::scan(cx, &mut budget, |tick| {
        level(end, b, 1., &mut Beside::default(), tick)
    })?;
    let Some(Levels {
        next: first,
        treads,
    }) = read.and_then(Walls::square)
    else {
        return Ok(None);
    };
    if treads.is_empty() || travel + zone < first {
        return Ok(None);
    }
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
/// How far the normals of two walls beside `end` may turn and the walls
/// be taken for one plane. A Boolean writes a new piece of a wall through
/// its own corners, so its normal is off by what rounding moves these over
/// the piece's length. This allows that over the end's longest side only:
/// a short piece far from the origin can turn by more, and such a split
/// stays unrecognised and goes to the other routes. A wider angle would
/// not tell it from a wall that leans, which over a long side is no
/// rounding.
fn one_wall(end: Face<'_>, tick: &mut dyn FnMut() -> Option<()>) -> Option<f64> {
    let (mut long, mut rounding) = (0_f64, 0_f64);
    for rim in end.uses() {
        tick()?;
        let [p, q] = [rim.start().point(), rim.end().point()];
        long = long.max(p.distance(q));
        rounding = rounding.max(rounding_at(p));
    }
    Some(64. * f64::EPSILON + rounding / long)
}

/// Look for a sloping face at the joint. At the far limit the slope
/// itself borders the end, at the other tip of one of those spans.
/// A bevel elsewhere on the rim must keep its own construction.
///
/// Where an edge at the joint or the tip rises from the end by no more
/// than the resolution, its other corner is within reach of the tool's
/// own cap, and a Boolean can't tell the two apart: such a rim is
/// [`Rim::Low`], and left to the other routes. So is one that is as low as that once the end has
/// gone `travel` out of the stock with its walls (`extends`): a union to there takes the strip away
/// with the split. And so is one whose slope a move out passes by less than the resolution.
///
/// `travel` is the end's own, out of the stock, or 0 to read the rim as it stands.
fn split_shelf(
    b: &Brep,
    end: Face<'_>,
    out: Vec3,
    travel: f64,
    extends: bool,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Rim> {
    let eps = 64. * f64::EPSILON;
    let on = if extends { travel } else { 0. };
    let (level, _) = outward_plane(end)?;
    let rounding = rounding_at(end.uses().next()?.start().point());
    let zone = b.resolution().zone().mm();
    let film = zone + rounding;
    let turn = one_wall(end, tick)?;
    let other = |u: Use<'_>| {
        let f = u.edge().fins().find(|f| f.face != u.face().id())?;
        b.face(f.face)
    };
    let mut at_joint = None;
    let (mut lead, mut behind, mut off, mut narrow) = (0_f64, 0_f64, 0_f64, false);
    let mut starts = BTreeSet::new();
    let mut slopes = BTreeSet::new();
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
        if wall.id() == next.id() || n.cross(outward_plane(next)?.1).length() > turn {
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
                let ends = edge.edge().ends();
                if ends.contains(&joint) || ends.contains(&tip) {
                    let rise = (edge.start().point() - edge.end().point()).dot(out).abs();
                    if rise <= film || (on + rounding < rise && rise <= on + film) {
                        return Some(Rim::Low);
                    }
                }
                let (on_slope, slope) = outward_plane(slant)?;
                // How far a move out goes past the far end of an edge of a slanting face: by less
                // than the resolution it would leave a strip of the slope beyond. A side of the
                // tool lies on a face that is square to the end, and leaves none.
                let far = [edge.start(), edge.end()].map(|v| (v.point() - level).dot(out));
                let past = travel - far[0].max(far[1]);
                if (ends.contains(&joint) || ends.contains(&tip))
                    && slope.dot(out).abs() > eps
                    && travel > 0.
                    && past > rounding
                    && past < zone - rounding
                {
                    return Some(Rim::Low);
                }
                if ends.contains(&joint)
                    && slope.dot(out).abs() > eps
                    && slope.cross(out).length() > eps
                {
                    let at = rim.end().point();
                    let way = if travel < 0. { -1. } else { 1. };
                    off = off
                        .max(way * (on_slope - at).dot(slope) / slope.dot(out))
                        .max(way * (at - level).dot(out));
                }
                if slope.dot(out) <= eps || slope.cross(out).length() <= eps {
                    continue;
                }
                if ends.contains(&joint) || ends.contains(&tip) {
                    slopes.insert(slant.id());
                }
                if ends.contains(&joint) {
                    let far = [edge.start(), edge.end()]
                        .into_iter()
                        .find(|v| v.id() != joint)?;
                    let at = rim.end().point();
                    let run = far.point() - at;
                    behind = behind.max((on_slope - at).dot(slope) / slope.dot(out));
                    let ahead = run.dot(out) < 0.;
                    if ahead {
                        starts.insert(joint);
                        lead = lead.max((level - at).dot(out));
                        let left = (level - far.point()).dot(out) + travel;
                        narrow |= run.cross(out).length() <= film && left < -rounding;
                        // What stays is just as high as the resolution, and the tool hardly
                        // thicker: which side of it a corner of the tool comes to is rounding.
                        narrow |= travel < 0.
                            && travel >= -2. * zone - rounding
                            && (left - zone).abs() <= rounding;
                    }
                    at_joint = Some(ahead && at_joint != Some(false));
                }
                if ends.contains(&tip) {
                    tips.insert(slant.id());
                }
            }
        }
    }
    // Whether a slope runs on past the wall it splits, through one that is not parallel to it.
    let mut walls = BTreeSet::new();
    if !slopes.is_empty() {
        for rim in end.uses() {
            tick()?;
            walls.insert(other(rim)?.id());
        }
    }
    let mut through = false;
    for &slope in &slopes {
        let mut met: Option<Vec3> = None;
        for edge in b.face(slope)?.uses() {
            tick()?;
            let wall = other(edge)?;
            if walls.contains(&wall.id()) {
                let (_, n) = outward_plane(wall)?;
                through |= met.is_some_and(|m| m.cross(n).length() > turn);
                met.get_or_insert(n);
            }
        }
    }
    match along {
        None => at_joint.map(|ahead| Rim::Square {
            ahead,
            through,
            // Where the slope starts at one wall alone, its foot ends inside the end, and the tool
            // meets that corner; from wall to wall there is none.
            lead: if starts.len() == 1 { lead } else { 0. },
            behind,
            off,
            narrow,
        }),
        Some(f) => tips.contains(&f).then_some(Rim::Sloped { through }),
    }
}

/// Whether a sweep of an end at `p` by `d` is no thicker than `times` the resolution, to the
/// rounding.
fn thin(b: &Brep, d: Length, times: f64, p: Point3) -> bool {
    d.mm().abs() <= times * b.resolution().zone().mm() + rounding_at(p)
}

/// A rim that a slope splits ([`split_shelf`]).
#[derive(Clone, Copy, PartialEq)]
enum Rim {
    /// Every wall is square to the end, and the slope starts at the joint: into the stock where it
    /// is `ahead`, else the end has passed it. The slope may run `through` another wall as well.
    Square {
        ahead: bool,
        through: bool,
        /// How far ahead of the end's plane the slope starts, in mm, where it starts at one wall
        /// alone. A joint is sewn into the rim from up to the resolution away.
        lead: f64,
        /// How far out of the stock from the joint the slope's own plane lies, in mm. A tip that
        /// is cut away with a small step leaves the joint in its place, off the slope.
        behind: f64,
        /// How far the joint stands off the end's plane, or a slanting face off the joint, on the
        /// way the end goes, in mm: up to the resolution, where a tip was sewn into the rim. The
        /// tool's corner is that much nearer to it than the travel is long.
        off: f64,
        /// What is left of the slope is no wider than the resolution, and the end goes past it:
        /// both corners of the tool there are within reach of the slope's one edge. Or a move in
        /// by no more than twice the resolution leaves just the resolution of it.
        narrow: bool,
    },
    /// The slope is itself a wall of the end.
    Sloped { through: bool },
    /// An edge at the split is no higher than the resolution.
    Low,
}

impl Rim {
    /// How many times the resolution a move of the end, `outward` or in, may be for the sweep to
    /// have no tool for it.
    fn no_tool(self, outward: bool) -> f64 {
        let corner = match self {
            Self::Square { ahead, through, .. } => {
                if outward {
                    through
                } else {
                    ahead
                }
            }
            Self::Sloped { through } => outward && through,
            Self::Low => false,
        };
        if corner { 2. } else { 1. }
    }
}

/// Whether `asks` moves an end along a rim that a slope splits by too little for the sweep of
/// [`across_shelf`], which leaves just these moves: the tool would be [`thin`]. The face offset
/// winds the planes and needs no tool.
///
/// Towards a slope that starts at the joint, and back from one that runs through another wall, the
/// tool has a corner on the slope itself, whose reach and that of the cap across from it touch up
/// to twice the resolution. Into the stock a rim that is `Low` is the
/// ordinary steps': they take the split out as well.
pub(super) fn too_thin_to_sweep(
    b: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let &[(id, d)] = asks else { return Ok(false) };
    let Some(end) = b.face(id) else {
        return Ok(false);
    };
    let Some((_, out)) = outward_plane(end) else {
        return Ok(false);
    };
    let Some(at) = end.uses().next().map(|u| u.start().point()) else {
        return Ok(false);
    };
    if d == Length::ZERO || end.loops().nth(1).is_some() || !thin(b, d, 2., at) {
        return Ok(false);
    }
    let rim = super::end::scan(cx, budget, |tick| split_shelf(b, end, out, 0., false, tick))?;
    let outward = d.mm() > 0.;
    // Going back, the tool reaches from the corner that stands ahead of the end.
    let deep = match rim {
        Some(Rim::Square {
            through: true,
            lead,
            ..
        }) if outward && !thin(b, d, 1., at) => d + Length::from_mm(lead),
        _ => d,
    };
    let offset = rim
        .is_some_and(|rim| (outward || rim != Rim::Low) && thin(b, deep, rim.no_tool(outward), at));
    if !offset {
        return Ok(false);
    }
    let planar = super::end::scan(cx, budget, |tick| {
        crate::planar::takes_counted(b, asks, tick).then_some(())
    })?;
    Ok(planar.is_some())
}

/// Resume the sweep of a split rim in either direction, up to the
/// next parallel level. The ordinary step rules own that level, and a
/// sweep by so little that the tool is too thin to be told from the
/// stock ([`too_thin_to_sweep`]).
///
/// `extends` says that the walls run on with the end, as an offset out
/// of the stock has them: a wall that slopes then leaves the sweep, so
/// only a rim whose walls are all square is taken.
pub(crate) fn across_shelf(
    b: &Brep,
    asks: &[(FaceId, Length)],
    extends: bool,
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
    let Some(at) = end.uses().next().map(|u| u.start().point()) else {
        return Ok(None);
    };
    if !distance.is_finite() || end.loops().nth(1).is_some() || thin(b, d, 1., at) {
        return Ok(None);
    }
    let mut budget = cx.budget();
    // A search cut short has not found that there is no shelf.
    let rim = super::end::scan(cx, &mut budget, |tick| {
        split_shelf(b, end, out, distance, extends, tick)
    })?;
    let sweeps = match rim {
        None | Some(Rim::Low | Rim::Square { narrow: true, .. }) => false,
        // The tool's corner on the slope is met where the slope starts, not at the end's plane.
        Some(Rim::Square {
            ahead: true, lead, ..
        }) if distance < 0. => distance + lead < -2. * zone - rounding_at(at),
        Some(Rim::Square {
            through: true,
            lead,
            behind,
            ..
        }) if distance > 0. => distance + lead - behind > 2. * zone + rounding_at(at),
        Some(Rim::Square { off, .. }) => distance.abs() - off > zone + rounding_at(at),
        Some(rim @ Rim::Sloped { .. }) => !extends && !thin(b, d, rim.no_tool(distance > 0.), at),
    };
    if !sweeps {
        return Ok(None);
    }
    let planar = super::end::scan(cx, &mut budget, |tick| {
        crate::planar::takes_counted(b, asks, tick).then_some(())
    })?;
    if planar.is_none() {
        return Ok(None);
    }
    let levels = super::end::scan(cx, &mut budget, |tick| {
        level(end, b, distance.signum(), &mut Beside::default(), tick)
    })?
    .and_then(Walls::square);
    if levels.is_some_and(|levels| levels.next <= distance.abs() + zone) {
        return Ok(None);
    }
    let Some(outline) =
        super::end::scan(cx, &mut budget, |tick| straight_spans(b, end, out, tick))?
    else {
        return Ok(None);
    };
    let Some(own) = super::end::scan(cx, &mut budget, |tick| own_faces_counted(b, end, tick))?
    else {
        return Ok(None);
    };
    let mut made = advance_in(
        b,
        (id, &own),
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

/// Whether the side from `p` to `q`, square to `out`, keeps the `joints` of the rim it stands for,
/// between its corners `from` and `to` there: each within `zone` of the side as it ends, `placed`
/// being what rounding adds where the side is put, and all in order along it. `None` if not.
fn keeps_joints(
    [p, q]: [Point3; 2],
    (from, joints, to): (Vec3, &[Vec3], Vec3),
    out: Vec3,
    (zone, placed): (f64, f64),
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    let run = q - p;
    let (length, way) = (run.length(), run.normalized()?.as_vec());
    let mut last = (from.to_point() - p).dot(way);
    for joint in joints.iter().chain([&to]) {
        tick()?;
        let off = joint.to_point() - p;
        let along = off.dot(way);
        if along <= last {
            return None;
        }
        last = along;
        // How far it stands beside the side, and past its nearer end. How far off the end's plane
        // is the cap's to say, not the side's.
        let beside = off.cross(run).dot(out).abs() / length;
        let past = (-along).max(along - length).max(0.);
        let rounding = gamma(8) * off.length().max(joint.length()) + placed;
        if scx_num::fmath::hypot(beside, past) + rounding > zone {
            return None;
        }
    }
    Some(())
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
///
/// Each joint left out has to lie on the side drawn in its place, within the resolution and in its
/// order: many turns too small to see one by one can add up to a rim that leaves the side.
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
    let turn = one_wall(end, tick)?;
    // Each side by the corner it starts from, its direction and the joints left out along it.
    let mut sides: Vec<(Vec3, Vec3, Vec<Vec3>)> = Vec::new();
    let mut lead = Vec::new();
    for rim in end.uses() {
        tick()?;
        let next = line(rim.next())?;
        let at = rim.end().point() - here;
        if line(rim)?.cross(next).length() > turn {
            sides.push((at, next, Vec::new()));
        } else {
            sides
                .last_mut()
                .map_or(&mut lead, |side| &mut side.2)
                .push(at);
        }
    }
    if sides.len() < 3 {
        return None;
    }
    // The walk began inside the last side.
    sides.last_mut()?.2.append(&mut lead);
    let mut corners = Vec::with_capacity(sides.len());
    for (&(p, u, _), &(q, v, _)) in sides.iter().zip(sides.iter().cycle().skip(1)) {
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
    let placed = gamma(4) * (here - Point3::new(0., 0., 0.)).length();
    let zone = b.resolution().zone().mm();
    // The first corner found ends the first side, so the last one starts it.
    let starts = corners.iter().cycle().skip(corners.len() - 1);
    let rims = sides.iter().zip(sides.iter().cycle().skip(1));
    for (((from, _, joints), (to, ..)), (&p, &q)) in rims.zip(starts.zip(&corners)) {
        if !joints.is_empty() {
            keeps_joints([p, q], (*from, joints, *to), out, (zone, placed), tick)?;
        }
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

/// A block of 60 with a bar out of its right and its back wall whose lower
/// edge rises at 0.45 from (27, 3). The places where the plain sweep stops being
/// readable, and where one winding can't move both picks, are asked just
/// before and just past them.
#[test]
#[allow(clippy::unwrap_used)]
fn a_shelf_says_where_the_plain_sweep_cannot_be_read() {
    use scx_brep::{Document, op::PlainCx};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (sn, cs) = scx_num::fmath::sin_cos(0.45);
    let (along, up) = (Vec3::new(cs, 0., sn), Vec3::new(-sn, 0., cs));
    let mut block = |at: Point3, z: Vec3, x: Vec3, size: [f64; 3]| {
        let frame = Frame::new(at, z, x).unwrap();
        scx_make::block(&frame, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    };
    let stock = block(Point3::ORIGIN, Vec3::Z, Vec3::X, [60.; 3]);
    let bar = block(Point3::new(27., 12., 3.), up, along, [42., 60., 9.]);
    let body = scx_boolean::boolean(&stock, &bar, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let [floor, right] = [-Vec3::Z, Vec3::X].map(|n| {
        body.faces()
            .find(|&f| outward_plane(f).is_some_and(|(_, m)| m.dot(n) > 1. - 1e-9))
            .unwrap()
            .id()
    });
    let mut read = |d: f64, both: bool| {
        let by = Length::from_mm(-d);
        let asks = [(floor, by), (right, by)];
        let asks = asks.get(..if both { 2 } else { 1 }).unwrap();
        at_shelf(&body, asks, cx, &mut Budget::unlimited())
            .unwrap()
            .unwrap()
    };
    let zone = body.resolution().zone().mm();
    let slope = sn / cs;
    // Past the near tip: the new rim's middle is the resolution off the
    // shelf's edge at twice the resolution times cos 0.45.
    let near = 2. * cs;
    // Where the shelf's edge ends on the wall, and on the wall once moved.
    let far = 3. + 33. * slope;
    let moved = far / (1. + slope);
    for (d, near_tip) in [
        (3. + (near - 0.01) * zone, true),
        (3. + (near + 0.01) * zone, false),
        (far - 2.01 * zone, false),
        (far - 1.99 * zone, true),
        (far - 1.01 * zone, true),
        (far - zone, false),
        (far - 0.99 * zone, true),
        (far + 0.99 * zone, true),
        (far + zone, false),
        (far + 1.01 * zone, false),
    ] {
        let one = read(d, false);
        assert_eq!((one.clear, one.near_tip), (true, near_tip), "{d}");
    }
    for (past, clear) in [(0.99999, false), (1.00001, true)] {
        assert_eq!(read(3. + past * zone, false).clear, clear, "{past}");
    }
    // The wall goes on with the end, so the end gains on the slope faster.
    for (past, crossed) in [(0.99, false), (1.01, true)] {
        let d = moved + past * zone / (1. + slope);
        assert_eq!(read(d, true).crossed, crossed, "{d}");
    }
}

/// Two square edges at a tip, the one with a slope of 1 in 2, cut 1.5 times
/// the resolution past it. The middle of the cut is 0.84 of the resolution
/// off the shallow edge. Where that edge is 3 times the resolution long it
/// ends short of the cut, and there is no such corner.
#[test]
fn a_corner_is_only_cut_where_both_its_edges_reach() {
    let zone = 1e-5;
    let small = |long: f64, past: f64| {
        let shallow = Vec3::new(2., 0., 1.) * (long / 5_f64.sqrt());
        let steep = Vec3::new(-10., 0., 20.);
        corner_too_small(
            Point3::ORIGIN,
            [shallow, steep],
            -Vec3::Z,
            past * zone,
            zone,
        )
    };
    assert!(small(10., 1.5));
    assert!(!small(3. * zone, 1.5));
    // The cut meets the shallow edge 3.3541 times the resolution along it.
    assert!(!small(3.354 * zone, 1.5));
    assert!(small(3.355 * zone, 1.5));
    // Twice the resolution times the cosine is where the middle clears.
    assert!(small(10., 1.788));
    assert!(!small(10., 1.79));
}

/// The box of the whole body is paid for before a first read of it, once for
/// two shelves. A bore elsewhere ends the search only after that.
#[test]
#[allow(clippy::unwrap_used)]
fn a_shelf_search_that_misses_late_has_paid_for_the_body() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::{Document, op::PlainCx};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (sn, cs) = scx_num::fmath::sin_cos(0.45);
    let (along, up) = (Vec3::new(cs, 0., sn), Vec3::new(-sn, 0., cs));
    let mut block = |at: Point3, z: Vec3, x: Vec3, size: [f64; 3]| {
        let frame = Frame::new(at, z, x).unwrap();
        scx_make::block(&frame, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    };
    let stock = block(Point3::ORIGIN, Vec3::Z, Vec3::X, [60.; 3]);
    // Through both side walls, so there is a shelf on each.
    let bar = block(Point3::new(27., -5., 3.), up, along, [42., 70., 9.]);
    let axis = Frame::new(Point3::new(10., 30., 40.), Vec3::Z, Vec3::X).unwrap();
    let bore = scx_make::cylinder(&axis, Length::from_mm(3.), Length::from_mm(30.), cx)
        .unwrap()
        .body;
    let plain = boolean(&stock, &bar, BooleanOp::Union, cx).unwrap().body;
    let bored = boolean(&plain, &bore, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let far = 3. + 33. * sn / cs;
    for (body, found) in [(&plain, true), (&bored, false)] {
        let mut box_cost = 0;
        body.compact()
            .0
            .read_boxes_by(|n| {
                box_cost += n as u64;
                Ok::<(), ()>(())
            })
            .unwrap();
        // Asked of a copy that has read none of its boxes.
        let mut ask = |past: f64, budget: &mut Budget| {
            let cold = body.compact().0;
            let floor = cold
                .faces()
                .find(|&f| outward_plane(f).is_some_and(|(_, m)| m.dot(-Vec3::Z) > 1. - 1e-9))
                .unwrap()
                .id();
            let asks = [(floor, Length::from_mm(-(far + past)))];
            at_shelf(&cold, &asks, cx, budget).map(|s| s.is_some())
        };
        let mut all = Budget::unlimited();
        assert_eq!(ask(0., &mut all).unwrap(), found);
        let used = all.used();
        assert!(used > box_cost, "{used} {box_cost}");
        assert!(used < 2 * box_cost, "{used} {box_cost}: read twice");
        for less in [1, used - box_cost, used / 2] {
            assert!(matches!(
                ask(0., &mut Budget::new(used - less)),
                Err(OffsetError::Exhausted)
            ));
        }
        assert_eq!(ask(0., &mut Budget::new(used)).unwrap(), found);
    }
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
        across_shelf(&body, &asks, false, &mut pc.cx(&doc))
            .unwrap()
            .is_none()
    );
    assert_eq!(pc.charged(), budget.used() + 4 + 4);
    let mut limited = PlainCx::with_budget(1);
    assert!(matches!(
        across_shelf(&body, &asks, false, &mut limited.cx(&doc)),
        Err(OffsetError::Exhausted)
    ));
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
    // Four sides, read twice, four corners and four segments in the outline.
    let end = body.face(asks[0].0).unwrap();
    let (_, out) = outward_plane(end).unwrap();
    let outline = |tick: &mut dyn FnMut() -> Option<()>| straight_spans(&body, end, out, tick);
    for last in [3, 7, 11, 15] {
        let mut short = Budget::new(last);
        assert!(matches!(
            super::end::scan(&mut metered.cx(&doc), &mut short, outline),
            Err(OffsetError::Exhausted)
        ));
    }
    let mut full = Budget::new(16);
    assert!(
        super::end::scan(&mut metered.cx(&doc), &mut full, outline)
            .unwrap()
            .is_some()
    );
    assert_eq!(full.used(), 16);
    let stop = Stop::new();
    stop.set();
    let cx = &mut pc.cx_stopping(&doc, &stop);
    assert!(matches!(
        super::end::scan(cx, &mut budget, outline),
        Err(OffsetError::Stopped)
    ));
    assert!(matches!(
        across_shelf(&body, &asks, false, cx),
        Err(OffsetError::Stopped)
    ));
    assert!(matches!(
        at_shelf(&body, &asks, cx, &mut budget),
        Err(OffsetError::Stopped)
    ));
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
fn polygon(corners: &[[f64; 2]]) -> Region {
    use scx_num::vector2d::Point2;
    let next = corners.iter().cycle().skip(1);
    let at = |&[x, y]: &[f64; 2]| Point2::new(x, y);
    let sides = corners.iter().zip(next);
    let sides = sides.map(|(a, b)| scx_planar::Segment::line(at(a), at(b)));
    let res = scx_num::units::Resolution::DEFAULT;
    Region::new(sides.collect(), Vec::new(), res).unwrap()
}

/// The outline of a stock drawn as `corners` and extruded by 10, with its joints redrawn, and how
/// many sides it has.
#[cfg(test)]
#[allow(clippy::unwrap_used)]
fn sides_redrawn(corners: &[[f64; 2]]) -> Option<usize> {
    use scx_brep::{Document, op::PlainCx};
    let doc = Document::default();
    let region = polygon(corners);
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(10.));
    let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc));
    let made = made.unwrap();
    let end = made.body.face(made.faces.end).unwrap();
    assert_eq!(end.uses().count(), corners.len());
    let (_, out) = outward_plane(end).unwrap();
    straight_spans(&made.body, end, out, &mut || Some(())).map(|shelf| shelf.pieces.len())
}

/// Runs in a row, each turned from the last by less than two directions can be told apart, leave
/// the straight side between their ends by more than the resolution in the middle. The first and
/// the last run lie on that side, so its corners say nothing of it. The side is not drawn for
/// them, on either hand. Where they leave it by less, or lie on it, it is drawn.
#[test]
fn a_side_is_not_drawn_past_joints_that_left_it() {
    let run = f64::from(1_u32 << 26);
    let turn = f64::from(1_u32 << 21).recip() / run;
    assert!(turn < 64. * f64::EPSILON);
    // How many turns the runs make to their steepest, how far the middle is off, the sides drawn.
    for (steep, off, sides) in [(5, 1.19e-5, None), (4, 7.6e-6, Some(4))] {
        for hand in [0., 1., -1.] {
            let climb = (0..=steep).chain((0..steep).rev());
            let runs: Vec<i32> = climb.clone().chain(climb.map(|k| -k).skip(1)).collect();
            let mut at = [-f64::from(2 * steep) * run, 0.];
            let (mut corners, mut far) = (vec![at], 0_f64);
            for k in runs {
                at = [at[0] + run, at[1] + hand * f64::from(k) * turn * run];
                far = far.max(at[1].abs());
                corners.push(at);
            }
            assert!(at[1] == 0. && (hand == 0. || far > off));
            corners.extend([[at[0], 1e3], [-f64::from(2 * steep) * run, 1e3]]);
            let want = if hand == 0. { Some(4) } else { sides };
            assert_eq!(sides_redrawn(&corners), want, "{steep} {hand}");
        }
    }
}

/// A joint left out stays within the resolution of the side as it ends, and in order along it.
#[test]
fn joints_left_out_are_held_to_the_side_as_it_ends() {
    let zone = 1e-5;
    let keeps = |joints: &[[f64; 2]], out: Vec3| {
        let joints: Vec<Vec3> = joints.iter().map(|&[x, y]| Vec3::new(x, y, 0.)).collect();
        let side = [Point3::new(0., 0., 0.), Point3::new(8., 0., 0.)];
        let rim = (Vec3::ZERO, &joints[..], Vec3::new(8., 0., 0.));
        keeps_joints(side, rim, out, (zone, 0.), &mut || Some(())).is_some()
    };
    for out in [Vec3::Z, -Vec3::Z] {
        for sign in [1., -1.] {
            assert!(keeps(&[[4., sign * 0.99 * zone]], out));
            // At the resolution itself rounding decides, so the side is not drawn.
            assert!(!keeps(&[[4., sign * zone]], out));
            assert!(!keeps(&[[4., sign * 1.01 * zone]], out));
        }
        assert!(keeps(&[[2., 0.], [4., 0.]], out));
        assert!(!keeps(&[[4., 0.], [2., 0.]], out));
        assert!(!keeps(&[[-1., 0.]], out));
        assert!(!keeps(&[[9., 0.]], out));
    }
}

/// A block of side 10 with `teeth` teeth along the top of its walls at `y = 0` and `y = 10`, a bar
/// through the wall at `y = 10`, and its floor in past the lower tip of the bar's sloping underside.
#[cfg(test)]
#[allow(clippy::unwrap_used)]
fn toothed_shelf(teeth: u32, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let mut corners = vec![[0., 0.], [10., 0.]];
    let step = 10. / f64::from(2 * teeth);
    for i in (0..teeth).rev().map(f64::from) {
        let (from, mid, to) = ((2. * i + 2.) * step, (2. * i + 1.) * step, 2. * i * step);
        corners.extend([[from, 10.], [mid, 10.], [mid, 9.], [to, 9.]]);
    }
    let region = polygon(&corners);
    let upright = Frame::new(Point3::new(0., 0., 0.), -Vec3::Y, Vec3::X).unwrap();
    let span = scx_make::Span::new(Length::from_mm(-10.), Length::ZERO);
    let block = scx_make::extrude(&region, &upright, span, cx).unwrap().body;
    let (s, c) = (5. / 13., 12. / 13.);
    let lean = Frame::new(
        Point3::new(4.5, 4.5, 0.5),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let bar = scx_make::block(&lean, [3.5, 7.5, 1.5].map(Length::from_mm), cx).unwrap();
    let both = scx_boolean::boolean(&block, &bar.body, scx_boolean::BooleanOp::Union, cx).unwrap();
    let body = both.body.compact().0;
    let down = |f: &Face<'_>| outward_plane(*f).is_some_and(|(_, n)| n.z < -0.99999999);
    let floor = body.faces().find(down).unwrap().id();
    let asks = [(floor, Length::from_mm(-1.))];
    let made = crate::offset_faces(&body, &asks, crate::Join::Extend, cx).unwrap();
    let kept = made.changes.faces.kept(floor)[0];
    (made.body.clone(), kept)
}

/// The search for the next level reads every edge of every wall of the end, also of a wall no
/// slope comes near and where there is no level to find. It is paid for before it is read, as is
/// the walk of the lump after it, and a spent budget or a stop there ends the edit.
#[test]
#[allow(clippy::unwrap_used)]
fn the_search_for_a_level_is_paid_for_and_obeys_a_stop() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::budget::Stop;
    type Tick<'a> = dyn FnMut() -> Option<()> + 'a;
    let doc = Document::default();
    let mut searched = Vec::new();
    for teeth in [8, 16] {
        let (body, floor) = toothed_shelf(teeth, &mut PlainCx::new().cx(&doc));
        let end = body.face(floor).unwrap();
        let (_, out) = outward_plane(end).unwrap();
        let by = -0.3;
        let asks = [(floor, Length::from_mm(by))];
        let count = |plan: &dyn Fn(&mut Tick<'_>)| {
            let mut n = 0;
            plan(&mut || {
                n += 1;
                Some(())
            });
            n
        };
        let before = count(&|tick| {
            assert!(split_shelf(&body, end, out, by, false, tick).is_some());
        }) + count(&|tick| assert!(crate::planar::takes_counted(&body, &asks, tick)));
        let level = count(&|tick| {
            let read = level(end, &body, -1., &mut Beside::default(), tick);
            let levels = read.unwrap().square().unwrap();
            assert!(levels.next > 5., "no level near: {}", levels.next);
        });
        let outline = count(&|tick| {
            assert!(straight_spans(&body, end, out, tick).is_some());
        });
        let lump = count(&|tick| {
            assert!(own_faces_counted(&body, end, tick).is_some());
        });
        assert_eq!(lump, body.faces().count() as u64);
        searched.push(level);
        // From the first edge of the search to its last, and the same of the lump's faces.
        let past = before + level + outline;
        for grant in [before, before + level - 1, past, past + lump - 1] {
            let mut limited = PlainCx::with_budget(grant);
            let made = across_shelf(&body, &asks, false, &mut limited.cx(&doc));
            assert!(matches!(made, Err(OffsetError::Exhausted)), "{grant}");
            assert_eq!(limited.charged(), grant + 1);
        }
        let stop = Stop::new();
        let (mut pc, mut budget, mut read) = (PlainCx::new(), Budget::unlimited(), 0);
        let halted = super::end::scan(&mut pc.cx_stopping(&doc, &stop), &mut budget, |tick| {
            self::level(end, &body, -1., &mut Beside::default(), &mut || {
                read += 1;
                if read == level / 2 {
                    stop.set();
                }
                tick()
            })
        });
        assert!(matches!(halted, Err(OffsetError::Stopped)));
        assert_eq!(read, level / 2);
        let made = across_shelf(&body, &asks, false, &mut PlainCx::new().cx(&doc));
        assert!(made.unwrap().is_some());
    }
    // Each tooth gives the two walls four edges more, each read by its two sides and the face across.
    assert_eq!(searched[1] - searched[0], 8 * 2 * 4 * 3);
}
