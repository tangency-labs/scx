// Written for solidcorex. Apache-2.0.
//! Translate parallel ends and their rims without healing and rolling again.
//!
//! Find two transverse cuts in a region containing only straight rulings.
//! Below the first cut nothing moves. Above the second, translate rigidly.
//! In between, stretch along the rulings by a positive factor. This is a
//! homeomorphism within the swept region. Other features may stand
//! above the cut if they are completely outside that region.

use super::{BTreeSet, Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface, Vec3};
use crate::OffsetDefect;
use scx_brep::{
    EdgeId, EdgeShape, FaceSide,
    op::{Event, Report},
};
use scx_curve::Curve;
use scx_local::blend::{Identified, Recognised};
use scx_num::budget::Budget;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::{extent1d::Extent1d, extent3d::Extent3d};
use scx_surface::{Cylinder, Torus};
use std::collections::BTreeMap;

const ANGLE: f64 = 64. * f64::EPSILON;

/// The phase in which the faces beside a cap are read ([`rims`]).
pub(super) const RIM: &str = "slide: beside a cap";

/// The phase in which a carried round is read ([`carried_cut`]).
pub(super) const CARRIED: &str = "slide: a carried round";

/// Only the stationary input to a slide. A drag retains at most one band
/// and never the success of its clearance test.
pub(super) type PreparedBand = std::sync::OnceLock<Box<Band>>;

#[derive(Debug)]
pub(super) struct Band {
    normal: Vec3,
    boxes: Vec<Extent3d>,
    low: f64,
    fixed: Vec<(EdgeId, f64)>,
    fixed_end: f64,
    moving: BTreeSet<FaceId>,
    walls: BTreeSet<FaceId>,
    vertices: BTreeSet<scx_brep::VertexId>,
    rulings: BTreeMap<EdgeId, Ruling>,
}

#[derive(Debug)]
struct Ruling {
    start: bool,
    interval: Extent1d,
    direction: Vec3,
}

struct Slide {
    trims: Vec<(EdgeId, Extent1d)>,
    delta: Vec3,
}

fn wall(s: &Surface, n: Vec3) -> bool {
    match s {
        Surface::Plane(p) => p.frame().z().as_vec().dot(n).abs() <= ANGLE,
        Surface::Cylinder(c) => c.frame().z().as_vec().cross(n).length() <= ANGLE,
        _ => false,
    }
}

// Projection of a world box double counts the width of a tilted
// end. Enclose the lowest height along the slide of the trimmed face
// itself: about an axis, by the box of its copy about the z axis, and
// across the axis by its reach too, which holds for any turn.
fn bottom(f: scx_brep::Face<'_>, n: Vec3, zone: f64) -> Option<f64> {
    let uv = f.uv_box()?;
    let about = |frame: &Frame, upright: Surface, reach: Ivl| {
        let own = upright.box_over(uv)?;
        let (lo, hi) = (own.min(), own.max());
        let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(|d| projection(d.as_vec(), n));
        let across = x * Ivl::new(lo.x, hi.x) + y * Ivl::new(lo.y, hi.y);
        let whole = across_axis(x, y, reach);
        let across = Ivl::new(across.lo.max(whole.lo), across.hi.min(whole.hi));
        Some(projection(frame.origin().to_vec(), n) + across + z * Ivl::new(lo.z, hi.z))
    };
    let range = match f.surface() {
        s @ Surface::Plane(_) => s.range_along(n, uv)?,
        Surface::Cylinder(c) => {
            let upright = Cylinder::new(Frame::WORLD, c.radius(), c.sense()).ok()?;
            let reach = Ivl::from(c.radius().mm());
            about(c.frame(), Surface::Cylinder(upright), reach)?
        }
        Surface::Torus(t) => {
            let upright = Torus::new(Frame::WORLD, t.major(), t.minor(), t.sense()).ok()?;
            let reach = Ivl::from(t.major().mm()) + Ivl::from(t.minor().mm());
            about(t.frame(), Surface::Torus(upright), reach)?
        }
        _ => return None,
    };
    let error = f.rim_accuracy().map_or(0., |r| r.length().mm());
    let bound = range - margin(n, error, zone);
    bound.is_finite().then_some(bound.lo)
}

// What lies within `reach` of an axis, seen along a direction with the
// components `x` and `y` across that axis.
fn across_axis(x: Ivl, y: Ivl, reach: Ivl) -> Ivl {
    (x.square() + y.square()).sqrt() * reach * Ivl::new(-1., 1.)
}

fn projection(p: Vec3, n: Vec3) -> Ivl {
    Ivl::from(p.x) * Ivl::from(n.x)
        + Ivl::from(p.y) * Ivl::from(n.y)
        + Ivl::from(p.z) * Ivl::from(n.z)
}

// Project the same coordinate margins as the world box.
fn margin(n: Vec3, error: f64, zone: f64) -> Ivl {
    (Ivl::from(error) + Ivl::from(zone))
        * (Ivl::from(n.x.abs()) + Ivl::from(n.y.abs()) + Ivl::from(n.z.abs()))
}

// An edge across a wide, tilted base can have box corners above the
// moving end. Enclose the full trimmed line, not just its vertices, and
// the full circle, whichever part of it the edge is.
fn edge_below(e: scx_brep::Edge<'_>, n: Vec3, cut: f64, zone: f64) -> bool {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return false;
    };
    let height = match curve {
        Curve::Line(l) => {
            projection(l.origin().to_vec(), n)
                + projection(l.direction(), n) * Ivl::new(interval.min(), interval.max())
        }
        Curve::Circle(c) => {
            let [x, y] = [c.frame().x(), c.frame().y()].map(|d| projection(d.as_vec(), n));
            projection(c.frame().origin().to_vec(), n)
                + across_axis(x, y, Ivl::from(c.radius().mm()))
        }
        _ => return false,
    };
    let error = e.accuracy().map_or(0., |r| r.acc.length().mm());
    let top = height + margin(n, error, zone);
    top.is_finite() && top.hi < cut
}

fn band(b: &Brep, moving: BTreeSet<FaceId>, n: Vec3) -> Option<Band> {
    let zone = b.resolution().zone().mm();
    let mut edges = BTreeSet::new();
    let mut vertices = BTreeSet::new();
    let mut walls = BTreeSet::new();
    let mut low = f64::INFINITY;
    let mut boxes = Vec::new();
    for &id in &moving {
        let f = b.face(id)?;
        let bx = f.bounding_box()?;
        boxes.push(bx);
        let mut height = f64::INFINITY;
        for p in bx.corners() {
            height = height.min(p.to_vec().dot(n));
        }
        if n.x.abs().max(n.y.abs()).max(n.z.abs()) < 1.
            && let Some(h) = bottom(f, n, zone)
        {
            height = height.max(h);
        }
        low = low.min(height);
        for u in f.uses() {
            let e = u.edge();
            edges.insert(e.id());
            vertices.extend(e.ends());
            walls.extend(e.fins().map(|a| a.face).filter(|id| !moving.contains(id)));
        }
    }
    let mut fixed_edges = Vec::new();
    let mut fixed_end = f64::NEG_INFINITY;
    let mut rulings = BTreeMap::new();
    let high = |bx: Extent3d| {
        bx.corners()
            .iter()
            .map(|p| p.to_vec().dot(n))
            .fold(f64::NEG_INFINITY, f64::max)
    };
    for &id in &walls {
        let f = b.face(id)?;
        if !wall(f.surface(), n) {
            return None;
        }
        for u in f.uses() {
            let e = u.edge();
            if edges.contains(&e.id()) || rulings.contains_key(&e.id()) {
                continue;
            }
            let [a, z] = e.ends().map(|v| vertices.contains(&v));
            if !a && !z {
                fixed_edges.push((e.id(), high(e.bounding_box()?)));
                continue;
            }
            let EdgeShape::Curve {
                curve: Curve::Line(l),
                interval,
            } = e.shape()
            else {
                return None;
            };
            let v = l.direction();
            let fixed = if a { e.end() } else { e.start() };
            if a == z
                // a length inside the resolution says no more than none (row PF8011)
                || e.accuracy()
                    .is_some_and(|r| r.beyond(b.resolution().zone()))
                || v.cross(n).length() > ANGLE * v.length()
            {
                return None;
            }
            fixed_end = fixed_end.max(high(fixed.bounding_box()?));
            rulings.insert(
                e.id(),
                Ruling {
                    start: a,
                    interval: *interval,
                    direction: v,
                },
            );
        }
    }
    (!rulings.is_empty()).then_some(Band {
        normal: n,
        boxes,
        low,
        fixed: fixed_edges,
        fixed_end,
        moving,
        walls,
        vertices,
        rulings,
    })
}

impl Band {
    /// Recheck the whole swept region and the anchored ends at this
    /// displacement. Always measure each new interval from its original.
    fn at(&self, b: &Brep, distance: f64) -> Option<Slide> {
        let n = self.normal;
        let delta = n * distance;
        let zone = b.resolution().zone().mm();
        let cut = self.low + distance.min(0.) - zone;
        if self.fixed_end >= cut {
            return None;
        }
        for &(id, high) in &self.fixed {
            if high >= cut && !edge_below(b.edge(id)?, n, cut, zone) {
                return None;
            }
        }
        let mut sweep: Option<Extent3d> = None;
        for &bx in &self.boxes {
            let end = Extent3d::hull(bx.corners().map(|p| p + delta))?;
            let swept = bx.union(end);
            sweep = Some(sweep.map_or(swept, |prev| prev.union(swept)));
        }
        // Only the swept cap and the strips ending at its boundary
        // change. Their complete travel lies in the hull above. Unboxed
        // faces remain candidates and cannot be silently skipped.
        let sweep = sweep?.expanded(zone)?;
        for f in b.faces_meeting(sweep) {
            if !self.moving.contains(&f.id())
                && !self.walls.contains(&f.id())
                && f.bounding_box()?
                    .corners()
                    .iter()
                    .any(|p| p.to_vec().dot(n) >= cut)
                && bottom(f, -n, zone).is_none_or(|h| -h >= cut)
            {
                return None;
            }
        }
        let mut trims = Vec::with_capacity(self.rulings.len());
        for (&id, r) in &self.rulings {
            let v = r.direction;
            let shift = v.dot(delta) / v.length_squared();
            let range = Extent1d::new(
                r.interval.min() + if r.start { shift } else { 0. },
                r.interval.max() + if r.start { 0. } else { shift },
            )?;
            trims.push((id, range));
        }
        Some(Slide { trims, delta })
    }
}

fn outward(f: scx_brep::Face<'_>) -> Option<Vec3> {
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    let n = p.frame().z().as_vec();
    match (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    ) {
        (false, true) => Some(n),
        (true, false) => Some(-n),
        _ => None,
    }
}

/// What goes along with the caps of a slide.
struct Rims {
    /// The caps, their rounds and the named chamfers beside them.
    moving: BTreeSet<FaceId>,
    /// The spherical recesses beside a cap picked `alone`. Where there is one, `sides` has the
    /// other support of each round, a flat along the slide.
    cuts: BTreeSet<FaceId>,
    sides: BTreeMap<FaceId, FaceId>,
}

/// A unit of work as one more entry is read: a look at the stop and a charge, to the scratch too,
/// so that a reading that declines still tells its caller what it cost.
fn paid(cx: &mut Cx<'_>, budget: &mut Budget) -> Result<(), OffsetError> {
    cx.stop.check().map_err(|_| OffsetError::Stopped)?;
    cx.scratch.note_charged(1);
    budget.charge(1).map_err(|_| OffsetError::Exhausted)
}

/// The caps' [`Rims`], or `None` beside anything else: a unit for each chamfer, cap, use, face
/// at an edge and member of a round read.
fn rims(
    b: &Brep,
    caps: &[FaceId],
    n: Vec3,
    alone: bool,
    chamfers: &[FaceId],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Rims>, OffsetError> {
    let mut named = BTreeSet::new();
    for &id in chamfers {
        paid(cx, budget)?;
        named.insert(id);
    }
    let mut moving = BTreeSet::new();
    for &id in caps {
        paid(cx, budget)?;
        moving.insert(id);
    }
    let mut cuts = BTreeSet::new();
    let mut sides = BTreeMap::new();
    for id in caps {
        let Some(f) = b.face(*id) else {
            return Ok(None);
        };
        cx.trace.event(Event::Phase(RIM));
        let mut near = BTreeSet::new();
        for u in f.uses() {
            paid(cx, budget)?;
            for fin in u.edge().fins() {
                paid(cx, budget)?;
                if near.insert(fin.face) && alone && named.is_empty() {
                    let Some(g) = b.face(fin.face) else {
                        return Ok(None);
                    };
                    if hollow(g) {
                        cuts.insert(fin.face);
                    }
                }
            }
        }
        for &other in &near {
            paid(cx, budget)?;
            if moving.contains(&other) {
                continue;
            }
            let Some(g) = b.face(other) else {
                return Ok(None);
            };
            if wall(g.surface(), n) || cuts.contains(&other) {
                continue;
            }
            if named.contains(&other) {
                moving.insert(other);
                continue;
            }
            let read = cx.metered(budget, |cx| crate::blends::identified(b, other, cx))?;
            budget.charge(0).map_err(|_| OffsetError::Exhausted)?;
            let Recognised::Found(chain) = read else {
                return Ok(None);
            };
            if matches!(chain.how(), Identified::Sampled) {
                return Ok(None);
            }
            for ((&member, rails), r) in chain
                .faces()
                .iter()
                .zip(chain.supports())
                .zip(chain.circles())
            {
                paid(cx, budget)?;
                if !near.contains(&member) || r.is_none() {
                    return Ok(None);
                }
                let (mut on_cap, mut side) = (false, None);
                for f in rails {
                    paid(cx, budget)?;
                    if f == id {
                        on_cap = true;
                    } else {
                        side = side.or(Some(*f));
                    }
                }
                if !on_cap {
                    return Ok(None);
                }
                if !cuts.is_empty() {
                    let Some(side) = side else {
                        return Ok(None);
                    };
                    if rails.len() != 2
                        || !matches!(b.face(side).map(scx_brep::Face::surface),
                        Some(Surface::Plane(p)) if p.frame().z().as_vec().dot(n).abs() <= ANGLE)
                    {
                        return Ok(None);
                    }
                    sides.insert(member, side);
                }
                moving.insert(member);
            }
        }
    }
    Ok(Some(Rims {
        moving,
        cuts,
        sides,
    }))
}

/// The outward normal of `f` and how far `request` slides it along that, where it is a slide.
fn along(f: scx_brep::Face<'_>, request: Request<'_>) -> Option<(Vec3, f64)> {
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    let n = outward(f)?;
    let distance = match request {
        Request::Motion(Motion::Offset(d)) => d.mm(),
        Request::Motion(Motion::Translate(v)) if v.cross(n).length() <= ANGLE * v.length() => {
            v.dot(n)
        }
        Request::Supports([(_, Surface::Plane(q))])
            if (q.frame().z().as_vec() - p.frame().z().as_vec()).length() <= ANGLE =>
        {
            (q.frame().origin() - p.frame().origin()).dot(n)
        }
        _ => return None,
    };
    Some((n, distance))
}

// perf: rigidly carrying the entire rounded end across unchanged
// rulings gives the same geometry as stripping and reblending its rim.
/// One balance runs through what is read here and the construction it chooses.
pub(super) fn slide(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    chamfers: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    slide_with(b, ids, request, chamfers, None, cx)
}

pub(super) fn slide_with(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    chamfers: &[FaceId],
    saved: Option<&PreparedBand>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    // A picked toroidal rim can share a translation with its cap. Let
    // the caps prove which rounds they carry before checking the pick.
    // Seeding the moving set with a rim would skip its recognition.
    // A normal offset of the torus is not a translation.
    let rigid = ids.len() > 1
        && chamfers.is_empty()
        && matches!(request, Request::Motion(Motion::Translate(_)));
    let mut caps = Vec::new();
    let mut lead = None;
    for &id in ids {
        paid(cx, &mut budget)?;
        let Some(f) = b.face(id) else {
            return Ok(None);
        };
        if rigid && matches!(f.surface(), Surface::Torus(_)) {
            continue;
        }
        // A group of parallel caps can share one translation and a single
        // collision proof. Mixed directions need the general local operator.
        match lead {
            Some((_, n, _)) if outward(f) != Some(n) => return Ok(None),
            Some(_) => {}
            None => {
                let Some((n, distance)) = along(f, request) else {
                    return Ok(None);
                };
                if !distance.is_finite()
                    || distance == 0.
                    || ANGLE * distance.abs() > b.resolution().zone().mm()
                {
                    return Ok(None);
                }
                lead = Some((f, n, distance));
            }
        }
        caps.push(id);
    }
    let Some((f, n, distance)) = lead else {
        return Ok(None);
    };
    let Some(Rims {
        moving,
        cuts,
        sides,
    }) = rims(b, &caps, n, ids.len() == 1, chamfers, cx, &mut budget)?
    else {
        return Ok(None);
    };
    if caps.len() != ids.len() {
        for id in ids {
            paid(cx, &mut budget)?;
            if !moving.contains(id) {
                return Ok(None);
            }
        }
    }
    if moving.len() == 1 && matches!(request, Request::Supports(_)) {
        return Ok(None);
    }
    if !cuts.is_empty() {
        let to = match request {
            Request::Supports([(_, to)]) => Some(to),
            _ => None,
        };
        let by = n * distance;
        let Some(targets) = carried_cut(b, (f, to), (&sides, &cuts), by, cx, &mut budget)? else {
            return Ok(None);
        };
        let mut picked = Vec::new();
        for (id, _) in &targets {
            paid(cx, &mut budget)?;
            picked.push(*id);
        }
        return cx
            .metered(&mut budget, |cx| {
                super::bare(b, &picked, Request::Supports(&targets), cx)
            })
            .map(Some);
    }
    let mut advance = |plan: &Band| {
        let Some(next) = plan.at(b, distance) else {
            return Ok(None);
        };
        cx.metered(&mut budget, |cx| plan.apply(b, next, cx))
            .map(Some)
    };
    if let Some(plan) = saved.and_then(PreparedBand::get)
        && plan.normal == n
        && plan.moving == moving
    {
        return advance(plan);
    }
    let Some(plan) = band(b, moving, n) else {
        return Ok(None);
    };
    let out = advance(&plan)?;
    if let Some(cell) = saved
        && cell.get().is_none()
    {
        let _already_filled = cell.set(Box::new(plan));
    }
    Ok(out)
}

/// Whether to ask the motions, though the rounds in `e` could not be taken off: a cap whose sharp
/// edge has left the recess, its rounds cut across by it where they stand ([`carried_cut`]). Read
/// at no motion, which is enough to ask them and no proof about a drag it turns down: a sharp edge
/// can be out of the recess at a motion's far end alone. A stop and a spent allowance are errors
/// of their own, never a `false`.
pub(super) fn may_carry(
    b: &Brep,
    ids: &[FaceId],
    e: &OffsetError,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    use scx_local::{DeleteRefusal, LocalError, LocalRefusal, NoClosure};
    let (
        &[id],
        OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
            DeleteRefusal::GapDoesNotClose {
                faces,
                why: NoClosure::NoMeet,
            },
        ))),
    ) = (ids, e)
    else {
        return Ok(false);
    };
    let mut budget = cx.budget();
    paid(cx, &mut budget)?;
    let Some((cap, n)) = b.face(id).and_then(|f| Some((f, outward(f)?))) else {
        return Ok(false);
    };
    let Some(rims) = rims(b, &[id], n, true, &[], cx, &mut budget)? else {
        return Ok(false);
    };
    for f in faces {
        paid(cx, &mut budget)?;
        if !rims.sides.contains_key(f) {
            return Ok(false);
        }
    }
    let beside = (&rims.sides, &rims.cuts);
    let carried = carried_cut(b, (cap, None), beside, Vec3::ZERO, cx, &mut budget)?;
    Ok(carried.is_some())
}

fn hollow(g: scx_brep::Face<'_>) -> bool {
    matches!(g.surface(),Surface::Sphere(s) if g.shell(FaceSide::Front).region().is_solid() == (s.sense().sign() > 0.))
}

// The virtual sharp edge can miss a recess even while the actual round
// is still cut across by it. In that case carry the round with its cap,
// then use the usual reintersection, sweep and contact checks on both.
// perf: visit the ends of rounds only beside a spherical recess.
fn carried_cut(
    b: &Brep,
    (cap, onto): (scx_brep::Face<'_>, Option<&Surface>),
    (sides, cuts): (&BTreeMap<FaceId, FaceId>, &BTreeSet<FaceId>),
    delta: Vec3,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Vec<(FaceId, Surface)>>, OffsetError> {
    let map = scx_num::math::Affine::translation(delta);
    let Surface::Plane(p) = cap.surface() else {
        return Ok(None);
    };
    let zone = b.resolution().zone().mm();
    paid(cx, budget)?;
    let onto = match onto {
        Some(s) => s.clone(),
        None => match cap.surface().transformed(&map) {
            Ok((s, _)) => s,
            Err(_) => return Ok(None),
        },
    };
    let mut targets = vec![(cap.id(), onto)];
    let mut loses_edge = false;
    for (&id, &side) in sides {
        cx.trace.event(Event::Phase(CARRIED));
        paid(cx, budget)?;
        let (Some(f), Some(Surface::Plane(w))) =
            (b.face(id), b.face(side).map(scx_brep::Face::surface))
        else {
            return Ok(None);
        };
        let Surface::Cylinder(c) = f.surface() else {
            return Ok(None);
        };
        paid(cx, budget)?;
        let Ok((target, _)) = f.surface().transformed(&map) else {
            return Ok(None);
        };
        let Surface::Cylinder(to) = &target else {
            return Ok(None);
        };
        for u in f.uses() {
            paid(cx, budget)?;
            for fin in u.edge().fins() {
                paid(cx, budget)?;
                let other = fin.face;
                if other == id || other == cap.id() || other == side {
                    continue;
                }
                let Some(g) = b.face(other) else {
                    return Ok(None);
                };
                if matches!(g.surface(), Surface::Plane(_))
                    && wall(g.surface(), p.frame().z().as_vec())
                {
                    continue;
                }
                let Surface::Sphere(s) = g.surface() else {
                    return Ok(None);
                };
                if !cuts.contains(&other) {
                    return Ok(None);
                }
                let center = s.frame().origin();
                // The virtual edge is the intersection of two perpendicular
                // planes. Use its distance only to choose the construction.
                let across = super::height_over(center, w.frame().origin(), w.frame().z().as_vec());
                for at in [p.frame().origin(), p.frame().origin() + delta] {
                    paid(cx, budget)?;
                    let height = super::height_over(center, at, p.frame().z().as_vec());
                    loses_edge |= scx_num::fmath::hypot(across, height) >= s.radius().mm() - zone;
                }
                // Every ruling cuts the sphere twice if the axis distance
                // plus radius is below its radius. That distance is convex
                // along a translation, so the two ends suffice.
                for cyl in [c, to] {
                    paid(cx, budget)?;
                    let [x, y] = [cyl.frame().x(), cyl.frame().y()].map(|axis| {
                        let d = axis.as_vec();
                        projection(center.to_vec(), d)
                            - projection(cyl.frame().origin().to_vec(), d)
                    });
                    let gap = Ivl::from(s.radius().mm())
                        - Ivl::from(cyl.radius().mm())
                        - (x.square() + y.square()).sqrt();
                    if !gap.is_finite() || gap.lo <= zone {
                        return Ok(None);
                    }
                }
            }
        }
        targets.push((id, target));
    }
    Ok(loses_edge.then_some(targets))
}

impl Band {
    fn apply(&self, b: &Brep, next: Slide, cx: &mut Cx<'_>) -> Result<Done<Moved>, OffsetError> {
        let work = (next.trims.len() + self.moving.len() + self.walls.len()) as u64;
        cx.budget()
            .charge(work)
            .map_err(|_| OffsetError::Exhausted)?;
        cx.scratch.note_charged(work);
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        let mut d = b.edit();
        d.translate_patch(&self.moving, next.delta, cx.doc)
            .map_err(|e| OffsetError::Defect(OffsetDefect::Transform(e)))?;
        let absent = || OffsetError::Defect(OffsetDefect::Geometry);
        for (id, new) in next.trims {
            let EdgeShape::Curve { interval, .. } = &mut d.edge_mut(id).ok_or_else(absent)?.shape
            else {
                return Err(absent());
            };
            *interval = new;
        }
        for &id in &self.walls {
            if cx.stop.is_set() {
                return Err(OffsetError::Stopped);
            }
            let f = b.face(id).ok_or_else(absent)?;
            // On a plane independent loops have no period to align.
            // Keep every hole whose boundary did not move. Cylindrical
            // loops must still be placed together across the seam.
            let mut changed = Vec::new();
            let mut paths = Vec::new();
            for (index, lp) in f.record().loops.iter().enumerate() {
                if matches!(f.surface(), Surface::Plane(_))
                    && !lp.uses.iter().any(|u| {
                        b.edge(u.edge)
                            .is_some_and(|e| e.ends().iter().any(|v| self.vertices.contains(v)))
                    })
                {
                    continue;
                }
                changed.push(index);
                paths.push(lp.uses.iter().map(|u| (u.edge, u.sense)).collect());
            }
            // A stationary intersection may already have a fitted
            // pcurve. Its chart has not changed. Retain the original
            // uses except on edges whose ends or intervals moved.
            let fixed_trace = f.uses().any(|u| {
                let e = u.edge();
                (u.bound().is_some()
                    || matches!(
                        e.shape(),
                        EdgeShape::Curve {
                            curve: Curve::Nurbs(_),
                            ..
                        }
                    ))
                    && !e.ends().iter().any(|v| self.vertices.contains(v))
            });
            let loops = if fixed_trace {
                let mut kept = b.edit().kept_uses(id, cx.doc).ok_or_else(absent)?;
                for u in f.uses() {
                    let e = u.edge();
                    if e.ends().iter().any(|v| self.vertices.contains(v)) {
                        kept.forget(e.id());
                    }
                }
                d.exact_loops_kept(f.surface(), &paths, cx.doc, &mut kept)
            } else {
                d.exact_loops(f.surface(), &paths, cx.doc)
            }
            .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
            d.edit_face(id, |r| {
                for (i, lp) in changed.into_iter().zip(loops) {
                    *r.loops.get_mut(i)? = lp;
                }
                Some(())
            })
            .flatten()
            .ok_or_else(absent)?;
        }
        let finished = if b.sides_hold() {
            d.finish_sides_carried(cx.doc, &[b])
        } else {
            d.finish(cx.doc)
        };
        let (body, changes) =
            finished.map_err(|u| OffsetError::Defect(OffsetDefect::Finish(u.cause)))?;
        Ok(Done::new(body, changes, Report::empty(work)))
    }
}

#[cfg(test)]
mod tests;
