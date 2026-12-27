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
use scx_brep::{EdgeId, EdgeShape, FaceSide, op::Report};
use scx_curve::Curve;
use scx_local::blend::{Identified, Recognised};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::{extent1d::Extent1d, extent3d::Extent3d};
use scx_surface::{Cylinder, Torus};
use std::collections::BTreeMap;

const ANGLE: f64 = 64. * f64::EPSILON;

struct Band {
    moving: BTreeSet<FaceId>,
    walls: BTreeSet<FaceId>,
    vertices: BTreeSet<scx_brep::VertexId>,
    trims: BTreeMap<EdgeId, Extent1d>,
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

fn band(b: &Brep, moving: BTreeSet<FaceId>, n: Vec3, distance: f64) -> Option<Band> {
    let delta = n * distance;
    let zone = b.resolution().zone().mm();
    let mut edges = BTreeSet::new();
    let mut vertices = BTreeSet::new();
    let mut walls = BTreeSet::new();
    let mut low = f64::INFINITY;
    let mut sweep: Option<Extent3d> = None;
    for &id in &moving {
        let f = b.face(id)?;
        let bx = f.bounding_box()?;
        let end = Extent3d::hull(bx.corners().map(|p| p + delta))?;
        let swept = bx.union(end);
        sweep = Some(sweep.map_or(swept, |prev| prev.union(swept)));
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
    let cut = low + distance.min(0.) - zone;
    let mut trims = BTreeMap::new();
    // Only the swept cap and the strips ending at its boundary
    // change. Their complete travel lies in the hull above. Unboxed
    // faces remain candidates and cannot be silently skipped.
    let sweep = sweep?.expanded(zone)?;
    for f in b.faces_meeting(sweep) {
        if !moving.contains(&f.id())
            && !walls.contains(&f.id())
            && f.bounding_box()?
                .corners()
                .iter()
                .any(|p| p.to_vec().dot(n) >= cut)
            && bottom(f, -n, zone).is_none_or(|h| -h >= cut)
        {
            return None;
        }
    }
    for &id in &walls {
        let f = b.face(id)?;
        if !wall(f.surface(), n) {
            return None;
        }
        for u in f.uses() {
            let e = u.edge();
            if edges.contains(&e.id()) || trims.contains_key(&e.id()) {
                continue;
            }
            let [a, z] = e.ends().map(|v| vertices.contains(&v));
            if !a && !z {
                if e.bounding_box()?
                    .corners()
                    .iter()
                    .any(|p| p.to_vec().dot(n) >= cut)
                    && !edge_below(e, n, cut, zone)
                {
                    return None;
                }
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
                || fixed
                    .bounding_box()?
                    .corners()
                    .iter()
                    .any(|p| p.to_vec().dot(n) >= cut)
            {
                return None;
            }
            let shift = v.dot(delta) / v.length_squared();
            let range = Extent1d::new(
                interval.min() + if a { shift } else { 0. },
                interval.max() + if z { shift } else { 0. },
            )?;
            trims.insert(e.id(), range);
        }
    }
    (!trims.is_empty()).then_some(Band {
        moving,
        walls,
        vertices,
        trims,
        delta,
    })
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

// perf: rigidly carrying the entire rounded end across unchanged
// rulings gives the same geometry as stripping and reblending its rim.
pub(super) fn slide(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    chamfers: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    // A picked toroidal rim can share a translation with its cap. Let
    // the caps prove which rounds they carry before checking the pick.
    // Seeding the moving set with a rim would skip its recognition.
    // A normal offset of the torus is not a translation.
    let rigid = ids.len() > 1
        && chamfers.is_empty()
        && matches!(request, Request::Motion(Motion::Translate(_)));
    let caps = ids.iter().filter(|&&id| {
        !rigid
            || !matches!(
                b.face(id).map(scx_brep::Face::surface),
                Some(Surface::Torus(_))
            )
    });
    let mut rest = caps.clone();
    let Some(f) = rest.next().and_then(|&id| b.face(id)) else {
        return Ok(None);
    };
    let Surface::Plane(p) = f.surface() else {
        return Ok(None);
    };
    let Some(n) = outward(f) else { return Ok(None) };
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
        _ => return Ok(None),
    };
    if !distance.is_finite()
        || distance == 0.
        || ANGLE * distance.abs() > b.resolution().zone().mm()
    {
        return Ok(None);
    }
    // A group of parallel caps can share one translation and a single
    // collision proof. Mixed directions need the general local operator.
    if rest.any(|&other| b.face(other).and_then(outward) != Some(n)) {
        return Ok(None);
    }
    let mut moving = caps.clone().copied().collect::<BTreeSet<_>>();
    let named = moving.len() != ids.len();
    let mut cuts = BTreeSet::new();
    let mut sides = BTreeMap::new();
    for id in caps {
        let Some(f) = b.face(*id) else {
            return Ok(None);
        };
        let near = f
            .uses()
            .flat_map(|u| u.edge().fins().map(|a| a.face))
            .collect::<BTreeSet<_>>();
        if ids.len() == 1 && chamfers.is_empty() && matches!(request, Request::Motion(_)) {
            for &other in &near {
                let Some(g) = b.face(other) else {
                    return Ok(None);
                };
                if hollow(g) {
                    cuts.insert(other);
                }
            }
        }
        for &other in &near {
            if moving.contains(&other) {
                continue;
            }
            let Some(g) = b.face(other) else {
                return Ok(None);
            };
            if wall(g.surface(), n) || cuts.contains(&other) {
                continue;
            }
            if chamfers.contains(&other) {
                moving.insert(other);
                continue;
            }
            let Recognised::Found(chain) = crate::blends::identified(b, other, cx)? else {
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
                if !near.contains(&member) || !rails.contains(id) || r.is_none() {
                    return Ok(None);
                }
                if !cuts.is_empty() {
                    let Some(&side) = rails.iter().find(|f| *f != id) else {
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
    if named && !ids.iter().all(|id| moving.contains(id)) {
        return Ok(None);
    }
    if moving.len() == 1 && matches!(request, Request::Supports(_)) {
        return Ok(None);
    }
    if !cuts.is_empty() {
        let Some(targets) = carried_cut(b, f, &sides, &cuts, n * distance) else {
            return Ok(None);
        };
        let picked = targets.iter().map(|(id, _)| *id).collect::<Vec<_>>();
        return super::bare(b, &picked, Request::Supports(&targets), cx).map(Some);
    }
    let Some(plan) = band(b, moving, n, distance) else {
        return Ok(None);
    };
    plan.apply(b, cx).map(Some)
}

// Removing the round may already be impossible at the start of a
// return drag. Defer that particular refusal to the motion, which can
// prove the actual cut and leave the sharp edge out of the construction.
pub(super) fn may_carry(b: &Brep, ids: &[FaceId], e: &OffsetError) -> bool {
    use scx_local::{DeleteRefusal, LocalError, LocalRefusal, NoClosure};
    let [cap] = ids else {
        return false;
    };
    let OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
        DeleteRefusal::GapDoesNotClose {
            faces,
            why: NoClosure::NoMeet,
        },
    ))) = e
    else {
        return false;
    };
    let Some(top) = b.face(*cap) else {
        return false;
    };
    if outward(top).is_none() {
        return false;
    }
    let beside = |f: scx_brep::Face<'_>| {
        f.uses()
            .flat_map(|u| u.edge().fins().map(|fin| fin.face))
            .collect::<BTreeSet<_>>()
    };
    let near = beside(top);
    !faces.is_empty()
        && faces.iter().all(|&id| {
            let Some(f) = b.face(id) else {
                return false;
            };
            near.contains(&id)
                && matches!(f.surface(), Surface::Cylinder(_))
                && beside(f)
                    .intersection(&near)
                    .any(|&other| b.face(other).is_some_and(hollow))
        })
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
    cap: scx_brep::Face<'_>,
    sides: &BTreeMap<FaceId, FaceId>,
    cuts: &BTreeSet<FaceId>,
    delta: Vec3,
) -> Option<Vec<(FaceId, Surface)>> {
    let map = scx_num::math::Affine::translation(delta);
    let Surface::Plane(p) = cap.surface() else {
        return None;
    };
    let zone = b.resolution().zone().mm();
    let mut targets = vec![(cap.id(), cap.surface().transformed(&map).ok()?.0)];
    let mut loses_edge = false;
    for (&id, &side) in sides {
        let f = b.face(id)?;
        let Surface::Plane(w) = b.face(side)?.surface() else {
            return None;
        };
        let target = f.surface().transformed(&map).ok()?.0;
        let (Surface::Cylinder(c), Surface::Cylinder(to)) = (f.surface(), &target) else {
            return None;
        };
        let mut cut = false;
        for other in f.uses().flat_map(|u| u.edge().fins().map(|fin| fin.face)) {
            if other == id || other == cap.id() || other == side {
                continue;
            }
            let g = b.face(other)?;
            if matches!(g.surface(), Surface::Plane(_)) && wall(g.surface(), p.frame().z().as_vec())
            {
                continue;
            }
            let Surface::Sphere(s) = g.surface() else {
                return None;
            };
            if !cuts.contains(&other) {
                return None;
            }
            cut = true;
            let center = s.frame().origin();
            // The virtual edge is the intersection of two perpendicular
            // planes. Use its distance only to choose the construction.
            let across = super::height_over(center, w.frame().origin(), w.frame().z().as_vec());
            for at in [p.frame().origin(), p.frame().origin() + delta] {
                let height = super::height_over(center, at, p.frame().z().as_vec());
                loses_edge |= scx_num::fmath::hypot(across, height) >= s.radius().mm() - zone;
            }
            // Every ruling cuts the sphere twice if the axis distance
            // plus radius is below its radius. That distance is convex
            // along a translation, so the two ends suffice.
            for cyl in [c, to] {
                let [x, y] = [cyl.frame().x(), cyl.frame().y()].map(|axis| {
                    let d = axis.as_vec();
                    projection(center.to_vec(), d) - projection(cyl.frame().origin().to_vec(), d)
                });
                let gap = Ivl::from(s.radius().mm())
                    - Ivl::from(cyl.radius().mm())
                    - (x.square() + y.square()).sqrt();
                if !gap.is_finite() || gap.lo <= zone {
                    return None;
                }
            }
        }
        if !cut {
            return None;
        }
        targets.push((id, target));
    }
    loses_edge.then_some(targets)
}

impl Band {
    fn apply(self, b: &Brep, cx: &mut Cx<'_>) -> Result<Done<Moved>, OffsetError> {
        let work = (self.trims.len() + self.moving.len() + self.walls.len()) as u64;
        cx.budget()
            .charge(work)
            .map_err(|_| OffsetError::Exhausted)?;
        cx.scratch.note_charged(work);
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        let mut d = b.edit();
        d.translate_patch(&self.moving, self.delta, cx.doc)
            .map_err(|e| OffsetError::Defect(OffsetDefect::Transform(e)))?;
        let absent = || OffsetError::Defect(OffsetDefect::Geometry);
        for (id, new) in self.trims {
            let EdgeShape::Curve { interval, .. } = &mut d.edge_mut(id).ok_or_else(absent)?.shape
            else {
                return Err(absent());
            };
            *interval = new;
        }
        for id in self.walls {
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
