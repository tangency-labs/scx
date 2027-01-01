// Written for solidcorex. Apache-2.0.
//! Move one face of a divided ring (#3663). Between radii 0 and R the normal
//! coordinates of a ring are one to one, modulo the two periods. A piece keeps
//! its parameter domain. At its rim, join the old and new copies of each point
//! along a normal. The untouched side keeps its edge and the picked side gets
//! the new rail. A seam with both uses on the pick moves in place.
//!
//! Meridians and equators give planar annuli, or sectors of them where one
//! cut ends on another. A cut beside the axis can give a space curve on the
//! new ring even where the old curve lay in a plane.
//! Fit its image at the original edge parameter against the exact rational
//! form of the torus. The thickener's ruled wall uses this same parameter.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, Face, FaceId, FaceRecord, FaceSide,
    LoopRecord, Origin, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_surface::{Plane, Surface, Torus, pcurve_of};

use crate::between::read;
use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported, TopologyCause};
use crate::join::{Offset, gate_moved};
use crate::spline_rim::{self, Fitted, Ruled, WallEdges};

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

fn lineage(e: scx_brep::LineageError) -> OffsetError {
    OffsetError::Defect(OffsetDefect::Lineage(e))
}

fn unsupported(face: FaceId) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces: vec![face],
        cause: Some(TopologyCause::RingStep { face }),
    })
}

/// Only an entire solid ring divided on one chart. A toroidal fillet, a
/// sheet, a whole torus or a request for several faces takes its usual path.
// perf: a unit for each face up to the first on another surface, then only the pick's uses.
pub(crate) fn one(
    body: &Brep,
    id: FaceId,
    distance: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(face) = body.face(id) else {
        return Ok(None);
    };
    let Surface::Torus(old) = face.surface() else {
        return Ok(None);
    };
    if body.faces().len() < 2
        || distance.mm() == 0.0
        || old.pole().is_some()
        || !face.shell(FaceSide::Back).region().is_solid()
        || !face.shell(FaceSide::Front).region().is_outside()
    {
        return Ok(None);
    }
    if body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    cx.counted(|cx| {
        let mut budget = cx.budget();
        let made = one_ring(body, face, &mut budget, cx.stop).and_then(|one| {
            one.then(|| build(body, face, old, distance, &mut budget, cx))
                .transpose()
        });
        if !matches!(made, Ok(Some(_))) {
            cx.scratch.note_unreported(budget.used());
        }
        (made, budget.used())
    })
}

/// Whether every face of `body` lies on the surface of `face`, with the solid on the same side.
fn one_ring(
    body: &Brep,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    for f in body.faces() {
        read(budget, 1, stop)?;
        if f.record().sides != face.record().sides || f.surface() != face.surface() {
            return Ok(false);
        }
    }
    Ok(true)
}

struct Rail {
    image: Fitted,
    over: Extent1d,
    travel: Sense,
    seam: bool,
}

/// A meridian grows about its own centre. The two equators grow in opposite
/// directions about the axis. The angle parameter, including its start, stays.
fn circle_on(old: &Torus, new: &Torus, c: &Circle, zone: f64) -> Option<Circle> {
    let r = old.minor().mm();
    let big = old.major().mm();
    let frame = c.frame();
    let z = *old.frame().z();
    let to = frame.origin() - old.frame().origin();
    let radius = c.radius().mm();
    let by = new.minor().mm() - r;
    let moved = if to.length() <= zone
        && frame.z().cross(z).length() * radius <= zone
        && ((radius - big).abs() - r).abs() <= zone
    {
        radius + (radius - big).signum() * by
    } else if (to.length() - big).abs() <= zone
        && to.dot(z).abs() <= zone
        && frame.z().dot(to).abs() <= zone
        && frame.z().dot(z).abs() * r <= zone
        && (radius - r).abs() <= zone
    {
        radius + by
    } else {
        return None;
    };
    Circle::new(*frame, Length::from_mm(moved), c.sense()).ok()
}

fn rails(
    face: Face<'_>,
    old: &Torus,
    new: &Torus,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<EdgeId, Rail>, OffsetError> {
    let mut out = BTreeMap::new();
    let refuse = || unsupported(face.id());
    for u in face.uses() {
        read(budget, 1, stop)?;
        let edge = u.edge();
        let id = edge.id();
        if out.contains_key(&id) {
            continue;
        }
        let mut fins = edge.fins();
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            return Err(refuse());
        };
        if a.sense == b.sense {
            return Err(refuse());
        }
        let seam = a.face == b.face;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Err(refuse());
        };
        let mut image = match curve {
            Curve::Circle(c) => Fitted {
                curve: Curve::Circle(circle_on(old, new, c, res.zone().mm()).ok_or_else(refuse)?),
                bound: None,
            },
            Curve::Nurbs(_) if !seam => {
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    return Err(refuse());
                };
                let domain = Extent2d::from_bounds(0., 0., 1., 1.).ok_or_else(defect)?;
                let net = Arc::new(new.to_nurbs(&domain).map_err(|_| refuse())?);
                let fit = spline_rim::image(&net, pc, *interval, res.approx().mm(), budget, stop);
                read(budget, 0, stop)?;
                fit.map_err(|_| refuse())?
            }
            _ => return Err(refuse()),
        };
        // A fit on a rational patch has to hold on the actual torus too.
        // A previous bound on a circle's use likewise belongs to the old radius.
        if image.bound.is_some() || u.bound().is_some() {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                return Err(refuse());
            };
            let held = spline_rim::also_holds(
                image.bound.as_ref(),
                (&Surface::Torus(*new), pc, &image.curve),
                *interval,
                res.approx().mm(),
                budget,
                stop,
            )?;
            image.bound = Some(held.ok_or_else(refuse)?);
        }
        out.insert(
            id,
            Rail {
                image,
                over: *interval,
                travel: u.sense(),
                seam,
            },
        );
    }
    Ok(out)
}

#[derive(Clone, Copy)]
struct Corner {
    point: Point3,
    moved: VertexId,
}

/// Split only vertices on the boundary of the pick. Two rails incident on
/// the same vertex must agree on its image, including a seam's two ends.
// perf: two units for each rail, one in each walk.
fn corners(
    body: &Brep,
    pick: FaceId,
    rails: &BTreeMap<EdgeId, Rail>,
    draft: &mut Draft,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<VertexId, Corner>, OffsetError> {
    let mut boundary = BTreeSet::new();
    for (&e, r) in rails {
        read(budget, 1, stop)?;
        if !r.seam {
            boundary.extend(body.edge(e).ok_or_else(defect)?.ends());
        }
    }
    if boundary.is_empty() {
        return Err(unsupported(pick));
    }
    let mut out = BTreeMap::<VertexId, Corner>::new();
    for (&e, r) in rails {
        read(budget, 1, stop)?;
        let ends = body.edge(e).ok_or_else(defect)?.ends();
        for (v, t) in ends.into_iter().zip([r.over.min(), r.over.max()]) {
            let p = r.image.curve.point(t);
            if let Some(c) = out.get(&v) {
                if c.point.distance(p) > body.resolution().zone().mm() {
                    return Err(unsupported(pick));
                }
                continue;
            }
            let moved = if boundary.contains(&v) {
                let id = draft
                    .add_vertex(VertexRecord::new(p))
                    .map_err(|e| OffsetError::Defect(OffsetDefect::Table(e)))?;
                draft
                    .derive(id, Origin::Offset(Entity::Vertex(v)))
                    .map_err(lineage)?;
                id
            } else {
                draft.vertex_mut(v).ok_or_else(defect)?.point = p;
                v
            };
            out.insert(v, Corner { point: p, moved });
        }
    }
    Ok(out)
}

/// The plane of a step between two circles about one centre, `travel` the way the wall runs along the old
/// one: it follows the use the pick gave up. The outer circle fixes the plane's normal, also for a shrinking
/// tube and for the ring around its hole.
fn flat(old: &Circle, moved: &Circle, travel: Sense) -> Result<Surface, OffsetError> {
    let (outer, sense) = if old.radius().mm() > moved.radius().mm() {
        (old, travel)
    } else {
        (moved, travel.reversed())
    };
    let frame = outer.frame();
    let z = if sense == outer.sense() {
        *frame.z()
    } else {
        -*frame.z()
    };
    let at = Frame::new(frame.origin(), z, *frame.x()).ok_or_else(defect)?;
    Ok(Surface::Plane(Plane::new(at)))
}

/// One use of a flat step: `edge` on `curve` over `over`, run by `way`.
fn on_flat(
    plane: &Surface,
    (edge, curve): (EdgeId, &Curve),
    over: Extent1d,
    way: Sense,
    res: Resolution,
) -> Result<EdgeUse, OffsetError> {
    let curve = pcurve_of(curve, plane, over, res).map_err(|_| defect())?;
    let geom = UseGeom::Pcurve {
        curve,
        interval: over,
    };
    Ok(EdgeUse::new(edge, way, geom))
}

struct Walls<'a> {
    body: &'a Brep,
    corners: &'a BTreeMap<VertexId, Corner>,
    uprights: BTreeMap<VertexId, EdgeId>,
}

impl Walls<'_> {
    fn up(&mut self, draft: &mut Draft, v: VertexId) -> Result<EdgeId, OffsetError> {
        if let Some(&edge) = self.uprights.get(&v) {
            return Ok(edge);
        }
        let p = self.body.vertex(v).ok_or_else(defect)?.point();
        let c = self.corners.get(&v).ok_or_else(defect)?;
        let edge = crate::thicken::straight(draft, [p, c.point], [v, c.moved])?;
        draft.derive(edge, Origin::Vertex(v)).map_err(lineage)?;
        self.uprights.insert(v, edge);
        Ok(edge)
    }

    /// The use of the upright at `v` on a flat step.
    fn up_on(
        &mut self,
        draft: &mut Draft,
        v: VertexId,
        plane: &Surface,
        way: Sense,
        res: Resolution,
    ) -> Result<EdgeUse, OffsetError> {
        let edge = self.up(draft, v)?;
        let made = draft.edge(edge).ok_or_else(defect)?;
        let Some(EdgeShape::Curve { curve, interval }) = made.shape() else {
            return Err(defect());
        };
        on_flat(plane, (edge, curve), *interval, way, res)
    }

    fn add(
        &mut self,
        draft: &mut Draft,
        pick: Face<'_>,
        id: EdgeId,
        r: &Rail,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<EdgeId, OffsetError> {
        read(budget, 1, stop)?;
        let edge = self.body.edge(id).ok_or_else(defect)?;
        let [a, b] = edge.ends();
        let vertex = |v| self.corners.get(&v).map(|p| p.moved).ok_or_else(defect);
        let ends = [vertex(a)?, vertex(b)?];
        let shape = EdgeShape::Curve {
            curve: r.image.curve.clone(),
            interval: r.over,
        };
        if r.seam {
            let g = draft.edge_mut(id).ok_or_else(defect)?;
            g.ends = ends;
            g.shape = shape;
            g.accuracy.clone_from(&r.image.bound);
            return Ok(id);
        }
        let mut geom = EdgeGeom::new(shape, ends);
        geom.accuracy.clone_from(&r.image.bound);
        let rail = draft
            .add_edge(geom)
            .map_err(|e| OffsetError::Defect(OffsetDefect::Table(e)))?;
        draft
            .derive(rail, Origin::Offset(Entity::Edge(id)))
            .map_err(lineage)?;
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return Err(defect());
        };
        let res = self.body.resolution();
        let moved = &r.image.curve;
        let (from, to) = if r.travel == Sense::Forward {
            (a, b)
        } else {
            (b, a)
        };
        let (surface, loops) = if let (Curve::Circle(c), Curve::Circle(k)) = (curve, moved) {
            let plane = flat(c, k, r.travel)?;
            let low = on_flat(&plane, (id, curve), r.over, r.travel, res)?;
            let high = on_flat(&plane, (rail, moved), r.over, r.travel.reversed(), res)?;
            let loops = if a == b {
                // the outer loop first
                let (outer, inner) = if c.radius().mm() > k.radius().mm() {
                    (low, high)
                } else {
                    (high, low)
                };
                vec![LoopRecord::new(vec![outer]), LoopRecord::new(vec![inner])]
            } else {
                let [end, start] = [(to, Sense::Forward), (from, Sense::Reversed)]
                    .map(|(v, way)| self.up_on(draft, v, &plane, way, res));
                vec![LoopRecord::new(vec![low, end?, high, start?])]
            };
            (plane, loops)
        } else {
            let edges = WallEdges {
                low: id,
                high: rail,
                start: self.up(draft, from)?,
                end: self.up(draft, to)?,
            };
            let (net, rim) = spline_rim::ruled(
                [Ruled::Rim(curve), Ruled::Rim(moved)],
                r.over,
                r.travel,
                &edges,
                res.approx().mm(),
                budget,
                stop,
            )?
            .ok_or_else(|| unsupported(pick.id()))?;
            (net, vec![rim])
        };
        let wall = draft
            .add_face(FaceRecord::new(surface, pick.record().sides, loops))
            .map_err(|e| OffsetError::Defect(OffsetDefect::Table(e)))?;
        draft.derive(wall, Origin::Edge(id)).map_err(lineage)?;
        Ok(rail)
    }
}

/// The pick's own record on `new`, each use on the rail `map` has for its edge, with that rail's bound.
// perf: a unit for each use.
fn onto_rails(
    record: &mut FaceRecord,
    new: Torus,
    map: &BTreeMap<EdgeId, (EdgeId, &Option<Arc<Recorded>>)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    record.surface = Surface::Torus(new);
    for u in record.loops.iter_mut().flat_map(|l| &mut l.uses) {
        read(budget, 1, stop)?;
        let &(next, bound) = map.get(&u.edge).ok_or_else(defect)?;
        u.edge = next;
        u.bound.clone_from(bound);
    }
    Ok(())
}

fn build(
    body: &Brep,
    face: Face<'_>,
    old: &Torus,
    distance: Length,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    read(budget, body.faces().len(), cx.stop)?;
    let id = face.id();
    let res = body.resolution();
    let mut offsets =
        crate::offset_surfaces(body, &[(id, distance)], res.approx().mm(), budget, cx.stop)
            .map_err(OffsetError::Faces)?;
    let Surface::Torus(new) = offsets.pop().ok_or_else(defect)?.offset.surface else {
        return Err(unsupported(id));
    };
    let zone = res.zone().mm();
    // What is thinner than the resolution goes, a step or a tube of exactly that stays.
    if distance.mm().abs() < zone
        || new.minor().mm() < zone
        || new.major().mm() - new.minor().mm() < zone
    {
        return Err(unsupported(id));
    }
    let rails = rails(face, old, &new, res, budget, cx.stop)?;
    // A fitted rail may stand half the resolution off, and a spline whose sides stand closer than the
    // section tolerance is read as folded onto itself by the check. Between circles the step is a plane.
    let fitted = |r: &Rail| !matches!(r.image.curve, Curve::Circle(_));
    if distance.mm().abs() < res.xsect().mm() && rails.values().any(fitted) {
        return Err(unsupported(id));
    }
    let mut draft = body.edit();
    let corners = corners(body, id, &rails, &mut draft, budget, cx.stop)?;
    let mut walls = Walls {
        body,
        corners: &corners,
        uprights: BTreeMap::new(),
    };
    let mut map = BTreeMap::new();
    for (&e, r) in &rails {
        let next = walls.add(&mut draft, face, e, r, budget, cx.stop)?;
        map.insert(e, (next, &r.image.bound));
    }
    draft
        .edit_face(id, |record| onto_rails(record, new, &map, budget, cx.stop))
        .ok_or_else(defect)??;
    let (mut made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| OffsetError::Defect(OffsetDefect::Finish(u.cause)))?;
    cx.metered(budget, |inner| gate_moved(&mut made, inner))?;
    read(budget, 0, cx.stop)?;
    Ok(Done::new(made, changes, Report::empty(budget.used())))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_boolean::{Tool, split_faces};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::vector3d::Vec3;

    use super::*;

    /// The ring 10 by 3 cut by the plane square to x at `x`, and the piece on the far side of the axis.
    fn cut(x: f64) -> (Brep, FaceId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let ring = scx_make::torus(&Frame::WORLD, mm(10.), mm(3.), cx)
            .unwrap()
            .body;
        let at = Frame::new(Point3::new(x, 0., 0.), Vec3::X, Vec3::Y).unwrap();
        let faces: Vec<_> = ring.faces().map(Face::id).collect();
        let tool = Tool::Surface(&Surface::Plane(Plane::new(at)));
        let b = split_faces(&ring, &faces, &[tool], cx).unwrap().body;
        // the far piece alone lies wholly at x or below it
        let far = b
            .faces()
            .max_by_key(|f| {
                let seam = f
                    .uses()
                    .filter(|u| u.edge().fins().all(|g| g.face == f.id()));
                (seam.count() == 0, f.id())
            })
            .unwrap()
            .id();
        (b, far)
    }

    /// `walk` ends on just what it charges, is spent on every smaller grant, and ends on a stop set before it.
    fn bounded(walk: impl Fn(&mut Budget, &Stop) -> Result<(), OffsetError>) {
        let mut budget = Budget::unlimited();
        walk(&mut budget, &Stop::new()).unwrap();
        let used = budget.used();
        assert!(used > 0);
        walk(&mut Budget::new(used), &Stop::new()).unwrap();
        for short in 0..used {
            let e = walk(&mut Budget::new(short), &Stop::new());
            assert!(matches!(e, Err(OffsetError::Exhausted)), "{short}: {e:?}");
        }
        let stop = Stop::new();
        stop.set();
        let e = walk(&mut Budget::unlimited(), &stop);
        assert!(matches!(e, Err(OffsetError::Stopped)), "{e:?}");
    }

    /// The walk of the rim that makes the corners, and the last one, that puts the moved piece on its rails.
    #[test]
    fn the_rim_and_the_moved_record_are_paid_for_and_poll_the_stop() {
        for x in [0., 2.] {
            let (b, id) = cut(x);
            let face = b.face(id).unwrap();
            let Surface::Torus(old) = face.surface() else {
                panic!("a ring")
            };
            let new =
                Torus::new(*old.frame(), old.major(), Length::from_mm(3.5), old.sense()).unwrap();
            let rails = rails(
                face,
                old,
                &new,
                b.resolution(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            bounded(|budget, stop| {
                corners(&b, id, &rails, &mut b.edit(), budget, stop).map(|made| {
                    assert!(!made.is_empty());
                })
            });
            let map = rails
                .iter()
                .map(|(&e, r)| (e, (e, &r.image.bound)))
                .collect();
            bounded(|budget, stop| {
                let mut record = face.record().clone();
                onto_rails(&mut record, new, &map, budget, stop)?;
                assert!(matches!(&record.surface, Surface::Torus(t) if t.minor().mm() == 3.5));
                Ok(())
            });
        }
    }

    /// The whole step on every kind of grant below what it takes: it is built as with plenty, or the grant
    /// ran out, and nothing else is ever said.
    #[test]
    fn a_step_on_a_short_grant_is_spent_and_nothing_else() {
        let (b, id) = cut(0.);
        let doc = Document::default();
        let step = |grant: Option<u64>| {
            let mut plain = grant.map_or_else(PlainCx::new, PlainCx::with_budget);
            let made = one(&b, id, Length::from_mm(0.5), &mut plain.cx(&doc))?;
            Ok::<_, OffsetError>((made.unwrap().body.faces().len(), plain.charged()))
        };
        let (faces, used) = step(None).unwrap();
        let mut spent = 0;
        for short in (used.saturating_sub(100)..used).chain((0..used).step_by(97)) {
            match step(Some(short)) {
                Ok((f, _)) => assert_eq!(f, faces, "{short} of {used}"),
                Err(e) => {
                    assert!(e.out_of_work(), "{short} of {used}: {e:?}");
                    spent += 1;
                }
            }
        }
        assert!(spent > 0);
    }
}
