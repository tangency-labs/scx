// Written for solidcorex. Apache-2.0.
//! Move the common tangent plane of a straight-sided rim. The plane may
//! be a face or the missing support of an open shell. Only the rim, its
//! adjacent rounds and their incident trims change. No closing face is
//! needed. The wall contacts of an oblique mitre can end at different
//! heights: the longer round then has a short section on the other wall.
mod return_path;
use crate::{LocalDefect, LocalError, TANGENT_ANGLE};
use scx_brep::{
    Brep, Draft, Edge, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, UseGeom, VertexId,
    VertexRecord,
    op::{Cx, Done, Report},
};
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::{
    extent1d::Extent1d,
    fmath,
    frame::{Frame, Sense},
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_surface::{Cylinder, Plane, Surface};
use std::collections::{BTreeMap, BTreeSet};

fn line(e: Edge<'_>) -> bool {
    matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}
fn arc(e: Edge<'_>) -> bool {
    matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Circle(_) | Curve::Ellipse(_),
            ..
        }
    )
}
fn other(e: Edge<'_>, v: VertexId) -> Option<VertexId> {
    e.ends().into_iter().find(|&x| x != v)
}
fn across(e: Edge<'_>, f: Option<FaceId>) -> Option<FaceId> {
    let mut ids = e.fins().filter(|x| Some(x.face) != f);
    let id = ids.next()?.face;
    ids.next().is_none().then_some(id)
}
fn unit(v: Vec3) -> Option<Vec3> {
    Some(v.normalized()?.as_vec())
}
fn radial(c: &Cylinder, p: Point3) -> Vec3 {
    let d = p - c.frame().origin();
    let t = c.frame().z().as_vec();
    d - t * d.dot(t)
}
#[derive(Clone, Copy)]
struct Round {
    face: FaceId,
    foot: EdgeId,
    radius: f64,
    normal: Vec3,
    axis: Vec3,
    sense: Sense,
}
#[derive(Clone, Copy)]
struct Side {
    edge: EdgeId,
    wall: FaceId,
    origin: Point3,
    g: Vec3,
    roll: Option<Round>,
}
impl Side {
    fn read(b: &Brep, e: Edge<'_>, cap: Option<FaceId>) -> Option<Self> {
        Self::read_end(b, e, cap, false)
    }
    fn read_end(b: &Brep, e: Edge<'_>, cap: Option<FaceId>, relaxed: bool) -> Option<Self> {
        let face = b.face(across(e, cap)?)?;
        let mut roll = None;
        let mut wall = face;
        let mut foot = e;
        if let Surface::Cylinder(c) = face.surface() {
            if face.loops().len() != 1 {
                return None;
            }
            let mut rails = face
                .uses()
                .map(scx_brep::Use::edge)
                .filter(|a| a.id() != e.id() && line(*a));
            foot = rails.next()?;
            if rails.next().is_some() {
                return None;
            }
            wall = b.face(across(foot, Some(face.id()))?)?;
            let radius = c.radius().mm();
            let normal = unit(radial(c, e.start().point()))?;
            let axis = c.frame().z().as_vec();
            let tol = b.resolution().zone().mm();
            if [e, foot].iter().any(|a| {
                let r = radial(c, a.start().point());
                (r.length() - radius).abs() > tol
                    || ((!relaxed || a.id() != e.id())
                        && (radial(c, a.end().point()) - r).length() > tol)
            }) {
                return None;
            }
            roll = Some(Round {
                face: face.id(),
                foot: foot.id(),
                radius,
                normal,
                axis,
                sense: c.sense(),
            });
        }
        let Surface::Plane(p) = wall.surface() else {
            return None;
        };
        let mut g = p.frame().z().as_vec();
        if let Surface::Cylinder(c) = face.surface() {
            let r = unit(radial(c, foot.start().point()))?;
            if r.cross(g).length() > TANGENT_ANGLE {
                return None;
            }
            if r.dot(g) < 0. {
                g = -g;
            }
        }
        Some(Self {
            edge: e.id(),
            wall: wall.id(),
            origin: p.frame().origin(),
            g,
            roll,
        })
    }
    fn radius(self) -> f64 {
        self.roll.map_or(0., |r| r.radius)
    }
    fn setback(self, n: Vec3) -> f64 {
        self.radius() * (1. - self.g.dot(n))
    }
    fn axis(self, n: Vec3) -> Option<Vec3> {
        let t = unit(n.cross(self.g))?;
        Some(if t.dot(self.roll?.axis) < 0. { -t } else { t })
    }
}

/// The two walls meet along a spoke. Shifting the walls inward by
/// r(1 - g.n) locates the contact lines on the new tangent plane.
fn corner(at: Point3, n: Vec3, a: Side, b: Side) -> Option<Point3> {
    let d = n.dot(a.g.cross(b.g));
    if d.abs() <= TANGENT_ANGLE {
        return None;
    }
    let h = |s: Side| (s.origin - at).dot(s.g) - s.setback(n);
    Some(at + (b.g.cross(n) * h(a) + n.cross(a.g) * h(b)) / d)
}

fn section(c: Point3, t: Vec3, r: f64, m: Vec3, p: Point3, q: Point3) -> Option<EdgeShape> {
    let d = m.dot(t);
    if d.abs() <= TANGENT_ANGLE {
        return None;
    }
    let centre = c + t * ((p - c).dot(m) / d);
    let major = t - m * d;
    // The projected major axis can be tiny for an almost circular
    // section. Scale it here after the angular degeneracy test.
    let x = if major.length() <= 64. * f64::EPSILON {
        p - centre
    } else {
        major / major.length()
    };
    let frame = Frame::new(centre, m, x)?;
    let angle = |v: Point3| {
        let z = v - centre;
        fmath::atan2(z.dot(*frame.y()), z.dot(*frame.x()) * d.abs())
    };
    let mut a = angle(p);
    let delta = angle(q) - a;
    let sweep = fmath::atan2(fmath::sin(delta), fmath::cos(delta));
    let sense = if sweep < 0. {
        a = -a;
        Sense::Reversed
    } else {
        Sense::Forward
    };
    let len = Length::from_mm(r);
    let curve = if major.length() <= 64. * f64::EPSILON {
        Curve::Circle(Circle::new(frame, len, sense).ok()?)
    } else {
        Curve::Ellipse(Ellipse::new(frame, Length::from_mm(r / d.abs().min(1.)), len, sense).ok()?)
    };
    Some(EdgeShape::Curve {
        curve,
        interval: Extent1d::new(a, a + sweep.abs())?,
    })
}

struct Plan {
    sides: BTreeMap<EdgeId, Side>,
    corners: BTreeMap<VertexId, [EdgeId; 2]>,
    n: Vec3,
}
impl Plan {
    fn read(body: &Brep, seed: EdgeId, cap: Option<FaceId>, target: &Plane) -> Option<Self> {
        let rim = |e: Edge<'_>| match cap {
            Some(f) => e.fins().len() == 2 && e.fins().any(|x| x.face == f),
            None => e.fins().len() == 1,
        };
        let mut sides = BTreeMap::new();
        let mut corners = BTreeMap::new();
        let mut todo = vec![seed];
        while let Some(id) = todo.pop() {
            if sides.contains_key(&id) {
                continue;
            }
            let e = body.edge(id)?;
            if !line(e) || !rim(e) {
                return None;
            }
            let side = Side::read(body, e, cap)?;
            sides.insert(id, side);
            for v in [e.start(), e.end()] {
                let mut next = v.edges().filter(|q| q.id() != id && rim(*q));
                let adj = next.next()?.id();
                if next.next().is_some() {
                    return None;
                }
                corners.insert(v.id(), [id, adj]);
                todo.push(adj);
            }
        }
        let old = sides.values().find_map(|s| s.roll)?.normal;
        let at = body.edge(seed)?.start().point();
        let tol = body.resolution().zone().mm();
        let mut n = target.frame().z().as_vec();
        if old.dot(n) < 0. {
            n = -n;
        }
        let mut walls = BTreeSet::new();
        for s in sides.values() {
            if !walls.insert(s.wall)
                || s.roll
                    .is_some_and(|r| (r.normal - old).length() > TANGENT_ANGLE)
            {
                return None;
            }
            let e = body.edge(s.edge)?;
            if [e.start(), e.end()]
                .iter()
                .any(|v| (v.point() - at).dot(old).abs() > tol)
            {
                return None;
            }
        }
        Some(Self { sides, corners, n })
    }
}
/// Return the unique incident edge between the two specified supports.
fn between(b: &Brep, v: VertexId, a: FaceId, c: FaceId) -> Option<Edge<'_>> {
    let mut es = b.vertex(v)?.edges().filter(|e| {
        e.fins().len() == 2 && e.fins().any(|f| f.face == a) && e.fins().any(|f| f.face == c)
    });
    let e = es.next()?;
    es.next().is_none().then_some(e)
}
#[derive(Default)]
struct Edits {
    lines: BTreeSet<EdgeId>,
    faces: BTreeSet<FaceId>,
    remove: BTreeSet<EdgeId>,
    insert: BTreeMap<FaceId, Vec<EdgeId>>,
}
fn put(d: &mut Draft, id: VertexId, p: Point3) -> Option<()> {
    if !p.is_finite() {
        return None;
    }
    d.vertex_mut(id)?.point = p;
    Some(())
}
fn change_end(d: &mut Draft, edge: EdgeId, was: [VertexId; 2], new: VertexId) -> Option<()> {
    let ends = &mut d.edge_mut(edge)?.ends;
    let slot = ends.iter_mut().find(|x| was.contains(x))?;
    *slot = new;
    Some(())
}
impl Edits {
    fn join(
        &mut self,
        body: &Brep,
        d: &mut Draft,
        v: VertexId,
        n: Vec3,
        at: Point3,
        mut a: Side,
        mut b: Side,
    ) -> Option<()> {
        let u = corner(at, n, a, b)?;
        put(d, v, u)?;
        if a.roll.is_none() {
            std::mem::swap(&mut a, &mut b);
        }
        let Some(mut roll) = a.roll else {
            let spoke = between(body, v, a.wall, b.wall)?;
            if !line(spoke) {
                return None;
            }
            self.lines.insert(spoke.id());
            return Some(());
        };
        // The cylinder with the larger angle to its wall continues past the
        // mitre to the spoke. Exchange the sides when the slope changes sign.
        if b.roll.is_some() && a.g.dot(n) > b.g.dot(n) {
            std::mem::swap(&mut a, &mut b);
            roll = a.roll?;
        }
        let rib = between(body, v, roll.face, b.roll.map_or(b.wall, |r| r.face))?;
        if !arc(rib) {
            return None;
        }
        let end = other(rib, v)?;
        let old = between(body, end, a.wall, b.wall);
        let (base, bridge) = if let Some(spoke) = old {
            if !line(spoke) {
                return None;
            }
            (end, None)
        } else {
            let partner = b.roll?;
            let link = between(body, end, roll.face, b.wall)
                .or_else(|| between(body, end, partner.face, a.wall))?;
            if !arc(link) {
                return None;
            }
            (other(link, end)?, Some(link.id()))
        };
        let spoke = between(body, base, a.wall, b.wall)?;
        if !line(spoke) {
            return None;
        }
        self.lines.insert(spoke.id());
        let t = a.axis(n)?;
        let r = roll.radius;
        let c = u - n * r;
        let foot = c + a.g * r;
        let bottom = foot + t * ((b.origin - foot).dot(b.g) / t.dot(b.g));
        put(d, base, bottom)?;
        let mut reused = false;
        let mut tip = base;
        let mut p = bottom;
        let mut plane = b.g;
        if let Some(second) = b.roll {
            if second.radius != r {
                return None;
            }
            let inward = |g: Vec3| unit(g - n * g.dot(n));
            plane = unit(inward(a.g)? - inward(b.g)?)?;
            let start = c + b.g * r;
            let axis = b.axis(n)?;
            let joint = start + axis * ((c - start).dot(plane) / axis.dot(plane));
            if joint.distance(bottom) > body.resolution().zone().mm() {
                p = joint;
                tip = if bridge.is_some() {
                    put(d, end, p)?;
                    end
                } else {
                    let tip = d.add_vertex(VertexRecord::new(p)).ok()?;
                    d.derive(tip, scx_brep::Origin::Edge(rib.id())).ok()?;
                    tip
                };
                if let Some(link) = between(body, end, roll.face, b.wall)
                    && Some(link.id()) == bridge
                {
                    let (p, q) = if link.start().id() == tip {
                        (p, bottom)
                    } else {
                        (bottom, p)
                    };
                    d.edge_mut(link.id())?.shape = section(c, t, r, b.g, p, q)?;
                    reused = true;
                } else {
                    let trim = section(c, t, r, b.g, p, bottom)?;
                    let link = d.add_edge(EdgeGeom::new(trim, [tip, base])).ok()?;
                    d.derive(link, scx_brep::Origin::Edge(rib.id())).ok()?;
                    for f in [roll.face, b.wall] {
                        self.insert.entry(f).or_default().push(link);
                    }
                }
            }
            change_end(d, second.foot, [base, end], tip)?;
        }
        if let Some(id) = bridge.filter(|_| !reused) {
            self.remove.insert(id);
            if tip == base {
                d.remove_vertex(end)?;
            }
        }
        change_end(d, roll.foot, [base, end], base)?;
        change_end(d, rib.id(), [end, end], tip)?;
        let (p, q) = if rib.start().id() == v {
            (u, p)
        } else {
            (p, u)
        };
        d.edge_mut(rib.id())?.shape = section(c, t, r, plane, p, q)?;
        Some(())
    }
    fn loops(&self, d: &mut Draft, id: FaceId) -> Option<()> {
        let mut loops = d.face(id)?.record().loops.clone();
        let mut extra = self.insert.get(&id).cloned().unwrap_or_default();
        for lp in &mut loops {
            lp.uses.retain(|u| !self.remove.contains(&u.edge));
            let mut stitched = Vec::new();
            let last = lp.uses.last()?;
            let mut end = d.edge(last.edge)?.geometry().end(last.sense);
            for u in &lp.uses {
                let edge = d.edge(u.edge)?.geometry();
                let start = edge.start(u.sense);
                if end != start {
                    let k = extra.iter().position(|&i| {
                        d.edge(i)
                            .is_some_and(|e| e.ends().contains(&end) && e.ends().contains(&start))
                    })?;
                    let link = extra.swap_remove(k);
                    let sense = if d.edge(link)?.start()?.id() == end {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    stitched.push(EdgeUse::new(
                        link,
                        sense,
                        UseGeom::Point(scx_num::vector2d::Point2::ORIGIN),
                    ));
                }
                stitched.push(u.clone());
                end = edge.end(u.sense);
            }
            lp.uses = stitched;
        }
        if !extra.is_empty() {
            return None;
        }
        d.edit_face(id, |f| f.loops = loops)
    }
}
impl Plan {
    fn apply(
        &self,
        body: &Brep,
        cap: Option<FaceId>,
        target: &Plane,
        at: Point3,
    ) -> Option<(Draft, BTreeSet<FaceId>)> {
        let mut draft = body.edit();
        let mut edits = Edits::default();
        if let Some(id) = cap {
            draft.face_mut(id)?.surface = Surface::Plane(*target);
            edits.faces.insert(id);
        }
        for s in self.sides.values() {
            edits.lines.insert(s.edge);
            edits.faces.insert(s.wall);
            if let Some(roll) = s.roll {
                edits.lines.insert(roll.foot);
                edits.faces.insert(roll.face);
            }
        }
        for (&v, &[a, b]) in &self.corners {
            edits.join(
                body,
                &mut draft,
                v,
                self.n,
                at,
                *self.sides.get(&a)?,
                *self.sides.get(&b)?,
            )?;
        }
        for s in self.sides.values() {
            if let Some(roll) = s.roll {
                let p = draft.edge(s.edge)?.start()?.point() - self.n * roll.radius;
                let frame = Frame::new(p, s.axis(self.n)?, self.n + s.g)?;
                let cylinder =
                    Cylinder::new(frame, Length::from_mm(roll.radius), roll.sense).ok()?;
                draft.face_mut(roll.face)?.surface = Surface::Cylinder(cylinder);
            }
        }
        for &id in &edits.faces {
            edits.loops(&mut draft, id)?;
        }
        edits.finish(body, draft)
    }
}
impl Edits {
    fn finish(self, body: &Brep, mut draft: Draft) -> Option<(Draft, BTreeSet<FaceId>)> {
        for &id in &self.lines {
            let (p, q) = {
                let e = draft.edge(id)?;
                (e.start()?.point(), e.end()?.point())
            };
            let old = body.edge(id)?;
            if (old.end().point() - old.start().point()).dot(q - p) <= 0.
                || p.distance(q) <= body.resolution().zone().mm()
            {
                return None;
            }
            draft.edge_mut(id)?.shape = EdgeShape::Curve {
                curve: Line::through(p, q).ok()?.into(),
                interval: Extent1d::new(0., 1.)?,
            };
        }
        for &id in &self.remove {
            draft.remove_edge(id)?;
        }
        Some((draft, self.faces))
    }
}
pub(super) fn revisit<K>(
    b: &Brep,
    seed: EdgeId,
    target: &Plane,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<K>>, LocalError> {
    let Some(candidate) =
        Plan::revisit(b, seed, target).or_else(|| Plan::independent(b, seed, target))
    else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    budget
        .charge(candidate.1.len() as u64)
        .map_err(scx_curve::CurveError::Exhausted)?;
    validate(b, candidate, true, cx, budget)
}
pub(super) fn slide<K>(
    b: &Brep,
    seed: EdgeId,
    cap: Option<FaceId>,
    target: &Plane,
    pinned: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<K>>, LocalError> {
    let mut budget = cx.budget();
    let candidate = if let Some(plan) = Plan::read(b, seed, cap, target) {
        budget
            .charge(plan.sides.len() as u64)
            .map_err(scx_curve::CurveError::Exhausted)?;
        if pinned {
            plan.sides
                .values()
                .find_map(|s| s.roll)
                .and_then(|r| plan.pinned(b, seed, target, r.normal, BTreeMap::new()))
        } else {
            plan.apply(b, cap, target, target.frame().origin())
        }
    } else {
        None
    };
    let Some(candidate) = candidate else {
        return Ok(None);
    };
    validate(b, candidate, pinned, cx, budget)
}
fn validate<K>(
    b: &Brep,
    (mut draft, faces): (Draft, BTreeSet<FaceId>),
    pinned: bool,
    cx: &mut Cx<'_>,
    mut budget: scx_brep::op::StepBudget,
) -> Result<Option<Done<K>>, LocalError> {
    for &id in &faces {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        if draft.write_pcurves(id, cx.doc).is_err() {
            return Ok(None);
        }
    }
    if pinned {
        for &id in &faces {
            if return_path::ease(&mut draft, id).is_none() {
                return Ok(None);
            }
        }
    }
    // A speculative construction may run into another feature. Leave it
    // to the ordinary solver unless this candidate passes every gate.
    let Ok((made, changes)) = draft.finish(cx.doc) else {
        return Ok(None);
    };
    if super::check_loops(&made, &faces).is_err() {
        return Ok(None);
    }
    let findings = cx
        .metered(&mut budget, |cx| {
            scx_check::check_since(&made, b, &[], cx, scx_check::Scope::Full)
        })
        .map_err(|e| match e {
            scx_check::CheckError::Cancelled => LocalError::Stopped,
            scx_check::CheckError::Exhausted { limit } => LocalError::from(
                scx_curve::CurveError::Exhausted(scx_num::budget::Exhausted { limit }),
            ),
            _ => LocalDefect::Boundary.into(),
        })?;
    if !findings.is_clean() {
        return Ok(None);
    }
    Ok(Some(Done::new(made, changes, Report::empty(budget.used()))))
}
