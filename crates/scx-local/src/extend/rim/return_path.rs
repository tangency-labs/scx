// Written for solidcorex. Apache-2.0.
//! A pinned end cannot always follow a single straight ruling. Retain
//! the two cylindrical ends and connect the parallel spines in the wall
//! by a symmetric pair of tangent arcs. Their tubes are exact ring tori.
use super::{
    BTreeMap, BTreeSet, Brep, Curve, Cylinder, Draft, Edge, EdgeGeom, EdgeId, EdgeShape, EdgeUse,
    Edits, Extent1d, FaceId, Frame, Length, Line, Plan, Plane, Point3, Sense, Side, Surface,
    TANGENT_ANGLE, UseGeom, Vec3, VertexId, VertexRecord, across, arc, between, change_end, fmath,
    line, other, put, section, unit,
};
use scx_brep::{FaceRecord, LoopRecord, Origin};
use scx_surface::Torus;

fn line_shape(a: Point3, b: Point3) -> Option<EdgeShape> {
    Some(EdgeShape::Curve {
        curve: Line::through(a, b).ok()?.into(),
        interval: Extent1d::new(0., 1.)?,
    })
}
fn arc_shape(o: Point3, n: Vec3, a: Point3, b: Point3) -> Option<EdgeShape> {
    let d = a - o;
    section(o, n, d.length(), n, a, b)
}
fn add(d: &mut Draft, ends: [VertexId; 2], shape: EdgeShape, source: EdgeId) -> Option<EdgeId> {
    let id = d.add_edge(EdgeGeom::new(shape, ends)).ok()?;
    d.derive(id, Origin::Edge(source)).ok()?;
    Some(id)
}
fn point(d: &Draft, v: VertexId) -> Option<Point3> {
    Some(d.vertex(v)?.point())
}
fn mark(d: &mut Draft, p: Point3, e: EdgeId) -> Option<VertexId> {
    let v = d.add_vertex(VertexRecord::new(p)).ok()?;
    d.derive(v, Origin::Edge(e)).ok()?;
    Some(v)
}
// Walking a return from its other end reverses the order of its
// sections, not the stored direction of each edge. Keep both the
// vertices and the senses in all incident loops. The new 3D curve
// must run in the edge's own direction when we regenerate its UVs.
fn ordered(d: &Draft, id: EdgeId, [v, w]: [VertexId; 2]) -> Option<[VertexId; 2]> {
    let ends = d.edge(id)?.ends();
    (ends == [v, w] || ends == [w, v]).then_some(ends)
}
fn directed(d: &Draft, id: EdgeId, from: VertexId) -> Option<EdgeUse> {
    let [a, b] = d.edge(id)?.ends();
    let sense = if a == from {
        Sense::Forward
    } else if b == from {
        Sense::Reversed
    } else {
        return None;
    };
    Some(EdgeUse::new(
        id,
        sense,
        UseGeom::Point(scx_num::vector2d::Point2::ORIGIN),
    ))
}
#[derive(Clone, Copy)]
struct Slice {
    rail: VertexId,
    foot: VertexId,
    cross: EdgeId,
}
#[derive(Clone, Copy)]
struct Span {
    rail: EdgeId,
    foot: EdgeId,
    face: FaceId,
}
pub(super) struct Existing {
    cuts: [Slice; 3],
    spans: [Span; 3],
    end: Slice,
}
fn adjacent(b: &Brep, v: VertexId, id: EdgeId) -> Option<Edge<'_>> {
    let mut es = b
        .vertex(v)?
        .edges()
        .filter(|e| e.id() != id && e.fins().len() == 1);
    let next = es.next()?;
    es.next().is_none().then_some(next)
}

impl Existing {
    // Recognise a complete, unbranched return from the sheet itself.
    // In particular a pair of arbitrary toroidal fillets is insufficient:
    // both arc centres, the straight ends and every foot must agree.
    fn read(b: &Brep, s: Side, near: VertexId) -> Option<(Self, Vec3)> {
        let r = s.roll?;
        let mut v = other(b.edge(s.edge)?, near)?;
        let mut prev = Span {
            rail: s.edge,
            foot: r.foot,
            face: r.face,
        };
        let mut cuts = Vec::new();
        let mut spans = Vec::new();
        let mut rings = Vec::new();
        let tol = b.resolution().zone().mm();
        for i in 0..3 {
            let next = adjacent(b, v, prev.rail)?;
            let id = across(next, None)?;
            let f = b.face(id)?;
            if f.loops().len() != 1 || f.uses().count() != 4 {
                return None;
            }
            let cross = between(b, v, prev.face, id)?;
            let foot = other(cross, v)?;
            if !arc(cross) || !b.edge(prev.foot)?.ends().contains(&foot) {
                return None;
            }
            let contact = between(b, foot, id, s.wall)?;
            if contact.fins().len() != 2 {
                return None;
            }
            match f.surface() {
                Surface::Torus(t)
                    if i < 2
                        && (t.minor().mm() - r.radius).abs() <= tol
                        && t.sense() == r.sense
                        && t.frame().z().as_vec().cross(s.g).length() <= TANGENT_ANGLE
                        && arc(next)
                        && arc(contact) =>
                {
                    rings.push(*t);
                }
                Surface::Cylinder(c)
                    if i == 2
                        && (c.radius().mm() - r.radius).abs() <= tol
                        && c.sense() == r.sense
                        && c.frame().z().as_vec().cross(r.axis).length() <= TANGENT_ANGLE
                        && line(next)
                        && line(contact) => {}
                _ => return None,
            }
            cuts.push(Slice {
                rail: v,
                foot,
                cross: cross.id(),
            });
            prev = Span {
                rail: next.id(),
                foot: contact.id(),
                face: id,
            };
            spans.push(prev);
            v = other(next, v)?;
        }
        let [a, c] = rings.as_slice() else {
            return None;
        };
        let radius = a.major().mm();
        if (radius - c.major().mm()).abs() > tol
            || (a.frame().origin().distance(c.frame().origin()) - 2. * radius).abs() > tol
        {
            return None;
        }
        let last = Side::read(b, b.edge(prev.rail)?, None)?;
        if last.wall != s.wall || last.roll?.foot != prev.foot || last.roll?.face != prev.face {
            return None;
        }
        let z = last.roll?.normal;
        let cuts: [Slice; 3] = cuts.try_into().ok()?;
        let centre = |x: Slice| Some(b.vertex(x.foot)?.point() - s.g * r.radius);
        let x = centre(cuts[0])?;
        let y = centre(cuts[2])?;
        let delta = a.frame().origin() - x;
        if delta.cross(z).length() > tol
            || (y - delta - c.frame().origin()).length() > tol
            || centre(cuts[1])?.distance(x + (y - x) * 0.5) > tol
        {
            return None;
        }
        let end = terminal(b, last, v)?;
        Some((
            Self {
                cuts,
                spans: spans.try_into().ok()?,
                end,
            },
            z,
        ))
    }

    fn straighten(self, d: &mut Draft, s: Side) -> Option<()> {
        let roll = s.roll?;
        let [first, ..] = self.cuts;
        change_end(d, s.edge, [first.rail; 2], self.end.rail)?;
        change_end(d, roll.foot, [first.foot; 2], self.end.foot)?;
        let mut loops = d.face(roll.face)?.record().loops.clone();
        let u = loops
            .first_mut()?
            .uses
            .iter_mut()
            .find(|u| u.edge == first.cross)?;
        let from = if d.edge(first.cross)?.geometry().start(u.sense) == first.rail {
            self.end.rail
        } else {
            self.end.foot
        };
        *u = directed(d, self.end.cross, from)?;
        d.edit_face(roll.face, |f| f.loops = loops)?;
        d.edit_face(s.wall, |f| {
            for l in &mut f.loops {
                l.uses
                    .retain(|u| !self.spans.iter().any(|e| e.foot == u.edge));
            }
        })?;
        for p in self.spans {
            d.merge_face(p.face, roll.face)?;
            d.merge_edge(p.rail, s.edge)?;
            d.merge_edge(p.foot, roll.foot)?;
        }
        for joint in self.cuts {
            d.remove_edge(joint.cross)?;
            d.remove_vertex(joint.foot)?;
            d.remove_vertex(joint.rail)?;
        }
        Some(())
    }
}
fn terminal(b: &Brep, s: Side, far: VertexId) -> Option<Slice> {
    let roll = s.roll?;
    let mut crossing = b
        .vertex(far)?
        .edges()
        .filter(|e| arc(*e) && e.fins().any(|f| f.face == roll.face));
    let end = crossing.next()?;
    let foot = other(end, far)?;
    if crossing.next().is_some() || !b.edge(roll.foot)?.ends().contains(&foot) {
        return None;
    }
    Some(Slice {
        rail: far,
        foot,
        cross: end.id(),
    })
}
fn slice(d: &mut Draft, side: Side, at: Point3, up: Vec3, old: Option<Slice>) -> Option<Slice> {
    let roll = side.roll?;
    let p = at + up * roll.radius;
    let q = at + side.g * roll.radius;
    if let Some(pair) = old {
        put(d, pair.rail, p)?;
        put(d, pair.foot, q)?;
        let [v, w] = ordered(d, pair.cross, [pair.rail, pair.foot])?;
        let (p, q) = (point(d, v)?, point(d, w)?);
        d.edge_mut(pair.cross)?.shape = arc_shape(at, unit(up.cross(side.g))?, p, q)?;
        return Some(pair);
    }
    let rail = mark(d, p, side.edge)?;
    let foot = mark(d, q, roll.foot)?;
    let cross = add(
        d,
        [rail, foot],
        arc_shape(at, unit(up.cross(side.g))?, p, q)?,
        side.edge,
    )?;
    Some(Slice { rail, foot, cross })
}
fn cylinder(s: Side, c: Point3, n: Vec3) -> Option<Surface> {
    let r = s.roll?;
    let f = Frame::new(c, s.axis(n)?, s.g + n)?;
    Some(Surface::Cylinder(
        Cylinder::new(f, Length::from_mm(r.radius), r.sense).ok()?,
    ))
}
fn torus(s: Side, o: Point3, c: Point3) -> Option<Surface> {
    let r = s.roll?;
    let f = Frame::new(o, s.g, o - c)?;
    Some(Surface::Torus(
        Torus::new(
            f,
            Length::from_mm(c.distance(o)),
            Length::from_mm(r.radius),
            r.sense,
        )
        .ok()?,
    ))
}
struct Strip {
    side: Side,
    forward: bool,
    feet: Vec<EdgeId>,
    reuse: Option<std::array::IntoIter<Span, 3>>,
}
impl Strip {
    fn append(
        &mut self,
        d: &mut Draft,
        edits: &mut Edits,
        a: Slice,
        b: Slice,
        surface: Surface,
        centre: Option<Point3>,
    ) -> Option<()> {
        let side = self.side;
        let roll = side.roll?;
        let old = self.reuse.as_mut().and_then(Iterator::next);
        let link = |d: &mut Draft, v, w, source, offset, existing| {
            let [v, w] = match existing {
                Some(id) => ordered(d, id, [v, w])?,
                None => [v, w],
            };
            let (p, q) = (point(d, v)?, point(d, w)?);
            let shape = if let Some(o) = centre {
                arc_shape(o + offset, side.g, p, q)?
            } else {
                line_shape(p, q)?
            };
            if let Some(id) = existing {
                d.edge_mut(id)?.shape = shape;
                return Some(id);
            }
            add(d, [v, w], shape, source)
        };
        let rail = link(
            d,
            a.rail,
            b.rail,
            side.edge,
            Vec3::ZERO,
            old.map(|o| o.rail),
        )?;
        let foot = link(
            d,
            a.foot,
            b.foot,
            roll.foot,
            side.g * roll.radius,
            old.map(|o| o.foot),
        )?;
        if let Some(p) = old {
            d.face_mut(p.face)?.surface = surface;
            edits.faces.insert(p.face);
            return Some(());
        }
        self.feet.push(foot);
        let mut uses = vec![
            directed(d, rail, a.rail)?,
            directed(d, b.cross, b.rail)?,
            directed(d, foot, b.foot)?,
            directed(d, a.cross, a.foot)?,
        ];
        if !self.forward {
            uses.reverse();
            for u in &mut uses {
                u.sense = u.sense.reversed();
            }
        }
        let sides = d.face(roll.face)?.record().sides;
        let id = d
            .add_face(FaceRecord::new(surface, sides, vec![LoopRecord::new(uses)]))
            .ok()?;
        d.derive(id, Origin::Face(roll.face)).ok()?;
        edits.faces.insert(id);
        Some(())
    }
}
fn bend(
    body: &Brep,
    d: &mut Draft,
    edits: &mut Edits,
    side: Side,
    near: VertexId,
    n: Vec3,
    old: Option<Existing>,
) -> Option<()> {
    let roll = side.roll?;
    let r = roll.radius;
    let z = roll.normal;
    let last = if let Some(path) = &old {
        path.end
    } else {
        terminal(body, side, other(body.edge(side.edge)?, near)?)?
    };
    let Slice {
        rail: far,
        foot,
        cross: end,
    } = last;
    let c = point(d, near)? - n * r;
    let dest = point(d, far)? - z * r;
    let delta = dest - c;
    let original = body.vertex(far)?.point() - body.vertex(near)?.point();
    let t = if original.dot(roll.axis) < 0. {
        -roll.axis
    } else {
        roll.axis
    };
    if side.g.dot(z).abs() > TANGENT_ANGLE || n.cross(side.g).cross(t).length() > TANGENT_ANGLE {
        return None;
    }
    let h = delta.dot(z);
    let extent = delta.dot(t);
    if extent <= 0. || delta.dot(side.g).abs() > body.resolution().zone().mm() {
        return None;
    }
    if h.abs() <= body.resolution().zone().mm() {
        if let Some(previous) = old {
            previous.straighten(d, side)?;
        }
        d.face_mut(roll.face)?.surface = cylinder(side, c, n)?;
        edits.lines.insert(roll.foot);
        if (n - z).length() < TANGENT_ANGLE {
            edits.lines.insert(side.edge);
        } else {
            let e = d.edge(side.edge)?;
            let (p, q) = (e.start()?.point(), e.end()?.point());
            d.edge_mut(side.edge)?.shape = section(c, t, r, unit((p - q).cross(z + n))?, p, q)?;
        }
        return Some(());
    }
    let land = r.min(extent * 0.25);
    let run = extent - 2. * land;
    let radius = (run * run + h * h) / (4. * h);
    if h.abs() >= run || radius.abs() <= r {
        return None;
    }
    let start = c + t * land;
    let finish = dest - t * land;
    let mid = start + (finish - start) * 0.5;
    let left = start + z * radius;
    let right = finish - z * radius;
    let mut existing = old.as_ref().map(|p| p.cuts.into_iter());
    let mut cut = |p, n| slice(d, side, p, n, existing.as_mut().and_then(Iterator::next));
    let a = cut(start, z)?;
    let b = cut(mid, (mid - left) * (-1. / radius))?;
    let f = cut(finish, z)?;
    let forward = body
        .face(roll.face)?
        .uses()
        .find(|u| u.edge().id() == side.edge)?
        .start()
        .id()
        == near;
    let mut strip = Strip {
        side,
        forward,
        feet: Vec::new(),
        reuse: old.as_ref().map(|p| p.spans.into_iter()),
    };
    if old.is_none() {
        change_end(d, side.edge, [far, far], a.rail)?;
        change_end(d, roll.foot, [foot, foot], a.foot)?;
    }
    let e = d.edge(side.edge)?;
    let (p, q) = (e.start()?.point(), e.end()?.point());
    d.edge_mut(side.edge)?.shape = if (n - z).length() < TANGENT_ANGLE {
        line_shape(p, q)?
    } else {
        let normal = unit((p - q).cross(z + n))?;
        section(c, t, r, normal, p, q)?
    };
    edits.lines.insert(roll.foot);
    let cut = directed(d, a.cross, if forward { a.rail } else { a.foot })?;
    let mut loops = d.face(roll.face)?.record().loops.clone();
    *loops
        .first_mut()?
        .uses
        .iter_mut()
        .find(|u| u.edge == old.as_ref().map_or(end, |p| p.cuts[0].cross))? = cut;
    let surf = cylinder(side, c, n)?;
    d.edit_face(roll.face, |f| {
        f.loops = loops;
        f.surface = surf;
    })?;
    strip.append(d, edits, a, b, torus(side, left, start)?, Some(left))?;
    strip.append(d, edits, b, f, torus(side, right, finish)?, Some(right))?;
    strip.append(d, edits, f, last, cylinder(side, dest, z)?, None)?;
    if old.is_some() {
        return Some(());
    }
    let mut loops = d.face(side.wall)?.record().loops.clone();
    let uses = &mut loops
        .iter_mut()
        .find(|l| l.uses.iter().any(|u| u.edge == roll.foot))?
        .uses;
    let i = uses.iter().position(|u| u.edge == roll.foot)?;
    let mut extra = Vec::new();
    for e in strip.feet {
        extra.push(directed(
            d,
            e,
            if forward {
                d.edge(e)?.start()?.id()
            } else {
                d.edge(e)?.end()?.id()
            },
        )?);
    }
    let at = if forward {
        i + 1
    } else {
        extra.reverse();
        i
    };
    uses.splice(at..at, extra);
    d.edit_face(side.wall, |f| f.loops = loops)?;
    Some(())
}
impl Plan {
    // A previous single-edge turn can leave two independent straight
    // returns with different directions, or a straight roll flanked by
    // two planes. Read the common wall direction, not a tilted top rail.
    pub(super) fn independent(
        body: &Brep,
        seed: EdgeId,
        target: &Plane,
    ) -> Option<(Draft, BTreeSet<FaceId>)> {
        let edge = body.edge(seed)?;
        if !line(edge) || edge.fins().len() != 1 {
            return None;
        }
        let picked = Side::read(body, edge, None)?;
        let mut sides = BTreeMap::from([(seed, picked)]);
        let mut corners = BTreeMap::new();
        let mut up = None;
        let mut changed = false;
        for v in edge.ends() {
            let e = adjacent(body, v, seed)?;
            if !line(e) {
                return None;
            }
            let side = Side::read(body, e, None)?;
            let mut z = unit(picked.g.cross(side.g))?;
            let roll = match (picked.roll, side.roll) {
                (None, None) => {
                    sides.insert(side.edge, side);
                    corners.insert(v, [seed, side.edge]);
                    continue;
                }
                (Some(r), None) => r,
                (None, Some(r)) => {
                    let opposite = adjacent(body, other(e, v)?, e.id())?;
                    if !line(opposite) {
                        return None;
                    }
                    let flat = Side::read(body, opposite, None)?;
                    if flat.roll.is_some() || flat.g.dot(z).abs() > TANGENT_ANGLE {
                        return None;
                    }
                    sides.insert(flat.edge, flat);
                    r
                }
                _ => return None,
            };
            if z.dot(roll.normal) < 0. {
                z = -z;
            }
            if up.is_some_and(|x: Vec3| (x - z).length() > TANGENT_ANGLE) {
                return None;
            }
            up = Some(z);
            sides.insert(side.edge, side);
            corners.insert(v, [seed, side.edge]);
            if (roll.normal - z).length() > TANGENT_ANGLE
                || (e.end().point() - e.start().point()).dot(z).abs()
                    > body.resolution().zone().mm()
            {
                changed = true;
            }
        }
        let old = up?;
        if !changed {
            return None;
        }
        let mut n = target.frame().z().as_vec();
        if n.dot(old) < 0. {
            n = -n;
        }
        Self { sides, corners, n }.pinned(body, seed, target, old, BTreeMap::new())
    }
    pub(super) fn revisit(
        body: &Brep,
        seed: EdgeId,
        target: &Plane,
    ) -> Option<(Draft, BTreeSet<FaceId>)> {
        let e = body.edge(seed)?;
        if !line(e) || e.fins().len() != 1 {
            return None;
        }
        let picked = Side::read(body, e, None)?;
        let mut sides = BTreeMap::from([(seed, picked)]);
        let mut corners = BTreeMap::new();
        let mut paths = BTreeMap::new();
        let mut up = None;
        for v in e.ends() {
            let edge = adjacent(body, v, seed)?;
            let mut s = Side::read_end(body, edge, None, true)?;
            if let Some(mut roll) = s.roll {
                let (path, z) = Existing::read(body, s, v)?;
                if up.is_some_and(|x: Vec3| (x - z).length() > TANGENT_ANGLE) {
                    return None;
                }
                up = Some(z);
                roll.normal = z;
                s.roll = Some(roll);
                paths.insert(s.edge, path);
            } else if !line(edge) {
                return None;
            }
            sides.insert(s.edge, s);
            corners.insert(v, [seed, s.edge]);
        }
        let old = up?;
        let mut n = target.frame().z().as_vec();
        if n.dot(old) < 0. {
            n = -n;
        }
        Self { sides, corners, n }.pinned(body, seed, target, old, paths)
    }
    pub(super) fn pinned(
        &self,
        body: &Brep,
        seed: EdgeId,
        target: &Plane,
        old: Vec3,
        mut paths: BTreeMap<EdgeId, Existing>,
    ) -> Option<(Draft, BTreeSet<FaceId>)> {
        let picked = *self.sides.get(&seed)?;
        let g = picked.g;
        let n = unit(self.n - g * g.dot(self.n))?;
        if self.n.dot(old) <= TANGENT_ANGLE
            || g.dot(old).abs() > TANGENT_ANGLE
            || n.dot(old) <= TANGENT_ANGLE
        {
            return None;
        }
        let mut d = body.edit();
        let mut edits = Edits::default();
        edits.faces.insert(picked.wall);
        edits.lines.insert(seed);
        let mut bends = Vec::new();
        let mut straight = false;
        for v in body.edge(seed)?.ends() {
            let pair = self.corners.get(&v)?;
            let side = *self.sides.get(pair.iter().find(|&&id| id != seed)?)?;
            let at = point(&d, v)?;
            let to = target.frame().origin();
            let at = at + old * ((to - at).dot(self.n) / self.n.dot(old));
            let normal = if picked.roll.is_some() { n } else { old };
            // A round running out on a plane can turn about its pinned
            // end. It needs no curved return and both of its rails stay
            // straight, even when the opposite round turns independently.
            if let Some(roll) = side.roll
                && picked.roll.is_none()
                && paths.is_empty()
                && side.g.dot(old).abs() <= TANGENT_ANGLE
            {
                let far = other(body.edge(side.edge)?, v)?;
                let remote = adjacent(body, far, side.edge)?;
                if let Some(flat) = self
                    .sides
                    .get(&remote.id())
                    .copied()
                    .filter(|s| s.roll.is_none())
                {
                    let pin = point(&d, far)?;
                    let mut up = unit((at - pin).cross(side.g))?;
                    if up.dot(old) < 0. {
                        up = -up;
                    }
                    edits.join(body, &mut d, v, up, at, picked, side)?;
                    edits.join(body, &mut d, far, up, pin, flat, side)?;
                    if point(&d, far)?.distance(pin) > body.resolution().zone().mm() {
                        return None;
                    }
                    put(&mut d, far, pin)?;
                    d.face_mut(roll.face)?.surface = cylinder(side, pin - up * roll.radius, up)?;
                    edits.faces.extend([side.wall, roll.face, flat.wall]);
                    edits.lines.extend([roll.foot, side.edge]);
                    straight = true;
                    continue;
                }
            }
            edits.join(body, &mut d, v, normal, at, picked, side)?;
            edits.faces.insert(side.wall);
            if let Some(roll) = side.roll {
                edits.faces.insert(roll.face);
                bends.push((side, v, normal));
            } else {
                edits.lines.insert(side.edge);
            }
        }
        if !straight && bends.is_empty() && picked.roll.is_none() {
            return None;
        }
        if let Some(roll) = picked.roll {
            let at = d.edge(seed)?.start()?.point() - n * roll.radius;
            d.face_mut(roll.face)?.surface = cylinder(picked, at, n)?;
            edits.faces.insert(roll.face);
            edits.lines.insert(roll.foot);
        }
        for &id in &edits.faces {
            edits.loops(&mut d, id)?;
        }
        for (s, v, n) in bends {
            bend(body, &mut d, &mut edits, s, v, n, paths.remove(&s.edge))?;
        }
        edits.finish(body, d)
    }
}
/// Let the free cut enter the circular part along its tangent. On the end
/// cylinder the axial coordinate is linear and the angular coordinate a
/// cubic with zero endpoint slopes. In one quarter the half-angle tangent
/// is affine in that coordinate. The lifted curve is therefore rational
/// of degree seven, built by multiplying the Bernstein coefficients.
pub(super) fn ease(d: &mut Draft, id: FaceId) -> Option<()> {
    use scx_curve::Curve2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    let face = d.face(id)?;
    let Surface::Cylinder(c) = face.surface() else {
        return Some(());
    };
    let Some(u) = face.record().loops.first()?.uses.iter().find(|u| {
        d.edge(u.edge).is_some_and(|e| {
            e.fins().len() == 1
                && matches!(
                    e.shape(),
                    Some(EdgeShape::Curve {
                        curve: Curve::Ellipse(_),
                        ..
                    })
                )
        })
    }) else {
        return Some(());
    };
    let edge = u.edge;
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    let a = curve.point(interval.min());
    let b = curve.point(interval.max());
    let arcs = c.arcs();
    let span = arcs.length() / 4.;
    let k = (a.x / span).floor();
    if (b.x / span).floor() != k {
        return None;
    }
    let middle = (k + 0.5) * span;
    let angle = arcs.angle(middle);
    let tau = |u| fmath::tan((arcs.angle(u) - angle) * 0.5);
    let s = tau(a.x);
    let t = tau(b.x);
    let f = c.frame();
    let x = f.x().as_vec() * fmath::cos(angle) + f.y().as_vec() * fmath::sin(angle);
    let y = f.z().as_vec().cross(x);
    let w = [s, s, t, t];
    let mut points = [Vec3::ZERO; 8];
    let mut weights = [0.; 8];
    let bin = [1., 3., 3., 1.];
    let row = [1., 7., 21., 35., 35., 21., 7., 1.];
    for (i, (wi, bi)) in w.into_iter().zip(bin).enumerate() {
        for (j, (wj, bj)) in w.into_iter().zip(bin).enumerate() {
            let radial = (x * (1. - wi * wj) + y * (wi + wj)) * c.radius().mm();
            let den = 1. + wi * wj;
            for (l, z) in [a.y, b.y].into_iter().enumerate() {
                let h = i + j + l;
                let scale = bi * bj / row.get(h)?;
                *points.get_mut(h)? +=
                    (radial + f.z().as_vec() * (z * den * c.sense().sign())) * scale;
                *weights.get_mut(h)? += den * scale;
            }
        }
    }
    let origin = f.origin();
    let pts = points
        .into_iter()
        .zip(weights)
        .map(|(p, w)| (origin + p / w).to_array())
        .collect();
    let knots = |k| KnotVector::new(k, [vec![0.; k + 1], vec![1.; k + 1]].concat()).ok();
    let xyz = NurbsCurve::new(knots(7)?, pts, Some(weights.to_vec())).ok()?;
    let uv = NurbsCurve::new(
        knots(3)?,
        vec![
            [a.x, a.y],
            [a.x, a.y + (b.y - a.y) / 3.],
            [b.x, b.y + (a.y - b.y) / 3.],
            [b.x, b.y],
        ],
        None,
    )
    .ok()?;
    let interval = Extent1d::new(0., 1.)?;
    d.edge_mut(edge)?.shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(xyz)),
        interval,
    };
    d.edit_face(id, |f| {
        let u = f
            .loops
            .first_mut()?
            .uses
            .iter_mut()
            .find(|u| u.edge == edge)?;
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(uv)),
            interval,
        };
        Some(())
    })?
}
