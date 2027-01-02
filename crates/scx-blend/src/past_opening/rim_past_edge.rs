// Written for solidcorex. Apache-2.0.
//! A blend on the part of a hole's rim that one flat face holds, wider than the hole reaches past
//! that face's edge (scx issue 2977): a hole through the edge of a bevel, blended on the bevel.
//!
//! The rim's picked part ends on the edge between its flat face and the next one. A blend a
//! little wide there is cut by the next face, as at any end. A wider one leaves the hole's wall
//! before it reaches that face, so it has no section there to end with, and is refused. What the
//! blend takes off is told all the same: it is the blend of the whole rim on the flat face carried
//! on past its edge, where the part has material. So the half space under that face is taken, with the
//! hole through it ([`half_space`]); its rim, one closed curve, is blended; and what that takes off
//! (the ring) is cut from the part. The same holds for a post cut off by the face, and for a disc whose rim
//! a bite or a flat side parts.
//!
//! **Decided from the geometry** ([`rim`]), after the blend at the edge's own ends was refused:
//! - one ask of one size, on edges that all lie between one plane and one cylinder (whose seam may
//!   part them), and make one open run;
//! - every other edge between that plane and that cylinder is picked too, beside the run or away from it (a
//!   second hole can part a rim, and a narrow face hold two parts of one): the whole rim's blend would take
//!   it unasked;
//! - the picked edges are convex, and at the run's ends the part falls away, across convex edges alone.
//!   Beside a wall that stands on the flat face the carried-on blend would cut under the wall.
//!
//! **What is cut** is one piece, and only the faces of the rim and those at the run's ends bound it.
//! A pocket or another hole nearby that the ring runs into is none of those, and the refusal stays. On the
//! part only the blend's faces are left of the ring: where the hole ends higher than the ring does, the ring
//! would go on into the material under its floor and leave its own wall there.
//! Nothing here is sampled that the blend of a closed rim does not sample.
//!
//! scx's own, tried after the refusal and not chosen before it: each face it makes owes
//! [`Owed::ScxRetry`]. Its body is the one the ordinary blend gives where both build: the ends' sections
//! there are the carried-on blend's too. Each made face names the first edge asked: the run is one
//! part of the rim, however many edges it is in.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Raise, Report, Warning, WarningKind};
use scx_brep::{
    Brep, Changes, EdgeId, Entity, FaceId, FaceSide, Operand, Origin, Origins, VertexId,
};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::{Cylinder, Surface};

use super::{Meter, Step};
use crate::fill_past_rim::frame_square_to;
use crate::insert::{Blended, InsertError, MadeFace, OverOpeningWhy};
use crate::plan::{Character, Earlier, character};
use crate::split_back::gone;
use crate::{Bend, BlendAsk, BlendOptions, Chamfer, PlanError, Size};

/// The least cosine between the cylinder's axis and the plane's normal: flatter, the rim runs on far
/// past the part.
const STEEP: f64 = 0.05;

/// What [`sides`] reads at most.
const SIDES: u64 = 3;

/// The largest sine between two axes read as one.
const ONE_AXIS: f64 = 1e-9;

/// The steps of a walk paid for at once.
const BLOCK: u64 = 64;

/// A walk paid for ahead in blocks of [`BLOCK`] steps, the stop looked at before each.
#[derive(Default)]
struct Walk {
    /// The steps paid and not taken.
    left: u64,
}

impl Walk {
    /// Pays for the next step.
    ///
    /// # Errors
    ///
    /// Those of [`Meter::pay`].
    fn step(&mut self, m: &mut Meter, cx: &mut Cx<'_>) -> Result<(), InsertError> {
        if self.left == 0 {
            m.pay(BLOCK, cx)?;
            self.left = BLOCK;
        }
        self.left -= 1;
        Ok(())
    }
}

/// The rim a blend's picks are part of.
struct Rim {
    /// The flat face.
    plane: FaceId,
    /// Its outward normal.
    up: Vec3,
    /// The cylinder the wall lies on.
    wall: Cylinder,
    /// The wall's faces beside the picks.
    walls: BTreeSet<FaceId>,
    /// Whether the material is outside the cylinder.
    hole: bool,
    /// The faces at the run's ends.
    beside: BTreeSet<FaceId>,
}

/// `asks` blended as part of a whole rim (module docs); `None` where it is no such part, or a step
/// gives nothing: the refusal before stands.
///
/// # Errors
///
/// A stop, a spent budget, and a defect of the blend of the whole rim.
pub(crate) fn blend_past_edge(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let [ask] = asks else { return Ok(None) };
    let one_size = matches!(
        ask.size,
        Size::Radius(_) | Size::ChordWidth(_) | Size::Chamfer(_)
    );
    let plain = opts.setbacks.is_empty()
        && opts.edge_turns.is_empty()
        && opts.corner_at.is_empty()
        && opts.edge_extensions.is_empty()
        && !opts.ends.stops();
    if !one_size || !plain {
        return Ok(None);
    }
    let mut m = Meter::new(cx, spent, false, None)?;
    let Some(rim) = rim(body, ask, &mut m, cx)? else {
        return Ok(None);
    };
    let mark = cx.scratch.owed_mark();
    let done = cut(body, ask, &rim, opts, &mut m, cx);
    let Some((mut done, made)) = done? else {
        drop(cx.scratch.take_owed(mark));
        return Ok(None);
    };
    let edge = made.first().map(|f| f.edge);
    let mut walk = Walk::default();
    let mut said = Vec::new();
    for w in core::mem::take(&mut done.report.warnings) {
        walk.step(&mut m, cx)?;
        said.extend(edge.and_then(|edge| told(w, body, &done.body, edge)));
    }
    let mut raised: Vec<Raise> = Vec::new();
    for r in core::mem::take(&mut done.report.raised) {
        walk.step(&mut m, cx)?;
        if !gone(&done.body, r.entity) {
            raised.push(r);
        }
    }
    let changes = core::mem::take(&mut done.changes);
    done.changes = own(changes, &made, &mut walk, &mut m, cx)?;
    done.report = Report::new(said, Vec::new(), raised, m.used());
    // a second route after the refusal, not one chosen before it: said on each face it makes, and settled
    // with what the Boolean said, in the one walk of the body's records there is here
    for f in &made {
        cx.scratch.owe(Owed::ScxRetry, Some(Entity::Face(f.face)));
    }
    done.settle(cx.scratch, mark);
    Ok(Some(Blended::new(done.kind(), made, Vec::new())))
}

/// The last Boolean's changes as the blend's own, as [`crate::carry_on::own`] gives them: each made face is
/// made from its edge, and what else came of the ring is new. Every entry of the three tables is paid for
/// before it is read.
fn own(
    changes: Changes,
    made: &[MadeFace],
    walk: &mut Walk,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Changes, InsertError> {
    let mut edges: BTreeMap<FaceId, EdgeId> = BTreeMap::new();
    for f in made {
        walk.step(m, cx)?;
        edges.entry(f.face).or_insert(f.edge);
    }
    let mut c = changes.map_operand_origins_by(
        |_, _, _| Ok(Vec::new()),
        |n| (0..n).try_for_each(|_| walk.step(m, cx)),
    )?;
    for (f, origins) in &mut c.faces.created {
        walk.step(m, cx)?;
        if let Some(&edge) = edges.get(f) {
            *origins = Origins::new(vec![Origin::Edge(edge)]);
        }
    }
    Ok(c)
}

/// `w` of the last Boolean, on `out`, as the blend's own: a feature thinner than the resolution that it left
/// out is said of the picked edge, as the crease trim says it (row PF10170), for the face named is the
/// Boolean's own; the removal itself is on the body's record. So is anything else said of a face,
/// an edge or a vertex that neither body has, but a raised accuracy: nothing is left that has it. One said of
/// a region or a shell is as the Boolean said it.
fn told(w: Warning, body: &Brep, out: &Brep, edge: EdgeId) -> Option<Warning> {
    let nowhere = gone(out, w.entity) && gone(body, w.entity);
    if nowhere && w.kind == WarningKind::AccuracyRaised {
        return None;
    }
    let removed = matches!(w.kind, WarningKind::FeatureRemoved { .. });
    let entity = if removed || nowhere {
        Entity::Edge(edge)
    } else {
        w.entity
    };
    Some(Warning {
        entity,
        kind: w.kind,
    })
}

/// How many solid regions `body` has.
fn solids(body: &Brep, m: &mut Meter, cx: &mut Cx<'_>) -> Result<usize, InsertError> {
    m.pay(1 + body.region_slots() as u64, cx)?;
    Ok(body.regions().filter(|r| r.is_solid()).count())
}

/// The two faces of `e`, the flat one first; `None` for any other edge. At most three of its uses are read,
/// which [`SIDES`] pays for.
fn sides(body: &Brep, e: EdgeId) -> Option<(FaceId, FaceId, Cylinder)> {
    let mut fins = body.edge(e)?.fins().map(|f| f.face);
    let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
        return None;
    };
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    match (surface(a)?, surface(b)?) {
        (Surface::Plane(_), Surface::Cylinder(c)) => Some((a, b, *c)),
        (Surface::Cylinder(c), Surface::Plane(_)) => Some((b, a, *c)),
        _ => None,
    }
}

/// Whether two cylinders are one, to `zone`.
fn same(a: &Cylinder, b: &Cylinder, zone: f64) -> bool {
    let (p, q) = (a.frame(), b.frame());
    let axis = Vec3::from(p.z());
    axis.cross(q.z().into()).length() <= ONE_AXIS
        && (q.origin() - p.origin()).cross(axis).length() <= zone
        && (a.radius().mm() - b.radius().mm()).abs() <= zone
}

/// Whether the part falls away on both sides of the edge `e`, by a blend's `size`: a sharp convex edge.
fn falls_away(
    body: &Brep,
    e: EdgeId,
    size: f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let bend = m.run(
        cx,
        |cx| {
            let mut budget = cx.budget();
            let bend = character(body, e, size, &mut budget, cx.stop);
            cx.scratch.note_charged(budget.uncounted());
            bend
        },
        |_| 0,
    )?;
    match bend {
        Ok(bend) => Ok(bend == Character::Sharp(Bend::Convex)),
        Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => Err(InsertError::Plan(e)),
        // one that cannot be read is no reason to change the refusal there was
        Err(_) => Ok(false),
    }
}

/// Whether an edge that is not picked lies between the wall and the flat face's plane: another part of the
/// same rim, beyond a second hole or the plane's far edge. The whole rim's blend would take it too.
fn goes_on_elsewhere(
    body: &Brep,
    (plane, up): (FaceId, Vec3),
    picks: &BTreeSet<EdgeId>,
    on_wall: &impl Fn(FaceId) -> bool,
    zone: f64,
    (walk, m): (&mut Walk, &mut Meter),
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let flat = |f: FaceId| match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Some((p.frame().origin(), Vec3::from(p.frame().z()))),
        _ => None,
    };
    let on = flat(plane).map(|(o, _)| o);
    // a face of the same plane, written with either normal
    let level = |f: FaceId| {
        f == plane
            || matches!((on, flat(f)), (Some(o), Some((p, n)))
                if n.cross(up).length() <= ONE_AXIS && (p - o).dot(up).abs() <= zone)
    };
    // the empty slots the walk passes over
    m.pay((body.edge_slots() - body.edges().len()) as u64, cx)?;
    for edge in body.edges() {
        walk.step(m, cx)?;
        if picks.contains(&edge.id()) {
            continue;
        }
        let (mut wall, mut top) = (false, false);
        for fin in edge.fins() {
            walk.step(m, cx)?;
            wall |= on_wall(fin.face);
            top |= level(fin.face);
        }
        if wall && top {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The rim the picks of `ask` are an open part of (module docs), `None` where they are not.
fn rim(body: &Brep, ask: &BlendAsk, m: &mut Meter, cx: &mut Cx<'_>) -> Step<Rim> {
    let zone = body.resolution().zone().mm();
    let size = ask.size.scale().mm();
    let mut walk = Walk::default();
    let mut picks: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in &ask.edges {
        walk.step(m, cx)?;
        picks.insert(e);
    }
    m.pay(SIDES, cx)?;
    let Some((plane, _, wall)) = ask.edges.first().and_then(|&e| sides(body, e)) else {
        return Ok(None);
    };
    // the picked edges at each vertex
    let mut at: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut walls = BTreeSet::new();
    for &e in &picks {
        m.pay(SIDES, cx)?;
        let (Some(edge), Some((p, w, c))) = (body.edge(e), sides(body, e)) else {
            return Ok(None);
        };
        if p != plane || !same(&wall, &c, zone) || !falls_away(body, e, size, m, cx)? {
            return Ok(None);
        }
        walls.insert(w);
        for v in [edge.start().id(), edge.end().id()] {
            *at.entry(v).or_default() += 1;
        }
    }
    // one open run: one more vertex than edges, two of them at one edge alone
    let mut ends: Vec<VertexId> = Vec::new();
    for (&v, &n) in &at {
        walk.step(m, cx)?;
        if n == 1 {
            ends.push(v);
        }
    }
    if ends.len() != 2 || at.len() != picks.len() + 1 {
        return Ok(None);
    }
    let on_wall = |f: FaceId| match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Cylinder(c)) => same(&wall, c, zone),
        _ => false,
    };
    let mut beside = BTreeSet::new();
    for &v in at.keys() {
        let Some(vertex) = body.vertex(v) else {
            return Ok(None);
        };
        let end = ends.contains(&v);
        for edge in vertex.edges() {
            walk.step(m, cx)?;
            if picks.contains(&edge.id()) {
                continue;
            }
            let mut faces: Vec<FaceId> = Vec::new();
            for fin in edge.fins() {
                walk.step(m, cx)?;
                faces.push(fin.face);
            }
            // the wall's own seam
            if faces.iter().all(|&f| on_wall(f)) {
                continue;
            }
            if !end || (faces.contains(&plane) && faces.iter().any(|&f| on_wall(f))) {
                return Ok(None);
            }
            if !falls_away(body, edge.id(), size, m, cx)? {
                return Ok(None);
            }
            beside.extend(faces);
        }
    }
    let Some(up) = crate::runout::outward(body, plane) else {
        return Ok(None);
    };
    let paid = (&mut walk, &mut *m);
    if goes_on_elsewhere(body, (plane, up), &picks, &on_wall, zone, paid, cx)? {
        return Ok(None);
    }
    // the natural normal of the wall leads away from its axis for a forward sense
    let Some(front) = walls.first().and_then(|&w| body.face(w)) else {
        return Ok(None);
    };
    let solid = front.shell(FaceSide::Front).region().is_solid();
    Ok(Some(Rim {
        plane,
        up,
        hole: solid == (wall.sense().sign() > 0.0),
        wall,
        walls,
        beside,
    }))
}

/// The half space under the rim's plane as far as a blend of `reach` goes, with the hole through it, or
/// the post alone under it; with it the plane's face and the wall's there, and the edges between them.
fn half_space(rim: &Rim, on: Point3, size: f64, m: &mut Meter, cx: &mut Cx<'_>) -> Step<Under> {
    let axis = Vec3::from(rim.wall.frame().z());
    let (o, r) = (rim.wall.frame().origin(), rim.wall.radius().mm());
    let square = axis.dot(rim.up);
    if square.abs() < STEEP {
        return Ok(None);
    }
    let at = o + axis * ((on - o).dot(rim.up) / square);
    // the ball of a round touches the faces of the sharpest corner of the rim this far from the edge
    // (two unit vectors' product may round to a hair over one)
    let sharp = fmath::acos((1.0 - square * square).max(0.0).sqrt());
    let foot = 2.0 * size / fmath::tan(sharp / 2.0);
    let half = r / square.abs() + foot + size;
    let Some(frame) = frame_square_to(at, rim.up) else {
        return Ok(None);
    };
    let corners = [[-half, -half], [half, -half], [half, half], [-half, half]]
        .map(|[x, y]| Point2::new(x, y));
    let [a, b, c, d] = corners;
    let outline = vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::line(c, d),
        Segment::line(d, a),
    ];
    let Some(block) = m.prism(&frame, outline, Vec::new(), [-2.0 * half, 0.0], cx)? else {
        return Ok(None);
    };
    // long enough to leave the block at both ends, its seam where the wall's is
    let long = 4.0 * half / square.abs();
    let frame = Frame::new(at - axis * long, axis, rim.wall.frame().x().into());
    let Some(frame) = frame else { return Ok(None) };
    let made = m.run(
        cx,
        |cx| {
            let long = Length::from_mm(2.0 * long);
            scx_make::cylinder(&frame, rim.wall.radius(), long, cx)
        },
        |_| 0,
    )?;
    let post = match made {
        Ok(made) => made.body,
        Err(e) => return m.failed(e.kind(), || OverOpeningWhy::Make(e), cx),
    };
    let how = if rim.hole {
        BooleanOp::Subtract
    } else {
        BooleanOp::Intersect
    };
    let Some(done) = m.op(&block, &post, how, cx)? else {
        return Ok(None);
    };
    let body = done.body;
    let zone = body.resolution().zone().mm();
    let top = |f: FaceId| match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => {
            Vec3::from(p.frame().z()).cross(rim.up).length() <= ONE_AXIS
                && (p.frame().origin() - at).dot(rim.up).abs() <= zone
        }
        _ => false,
    };
    let (mut edges, mut faces) = (Vec::new(), None);
    for e in body.edges().map(scx_brep::Edge::id) {
        m.pay(SIDES, cx)?;
        if let Some((p, w, _)) = sides(&body, e)
            && top(p)
        {
            edges.push(e);
            faces = Some([p, w]);
        }
    }
    Ok(faces.map(|faces| Under { body, edges, faces }))
}

/// [`half_space`]'s answer.
struct Under {
    body: Brep,
    /// The rim.
    edges: Vec<EdgeId>,
    /// The plane's face and the wall's.
    faces: [FaceId; 2],
}

/// `size` asked along the plane's face or the wall's of `rim`, along the same of `to`.
fn along(size: &Size, rim: &Rim, to: [FaceId; 2]) -> Size {
    let of = |f: FaceId| if f == rim.plane { to[0] } else { to[1] };
    let mut size = size.clone();
    if let Size::Chamfer(
        Chamfer::Distances { along, .. }
        | Chamfer::Offsets { along, .. }
        | Chamfer::DistanceAngle { along, .. },
    ) = &mut size
    {
        *along = of(*along);
    }
    size
}

/// `body` less what the blend of the whole rim takes off, and the blend's faces on it.
fn cut(
    body: &Brep,
    ask: &BlendAsk,
    rim: &Rim,
    opts: &BlendOptions,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Done<scx_boolean::NoItems>, Vec<MadeFace>)> {
    let Some(&edge) = ask.edges.first() else {
        return Ok(None);
    };
    let Some(on) = body.edge(edge).map(|e| e.start().point()) else {
        return Ok(None);
    };
    let Some(under) = half_space(rim, on, ask.size.scale().mm(), m, cx)? else {
        return Ok(None);
    };
    let whole = [BlendAsk {
        edges: under.edges,
        size: along(&ask.size, rim, under.faces),
        section: ask.section,
    }];
    let blended = m.run(
        cx,
        |cx| crate::insert::blend_after(&under.body, &whole, opts, Earlier::default(), cx),
        |r| r.as_ref().map_or(0, |b| b.done.report.work),
    )?;
    let blended = match blended {
        Ok(done) => done,
        Err(e) if e.is_final() || e.kind() == scx_num::error::ErrorKind::Defect => {
            return Err(e.end_on_part(edge));
        }
        Err(_) => return Ok(None),
    };
    let Some(ring) = m.op(&under.body, &blended.done.body, BooleanOp::Subtract, cx)? else {
        return Ok(None);
    };
    // what it takes off the part: one piece, bounded by the ring, the rim's faces and those beside
    // the run's ends
    let Some(taken) = m.op(body, &ring.body, BooleanOp::Intersect, cx)? else {
        return Ok(None);
    };
    if solids(&taken.body, m, cx)? != 1 {
        return Ok(None);
    }
    let known = |f: FaceId| f == rim.plane || rim.walls.contains(&f) || rim.beside.contains(&f);
    let of_ring = Operand::from_raw(1);
    let mut walk = Walk::default();
    m.pay(
        (taken.body.face_slots() - taken.body.faces().len()) as u64,
        cx,
    )?;
    for f in taken.body.faces().map(scx_brep::Face::id) {
        walk.step(m, cx)?;
        let Some(from) = taken.changes.faces.origins(f) else {
            if known(f) {
                continue;
            }
            return Ok(None);
        };
        for o in from {
            walk.step(m, cx)?;
            let told = match *o {
                Origin::Face(g) => known(g),
                Origin::Operand(k, _) => k == of_ring,
                _ => false,
            };
            if !told {
                return Ok(None);
            }
        }
    }
    let Some(done) = m.op(body, &ring.body, BooleanOp::Subtract, cx)? else {
        return Ok(None);
    };
    if solids(&done.body, m, cx)? != solids(body, m, cx)? {
        return Ok(None);
    }
    for &e in &ask.edges {
        walk.step(m, cx)?;
        if done.body.edge(e).is_some() {
            return Ok(None);
        }
    }
    // the blend's faces, through the ring onto the part
    let on_ring = by_operand_face(&ring.changes, &mut walk, m, cx)?;
    let on_part = by_operand_face(&done.changes, &mut walk, m, cx)?;
    let mut blends: BTreeSet<FaceId> = BTreeSet::new();
    let mut made = Vec::new();
    for b in &blended.made {
        walk.step(m, cx)?;
        for f in on_ring.get(&b.face).into_iter().flatten() {
            walk.step(m, cx)?;
            blends.insert(*f);
            for &face in on_part.get(f).into_iter().flatten() {
                walk.step(m, cx)?;
                made.push(MadeFace {
                    face,
                    edge,
                    chain: 0,
                    ask: 0,
                    wedge: None,
                    blend: b.blend.clone(),
                });
            }
        }
    }
    // no other face of the ring is left on the part
    for f in on_part.keys() {
        walk.step(m, cx)?;
        if !blends.contains(f) {
            return Ok(None);
        }
    }
    if made.is_empty() {
        return Ok(None);
    }
    Ok(Some((done, made)))
}

/// The new faces that came of each face of the second operand, in one reading of `changes`.
fn by_operand_face(
    changes: &Changes,
    walk: &mut Walk,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<BTreeMap<FaceId, Vec<FaceId>>, InsertError> {
    let mut of: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for (f, origins) in &changes.faces.created {
        walk.step(m, cx)?;
        for o in origins {
            walk.step(m, cx)?;
            if let Origin::Operand(k, Entity::Face(from)) = *o
                && k == Operand::from_raw(1)
            {
                of.entry(from).or_default().push(*f);
            }
        }
    }
    Ok(of)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_curve::Curve;
    use scx_num::budget::Stop;
    use scx_num::frame::Sense;
    use scx_planar::Region;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made::{self, Span};

    use super::super::tests::{fail_after, steps};
    use super::*;
    use crate::carry_on::stops;

    /// The points of a side of `n` teeth from `(0, 0)` to `(40, 0)`, which makes a part of many edges.
    fn teeth(n: u32) -> Vec<Point2> {
        let at = |i: u32| {
            Point2::new(
                40.0 * f64::from(i) / f64::from(n),
                if i % 2 == 1 { -1.0 } else { 0.0 },
            )
        };
        (0..=n).map(at).collect()
    }

    /// `points` joined by lines.
    fn lines(points: &[Point2]) -> Vec<Segment> {
        let next = points.iter().skip(1);
        points
            .iter()
            .zip(next)
            .map(|(a, b)| Segment::line(*a, *b))
            .collect()
    }

    /// A plate 5 high under `outer`, with a square hole of side 0.4 about `hole` through it.
    fn plate(outer: Vec<Segment>, hole: Option<Point2>) -> Brep {
        let doc = Document::default();
        let holes = hole.map(|c| {
            let q = |x, y| Point2::new(c.x + x, c.y + y);
            let ring = [q(-0.2, -0.2), q(-0.2, 0.2), q(0.2, 0.2), q(0.2, -0.2)];
            lines(&[ring.as_slice(), &[q(-0.2, -0.2)]].concat())
        });
        let region = Region::new(outer, holes.into_iter().collect(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// A toothed plate with half a hole of radius 3 in its far side.
    fn bitten(hole: Option<Point2>) -> Brep {
        let q = Point2::new;
        let mut outer = teeth(300);
        outer.extend([q(40.0, 20.0), q(23.0, 20.0)]);
        let mut outer = lines(&outer);
        let bite = Segment::arc(q(20.0, 20.0), q(23.0, 20.0), q(17.0, 20.0), Sense::Reversed);
        outer.push(bite);
        outer.extend(lines(&[q(17.0, 20.0), q(0.0, 20.0), q(0.0, 0.0)]));
        plate(outer, hole)
    }

    /// A toothed plate with a hole of radius 3 that a slot parts in two on both sides.
    fn parted() -> Brep {
        let q = Point2::new;
        let (c, y) = (q(20.0, 10.0), 8.75_f64.sqrt());
        let mut right = teeth(300);
        right.extend([q(40.0, 20.0), q(20.5, 20.0), q(20.5, 10.0 + y)]);
        let mut outer = lines(&right);
        outer.push(Segment::arc(
            c,
            q(20.5, 10.0 + y),
            q(20.5, 10.0 - y),
            Sense::Reversed,
        ));
        let foot = [
            q(20.5, 10.0 - y),
            q(20.5, 5.0),
            q(19.5, 5.0),
            q(19.5, 10.0 - y),
        ];
        outer.extend(lines(&foot));
        outer.push(Segment::arc(
            c,
            q(19.5, 10.0 - y),
            q(19.5, 10.0 + y),
            Sense::Reversed,
        ));
        outer.extend(lines(&[
            q(19.5, 10.0 + y),
            q(19.5, 20.0),
            q(0.0, 20.0),
            q(0.0, 0.0),
        ]));
        plate(outer, None)
    }

    /// A chamfer of 1 on the first arc of the plate's top.
    fn chamfer(body: &Brep) -> BlendAsk {
        let top = |e: &scx_brep::Edge<'_>| {
            (e.start().point().z - 5.0).abs() < 1e-9
                && (e.end().point().z - 5.0).abs() < 1e-9
                && matches!(
                    e.shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                )
        };
        BlendAsk {
            edges: vec![body.edges().find(top).unwrap().id()],
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
            section: Section::Chord,
        }
    }

    /// `f` in a call of its own with `stop`; what it gives and what was charged.
    fn call<T>(stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, u64) {
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let got = f(&mut cx);
        (got, scratch.charged())
    }

    /// The search for the rim on a part of over 900 edges, where it is found, which is known only once
    /// every edge is read, and where another part of it refuses it: stopped at every payment, and there
    /// are as many as the edges need.
    #[test]
    fn the_search_for_the_rim_stops_wherever_it_is_asked_to() {
        for (body, found) in [(bitten(None), true), (parted(), false)] {
            let ask = chamfer(&body);
            let look = |stop: &Stop| {
                call(stop, |cx| {
                    let mut m = Meter::new(cx, 0, false, None).unwrap();
                    let rim = rim(&body, &ask, &mut m, cx).map(|r| r.is_some());
                    (rim, m.used())
                })
            };
            let stop = Stop::new();
            let mut paid = 0;
            let n = steps(&stop, "pay", || {
                let ((rim, used), charged) = look(&stop);
                assert_eq!(rim.unwrap(), found);
                assert_eq!(used, charged);
                paid = used;
            });
            if found {
                // each edge and its two uses
                assert!(paid >= 3 * body.edges().len() as u64, "{paid}");
                assert!(n as u64 >= 3 * body.edges().len() as u64 / BLOCK, "{n}");
            }
            for k in 0..n {
                let stop = Stop::new();
                let step = fail_after(&stop, ("pay", k));
                let ((rim, _), _) = look(&stop);
                assert!(!step.waits());
                assert!(
                    matches!(rim, Err(InsertError::Stopped)),
                    "{found} {k} of {n}"
                );
            }
        }
    }

    /// The whole route on that part, where it builds and where a small hole in the blend's reach has it
    /// give nothing: stopped at every payment, the last among them after the last Boolean.
    #[test]
    fn the_route_stops_wherever_it_is_asked_to() {
        for (hole, builds) in [(None, true), (Some(Point2::new(20.0, 16.5)), false)] {
            let body = bitten(hole);
            let asks = [chamfer(&body)];
            let run = |stop: &Stop| {
                call(stop, |cx| {
                    blend_past_edge(&body, &asks, &BlendOptions::default(), 0, cx)
                })
            };
            let stop = Stop::new();
            let n = steps(&stop, "pay", || {
                let (made, charged) = run(&stop);
                let made = made.unwrap();
                assert_eq!(made.is_some(), builds);
                if let Some(made) = made {
                    assert_eq!(made.done.report.work, charged);
                }
            });
            for k in 0..n {
                let stop = Stop::new();
                let step = fail_after(&stop, ("pay", k));
                let (made, _) = run(&stop);
                assert!(!step.waits());
                assert!(made.is_err_and(|e| stops(e.kind())), "{builds} {k} of {n}");
            }
        }
    }

    /// The changes of a cut whose one face has thousands of new edges and vertices about it: as the unpaid
    /// mapping gives them, every entry paid for, and stopped at every payment.
    #[test]
    fn the_changes_are_paid_for_and_stop_on_all_three_tables() {
        const N: u32 = 3000;
        let ring = |e: Entity| Origin::Operand(Operand::from_raw(1), e);
        let mut given = Changes::default();
        let new = FaceId::from_raw(7);
        given.faces.created.push((
            new,
            Origins::new(vec![ring(Entity::Face(FaceId::from_raw(1)))]),
        ));
        for i in 0..N {
            let (e, v) = (EdgeId::from_raw(i), VertexId::from_raw(i));
            let from = vec![Origin::Edge(EdgeId::from_raw(N + i)), ring(e.into())];
            given.edges.created.push((e, Origins::new(from)));
            let from = vec![ring(v.into())];
            given.vertices.created.push((v, Origins::new(from)));
        }
        let mut want = given.clone();
        want.map_operand_origins(|_, _| Vec::new());
        let paid = |stop: &Stop| {
            call(stop, |cx| {
                let mut m = Meter::new(cx, 0, false, None).unwrap();
                own(given.clone(), &[], &mut Walk::default(), &mut m, cx)
            })
        };
        let stop = Stop::new();
        let n = steps(&stop, "pay", || {
            let (got, charged) = paid(&stop);
            assert_eq!(got.unwrap(), want);
            // each entry and each of its origins
            assert!(charged >= u64::from(5 * N), "{charged}");
        });
        for k in 0..n {
            let stop = Stop::new();
            let step = fail_after(&stop, ("pay", k));
            let (got, _) = paid(&stop);
            assert!(!step.waits());
            assert!(matches!(got, Err(InsertError::Stopped)), "{k} of {n}");
        }
    }

    /// What the last Boolean says is said of the blend's own entities: a feature left out, and what names a
    /// face of the Boolean's own, of the pick; the rest as it is.
    #[test]
    fn a_booleans_warnings_are_told_of_entities_the_caller_has() {
        let body = bitten(None);
        let edge = chamfer(&body).edges.first().copied().unwrap();
        let face = body.faces().next().unwrap().id();
        let none = Entity::Face(FaceId::from_raw(u32::MAX - 1));
        let pick = Entity::Edge(edge);
        let how = scx_brep::op::Removal::Opened;
        for (entity, kind, want) in [
            (none, WarningKind::FeatureRemoved { how }, Some(pick)),
            (
                Entity::Face(face),
                WarningKind::FeatureRemoved { how },
                Some(pick),
            ),
            (none, WarningKind::ShellReversed, Some(pick)),
            (none, WarningKind::AccuracyRaised, None),
            (
                Entity::Face(face),
                WarningKind::AccuracyRaised,
                Some(Entity::Face(face)),
            ),
        ] {
            let got = told(Warning { entity, kind }, &body, &body, edge);
            assert_eq!(got.map(|w| w.entity), want, "{entity:?} {kind:?}");
            assert!(got.is_none_or(|w| w.kind == kind));
        }
    }
}
