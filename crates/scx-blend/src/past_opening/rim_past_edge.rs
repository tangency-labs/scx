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
//! ([`ring`]) is cut from the part. The same holds for a post cut off by the face.
//!
//! **Decided from the geometry** ([`rim`]), after the blend at the edge's own ends was refused:
//! - one ask of one size, on edges that all lie between one plane and one cylinder (whose seam may
//!   part them), and make one open run;
//! - no edge of that plane and cylinder goes on from the run: it would be left half blended;
//! - at the run's ends the part falls away, across convex edges alone. Beside a wall that stands on
//!   the flat face the carried-on blend would cut under the wall.
//!
//! **What is cut** is one piece, and only the faces of the rim and those at the run's ends bound it.
//! A pocket or another hole nearby that the ring runs into is none of those, and the refusal stays. On the
//! part only the blend's faces are left of the ring: where the hole ends higher than the ring does, the ring
//! would go on into the material under its floor and leave its own wall there.
//! Nothing here is sampled that the blend of a closed rim does not sample.

use std::collections::BTreeSet;

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{Brep, EdgeId, Entity, FaceId, FaceSide, Operand, Origin, VertexId};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::{Cylinder, Surface};

use super::{Meter, Step};
use crate::carry_on::{own, stops};
use crate::fill_past_rim::frame_square_to;
use crate::insert::{Blended, InsertError, MadeFace, OverOpeningWhy};
use crate::plan::{Character, Earlier, character};
use crate::{Bend, BlendAsk, BlendOptions, Chamfer, Size};

/// The least cosine between the cylinder's axis and the plane's normal: flatter, the rim runs on far
/// past the part.
const STEEP: f64 = 0.05;

/// The largest sine between two axes read as one.
const ONE_AXIS: f64 = 1e-9;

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
    let Some((done, made)) = done? else {
        drop(cx.scratch.take_owed(mark));
        return Ok(None);
    };
    let mut out = done.body;
    let warnings = settle(&mut out, cx.scratch, mark);
    let report = Report::new(warnings, Vec::new(), Vec::new(), m.used());
    let changes = own(done.changes, &made);
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        made,
        Vec::new(),
    )))
}

/// The two faces of `e`, the flat one first; `None` for any other edge.
fn sides(body: &Brep, e: EdgeId) -> Option<(FaceId, FaceId, Cylinder)> {
    let fins: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    let &[a, b] = fins.as_slice() else {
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

/// The rim the picks of `ask` are an open part of (module docs), `None` where they are not.
fn rim(body: &Brep, ask: &BlendAsk, m: &mut Meter, cx: &mut Cx<'_>) -> Step<Rim> {
    let zone = body.resolution().zone().mm();
    let size = ask.size.scale().mm();
    let picks: BTreeSet<EdgeId> = ask.edges.iter().copied().collect();
    m.charge(1 + ask.edges.len() as u64, cx)?;
    let Some((plane, _, wall)) = ask.edges.first().and_then(|&e| sides(body, e)) else {
        return Ok(None);
    };
    // the picked edges at each vertex
    let mut at: std::collections::BTreeMap<VertexId, usize> = std::collections::BTreeMap::new();
    let mut walls = BTreeSet::new();
    for &e in &picks {
        let (Some(edge), Some((p, w, c))) = (body.edge(e), sides(body, e)) else {
            return Ok(None);
        };
        if p != plane || !same(&wall, &c, zone) {
            return Ok(None);
        }
        walls.insert(w);
        for v in [edge.start().id(), edge.end().id()] {
            *at.entry(v).or_default() += 1;
        }
    }
    // one open run: one more vertex than edges, two of them at one edge alone
    let ends: Vec<VertexId> = at
        .iter()
        .filter(|(_, n)| **n == 1)
        .map(|(v, _)| *v)
        .collect();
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
        for edge in vertex.edges().filter(|e| !picks.contains(&e.id())) {
            m.charge(1, cx)?;
            let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            // the wall's own seam
            if faces.iter().all(|&f| on_wall(f)) {
                continue;
            }
            if !end || (faces.contains(&plane) && faces.iter().any(|&f| on_wall(f))) {
                return Ok(None);
            }
            let bend = m.run(
                cx,
                |cx| {
                    let mut budget = cx.budget();
                    let bend = character(body, edge.id(), size, &mut budget, cx.stop);
                    cx.scratch.note_charged(budget.used());
                    bend
                },
                |_| 0,
            )?;
            if bend.map_err(InsertError::Plan)? != Character::Sharp(Bend::Convex) {
                return Ok(None);
            }
            beside.extend(faces);
        }
    }
    let Some(up) = crate::runout::outward(body, plane) else {
        return Ok(None);
    };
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
        Err(e) if stops(e.kind()) || e.kind() == scx_num::error::ErrorKind::Defect => {
            return Err(e);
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
    let solids = |b: &Brep| b.regions().filter(|r| r.is_solid()).count();
    if solids(&taken.body) != 1 {
        return Ok(None);
    }
    let known = |f: FaceId| f == rim.plane || rim.walls.contains(&f) || rim.beside.contains(&f);
    let of_ring = Operand::from_raw(1);
    for f in taken.body.faces().map(scx_brep::Face::id) {
        m.charge(1, cx)?;
        let told = match taken.changes.faces.origins(f) {
            None => known(f),
            Some(from) => from.iter().all(|o| match *o {
                Origin::Face(g) => known(g),
                Origin::Operand(k, _) => k == of_ring,
                _ => false,
            }),
        };
        if !told {
            return Ok(None);
        }
    }
    let Some(done) = m.op(body, &ring.body, BooleanOp::Subtract, cx)? else {
        return Ok(None);
    };
    if solids(&done.body) != solids(body) || ask.edges.iter().any(|&e| done.body.edge(e).is_some())
    {
        return Ok(None);
    }
    // the blend's faces, through the ring onto the part
    let from = |changes: &scx_brep::Changes, old: FaceId| -> Vec<FaceId> {
        let of = Origin::Operand(of_ring, Entity::Face(old));
        let made = changes.faces.created.iter();
        made.filter(|(_, from)| from.contains(of))
            .map(|(f, _)| *f)
            .collect()
    };
    let on_ring: Vec<Vec<FaceId>> = (blended.made.iter())
        .map(|b| from(&ring.changes, b.face))
        .collect();
    for (_, origins) in &done.changes.faces.created {
        m.charge(1, cx)?;
        let left = origins.iter().any(|o| match *o {
            Origin::Operand(k, Entity::Face(f)) => {
                k == of_ring && !on_ring.iter().flatten().any(|&b| b == f)
            }
            _ => false,
        });
        if left {
            return Ok(None);
        }
    }
    let mut made = Vec::new();
    for (b, on_ring) in blended.made.iter().zip(on_ring) {
        for on_ring in on_ring {
            for face in from(&done.changes, on_ring) {
                made.push(MadeFace {
                    face,
                    edge,
                    chain: 0,
                    ask: 0,
                    blend: b.blend.clone(),
                });
            }
        }
    }
    if made.is_empty() {
        return Ok(None);
    }
    Ok(Some((done, made)))
}
