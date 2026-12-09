// Written for solidcorex. Apache-2.0.
//! The crease trim of a concave round all round a closed edge at the foot of a cylinder
//! boss, whose rail on the other face leaves it across sharp edges (pin #17016: the round at
//! the foot of a radius 6 boss standing on a six-section loft, `pt-45445d632c949c75`).
//!
//! **The pin's method** (`fillet_executive::session::trim_at_creases`, `trim_sheet_into`):
//! the round is traced whole round the edge on the supports continued past their faces
//! (the loft's face continued past the sharp edges its rail crosses), the sheet sectioned by
//! the body's faces (the creases), the pieces in the void kept (a concave round's sheet lies
//! in the void it fills: `adds = is_concave_edge`), the supports run on to them and the sheet
//! sewn in.
//!
//! **Here**, the same route written straight into the body's topology (no Boolean, the
//! 12-06 crease-W ruling): the round is the run's face as the insert builds a closed run's
//! ([`crate::geom::faces`] on the plan traced past both faces), its certified net whole round
//! the edge. The creases are its certified crossings (`scx_ssi::general::intersect`, the net
//! read as the round's sheet) with each face beside rail 0's support across an edge rail 0
//! crosses; each crease's ends lie on rail 0 and on that edge. Then, in one draft:
//! - each such edge is split at its crease's ends, and the crease takes the middle piece's
//!   place in the cut face's loop ([`notch`]);
//! - rail 0 is cut at the creases' ends and at the rib's vertex; its support loses the strip
//!   inside the rail (the edge's use and the middles) and splits into the loops its kept
//!   uses close with rail 0's pieces;
//! - rail 1 takes the edge's place on the cylinder, cut where it crosses the cylinder's seam,
//!   as the insert cuts a closed rail; the seam's piece below it goes, with the edge's vertex;
//! - the round's face is one loop: rail 0's pieces and the creases in turn, the rib, rail 1
//!   and the rib back.
//!
//! **Certified**: the net's bound, the rails on it, the creases by their certificates (each
//! edge records its distance from the intersection, each pcurve its residual, the round's
//! widened by the net's gap from the round). No sampled section.
//!
//! **Checked, not assumed**: the draft's finish checks the faces it touched; the result must
//! have the body's count of solids.
//!
//! **Taken** (decided from the plan before anything is built): one concave chain of one link,
//! a closed edge, a traced run with a certified net (no sampled trace), a circular round of
//! one radius, one support a cylinder and the other not, and every overflow a rail leaving
//! its face ([`Overflow::Leaves`]). Anything else is left to [`crate::crease`].

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin,
    UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{NetFit, Section};

use crate::crease::CreaseError;
use crate::crease_trim::Creased;
use crate::geom::{BlendFace, FaceEnd, FaceRail, Rib};
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, open_face};
use crate::{Bend, BlendAsk, InsertError, Overflow, Plan, RollWhy};

/// What [`ring`] reads of the plan before it builds anything: the chain's run and which of
/// its supports is the cylinder.
struct Taken {
    /// The run's faces, in its supports' order.
    faces: [FaceId; 2],
    ask: usize,
}

/// Whether the plan is this module's (module docs, "Taken"), read from the plan alone.
fn taken(body: &Brep, plan: &Plan, asks: &[BlendAsk]) -> Option<Taken> {
    let [one] = plan.chains() else {
        return None;
    };
    if one.bend() != Bend::Concave {
        return None;
    }
    let [link] = one.chain().links() else {
        return None;
    };
    let edge = body.edge(link.edge())?;
    let [a, b] = edge.ends();
    if a != b {
        return None;
    }
    let all = plan.overflows();
    if all.is_empty() || !all.iter().all(|o| matches!(o, Overflow::Leaves { .. })) {
        return None;
    }
    let ask = asks.get(one.ask())?;
    if ask.section != Section::Circle {
        return None;
    }
    let crate::size::Size::Radius(_) = ask.size else {
        return None;
    };
    let [run] = one.trace()?.runs() else {
        return None;
    };
    if run.sampled().is_some() || run.edge() != link.edge() {
        return None;
    }
    let walls: Vec<_> = run
        .blend()
        .supports()
        .iter()
        .enumerate()
        .filter_map(|(k, s)| match s.surface() {
            Surface::Cylinder(c) => Some((k, *c)),
            _ => None,
        })
        .collect();
    let [(k, cyl)] = walls.as_slice() else {
        return None;
    };
    // the other support a plane square to the cylinder's axis: the round is the section
    // turned about the axis, a torus, which the crease trim builds exact and trims at the
    // planar walls past the face's rims (row PF2225, [`crate::crease`]'s `fill_walls`)
    let axis = Vec3::from(cyl.frame().z());
    let flat = run
        .blend()
        .supports()
        .get(1 - *k)
        .is_some_and(|s| match s.surface() {
            Surface::Plane(p) => {
                Vec3::from(p.frame().z()).cross(axis).length() <= crate::fill_past_rim::SQUARE
            }
            _ => false,
        });
    if flat {
        return None;
    }
    Some(Taken {
        faces: run.faces(),
        ask: one.ask(),
    })
}

/// The round's face whole round the edge as a one-face sheet: rail 0 and rail 1 each closed
/// on its start, and the section at the edge's vertex as its seam (used twice). Its uses'
/// pcurves are the net's own (the rails' and ribs' `on_blend`).
fn round_sheet(
    face: &BlendFace,
    rib0: &Rib,
    rib1: &Rib,
    tol: f64,
    doc: scx_brep::Document,
) -> Option<(Brep, FaceId)> {
    let rails = &face.rails;
    let start = |r: &FaceRail| r.curve.point(r.over.min());
    let ends: Vec<Point3> = rails.iter().map(start).collect();
    for (r, p) in rails.iter().zip(&ends) {
        if (r.curve.point(r.over.max()) - *p).length() > tol {
            return None;
        }
    }
    let vertices = vec![*ends.first()?, *ends.get(1)?];
    let mut edges: Vec<RegionEdge> = Vec::with_capacity(3);
    for (j, r) in rails.iter().enumerate() {
        let bound = crate::insert::use_bound(r.bound).ok()?;
        edges.push(RegionEdge {
            curve: r.curve.clone(),
            over: r.over,
            ends: [j, j],
            accuracy: bound,
        });
    }
    let rs = rib0.curve.point(rib0.over.min());
    let rib_fw = (rs - *vertices.first()?).length() <= (rs - *vertices.get(1)?).length();
    edges.push(RegionEdge {
        curve: rib0.curve.clone(),
        over: rib0.over,
        ends: if rib_fw { [0, 1] } else { [1, 0] },
        accuracy: rib0.sampled.clone(),
    });
    let use_ = |edge: usize, forward: bool, pcurve: Option<Curve2>| RegionUse {
        edge,
        sense: if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        },
        pcurve,
        bound: None,
    };
    let [ra, rb] = rails;
    let round = RegionFace {
        surface: face.surface.clone(),
        uses: vec![
            use_(0, true, Some(ra.on_blend.clone())),
            use_(2, rib_fw, Some(rib1.on_blend.clone())),
            use_(1, false, Some(rb.on_blend.clone())),
            use_(2, !rib_fw, Some(rib0.on_blend.clone())),
        ],
    };
    open_face(&vertices, edges, round, doc).ok()
}

/// The round of a closed concave chain at a cylinder boss's foot, its rail leaving the other
/// face across sharp edges, written into the faces it crosses (module docs). `Ok(None)`
/// where the plan is not this module's, decided from the plan before anything is built.
///
/// # Errors
///
/// [`InsertError::Crease`] where a crease is not traced; [`InsertError::Unrolled`]
/// ([`RollWhy::Blocked`]) where the result has another count of solids,
/// ([`RollWhy::NotExact`]) where the net does not close on itself within its bound, a
/// crease is not one certified arc from rail 0 to the shared edge, or the draft does not
/// finish; the write's own refusals ([`write`]).
pub(crate) fn ring(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let Some(t) = taken(body, plan, asks) else {
        return Ok(None);
    };
    let doc = *cx.doc;
    let tol = doc.resolution().approx().mm();
    let overflow = plan.overflows().first().copied();
    let unrolled = |why: RollWhy| match overflow {
        Some(o) => InsertError::Unrolled {
            overflow: Box::new(o),
            why,
        },
        None => InsertError::Crease {
            chain: 0,
            cause: CreaseError::NoRound,
        },
    };
    // the round traced whole round the edge, both supports continued past their faces
    // from the start, as the pin's trace runs on them (`plan_continuing`)
    // perf: the chain is planned a second time, on the continued supports
    let past = crate::plan::plan_continuing(
        body,
        asks,
        t.faces,
        [None, None],
        doc.resolution().approx(),
        budget,
        cx.stop,
    )
    .map_err(InsertError::Plan)?;
    let run = match past.chains() {
        [one] => match one.trace().map(crate::trace::Trace::runs) {
            Some([run]) if run.sampled().is_none() => run,
            _ => return Err(unrolled(RollWhy::Chain)),
        },
        _ => return Err(unrolled(RollWhy::Chain)),
    };
    let blend = run.blend();
    // the round's face whole round the edge, as the insert builds a closed run's face: its
    // certified net, the rails with their pcurves on both supports, and the section at the
    // edge's vertex where it closes
    // perf: the certified net is most of the op: #17016's round costs 212.6e9 instructions:u
    // (about 10 s) against main's refusal at 19.7e9 and the pin's 1.13 s; the net alone about
    // 6 s (blend-roll14, SD row asked)
    let faces = crate::geom::faces(
        body,
        &past,
        0,
        doc.resolution().approx(),
        NetFit::Exact,
        budget,
        cx.stop,
    )
    .map_err(|e| match e {
        crate::geom::GeomError::Exhausted(x) => InsertError::Exhausted(x),
        crate::geom::GeomError::Stopped => InsertError::Stopped,
        _ => unrolled(RollWhy::NotExact),
    })?;
    let [face] = faces.as_slice() else {
        return Err(unrolled(RollWhy::Chain));
    };
    if face.sampled.is_some() {
        return Err(unrolled(RollWhy::NotExact));
    }
    let (
        FaceEnd::Join {
            vertex: v0,
            rib: rib0,
        },
        FaceEnd::Join {
            vertex: v1,
            rib: rib1,
        },
    ) = (&face.ends[0], &face.ends[1])
    else {
        return Err(unrolled(RollWhy::Section));
    };
    if v0 != v1 {
        return Err(unrolled(RollWhy::Section));
    }
    let edge = face.edge;
    let Some((sheet, round_id)) = round_sheet(face, rib0, rib1, tol, doc) else {
        return Err(unrolled(RollWhy::NotExact));
    };
    let mut creases = creases(body, &t, &sheet, round_id, face, budget, cx)?;
    onto_support(
        body,
        &face.rails[0],
        &mut creases,
        tol,
        &unrolled(RollWhy::CornerApart),
        budget,
        cx.stop,
    )?;
    let mut draft = body.edit();
    let notched = notch(&mut draft, &creases).map_err(|()| unrolled(RollWhy::NotExact))?;
    let round = write(
        &mut draft,
        face,
        [rib0, rib1],
        &creases,
        &notched,
        crate::insert::vertex_reach(tol, run.bound()),
        budget,
        cx.stop,
    )?;
    // each moved end's vertex covers the crease's end it was moved from (row PF2397)
    for (c, n) in creases.iter().zip(&notched) {
        for (moved, v) in c.moved.into_iter().zip(n.ends) {
            if moved {
                crate::insert::cover_ends(&mut draft, doc.resolution().zone().mm(), v);
            }
        }
    }
    let Ok((done, changes)) = draft.finish(&doc) else {
        return Err(unrolled(RollWhy::NotExact));
    };
    if crate::crease::solids(&done) != crate::crease::solids(body) {
        return Err(unrolled(RollWhy::Blocked { face: round }));
    }
    let made = vec![crate::MadeFace {
        face: round,
        edge,
        chain: 0,
        ask: t.ask,
        blend: crate::MadeBlend::Rolled(blend.clone()),
    }];
    Ok(Some((done, changes, made, Vec::new())))
}

/// Rail 0's pieces left on its support once the creases take its runs past the support's
/// sharp edges: each piece's edge, its ends and its span, in rail 0's order (the first from
/// the rib's vertex, the last back to it).
type Pieces = Vec<(EdgeId, [VertexId; 2], Extent1d)>;

/// Writes the round into `draft` once [`notch`] has put the creases into the cut faces
/// (module docs): rail 0 cut at the creases' ends and at the rib's vertex, its support split
/// along the pieces (the strip between its edge and the rail goes, the shared edges' middles
/// with it), rail 1 in place of the edge on the cylinder (the seam's piece below it goes, and
/// the edge's vertex), and the round's face, one loop: rail 0's pieces and the creases in
/// turn, the rib, rail 1 and the rib back. Its id.
///
/// # Errors
///
/// [`InsertError::Trim`] where the creases' ends do not cut rail 0 in turn, one crease's two
/// ends beside each other; [`InsertError::Loop`] where a face's loop does not close or turn;
/// [`InsertError::Side`] where the round's side does not show.
#[expect(
    clippy::too_many_arguments,
    reason = "the parts of one write, each read once"
)]
fn write(
    draft: &mut Draft,
    face: &BlendFace,
    ribs: [&Rib; 2],
    creases: &[Crease],
    notched: &[Notch],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceId, InsertError> {
    let edge = face.edge;
    let [r0, r1] = &face.rails;
    let [rib0, rib1] = ribs;
    let top = r0.face;
    let wall = r1.face;
    let v0 = match &face.ends[0] {
        FaceEnd::Join { vertex, .. } => *vertex,
        _ => return Err(InsertError::Side { edge }),
    };
    let trim = InsertError::Trim { edge, vertex: v0 };
    // rail 0's cuts: each crease's two ends, beside each other in rail 0's order
    let mut cuts: Vec<(f64, VertexId, usize)> = Vec::with_capacity(2 * creases.len());
    for (k, (c, n)) in creases.iter().zip(notched).enumerate() {
        for (t, v) in c.rail_t.into_iter().zip(n.ends) {
            cuts.push((t, v, k));
        }
    }
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let o0 = r0.over;
    let inside = cuts
        .first()
        .zip(cuts.last())
        .is_some_and(|(a, b)| a.0 > o0.min() && b.0 < o0.max());
    if !inside || cuts.chunks(2).any(|w| !matches!(w, [a, b] if a.2 == b.2)) {
        return Err(trim);
    }
    budget.charge(1)?;
    let rib_at = draft.add_vertex(scx_brep::VertexRecord::new(r0.curve.point(o0.min())))?;
    let mut knots = vec![(o0.min(), rib_at)];
    knots.extend(cuts.iter().map(|c| (c.0, c.1)));
    knots.push((o0.max(), rib_at));
    let rail_bound = |r: &FaceRail| {
        crate::insert::use_bound(r.bound).map_err(|_| InsertError::Unbounded { edge, face: r.face })
    };
    let bound0 = rail_bound(r0)?;
    // the kept pieces: every other span, from the rib's vertex
    let mut pieces: Pieces = Vec::with_capacity(creases.len() + 1);
    for w in knots.windows(2).step_by(2) {
        let &[(a, va), (b, vb)] = w else { continue };
        let over = Extent1d::new(a, b).ok_or_else(|| trim.clone())?;
        let id = draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: r0.curve.clone(),
                interval: over,
            },
            [va, vb],
        ))?;
        draft.derive(id, Origin::Edge(edge))?;
        pieces.push((id, [va, vb], over));
    }
    split_top(draft, top, edge, notched, &pieces, r0, bound0.as_ref())?;
    let bound1 = rail_bound(r1)?;
    let (rail1, at1) = ring_wall(
        draft,
        wall,
        edge,
        v0,
        r1,
        bound1.as_ref(),
        reach,
        budget,
        stop,
    )?;
    // the rib, from rail 0's vertex to rail 1's
    let rs = rib0.curve.point(rib0.over.min());
    let p0 = r0.curve.point(o0.min());
    let p1 = r1.curve.point(r1.over.min());
    let rib_fw = (rs - p0).length() <= (rs - p1).length();
    let mut g = EdgeGeom::new(
        EdgeShape::Curve {
            curve: rib0.curve.clone(),
            interval: rib0.over,
        },
        if rib_fw { [rib_at, at1] } else { [at1, rib_at] },
    );
    g.accuracy.clone_from(&rib0.sampled);
    let rib = draft.add_edge(g)?;
    draft.derive(rib, Origin::Vertex(v0))?;
    // the round's loop: rail 0's pieces and the creases in turn, the rib, rail 1, the rib back
    let pc = |curve: &Curve2, interval: Extent1d| UseGeom::Pcurve {
        curve: curve.clone(),
        interval,
    };
    let mut uses: Vec<EdgeUse> = Vec::with_capacity(2 * creases.len() + 4);
    let mut at = rib_at;
    for (k, (id, ends, over)) in pieces.iter().enumerate() {
        if ends[0] != at {
            return Err(InsertError::Loop { face: top });
        }
        uses.push(EdgeUse::new(*id, Sense::Forward, pc(&r0.on_blend, *over)));
        at = ends[1];
        if k + 1 == pieces.len() {
            break;
        }
        let (c, n) = creases
            .iter()
            .zip(notched)
            .find(|(_, n)| n.ends.contains(&at))
            .ok_or(InsertError::Loop { face: top })?;
        let d = c.branch.curve.domain();
        let over = Extent1d::new(d.min(), d.max()).ok_or_else(|| trim.clone())?;
        let (sense, next) = if n.ends[0] == at {
            (Sense::Forward, n.ends[1])
        } else {
            (Sense::Reversed, n.ends[0])
        };
        let mut u = EdgeUse::new(n.crease, sense, pc(&c.branch.pcurves[0], over));
        u.bound.clone_from(&c.on_round);
        uses.push(u);
        at = next;
    }
    if at != rib_at {
        return Err(InsertError::Loop { face: top });
    }
    let over = rib0.over;
    let (to1, to0) = if rib_fw {
        (Sense::Forward, Sense::Reversed)
    } else {
        (Sense::Reversed, Sense::Forward)
    };
    uses.push(EdgeUse::new(rib, to1, pc(&rib1.on_blend, over)));
    for (id, span) in rail1.iter().rev() {
        uses.push(EdgeUse::new(*id, Sense::Reversed, pc(&r1.on_blend, *span)));
    }
    uses.push(EdgeUse::new(rib, to0, pc(&rib0.on_blend, over)));
    let surface = &face.surface;
    if !crate::insert::fit_loop(&mut uses, 0, &surface.domain()) {
        return Err(InsertError::Loop { face: top });
    }
    crate::insert::turn_outer(&mut uses, surface, top)?;
    // the sides: rail 0's support's, where the normals agree at a piece's middle
    let (_, _, mid) = pieces.first().ok_or(InsertError::Side { edge })?;
    let t = mid.mid();
    let support = draft.face(top).ok_or(InsertError::Side { edge })?.record();
    let here = surface.normal(r0.on_blend.point(t), ABOVE);
    let there = support.surface.normal(r0.on_support.point(t), ABOVE);
    let (Some(here), Some(there)) = (here, there) else {
        return Err(InsertError::Side { edge });
    };
    let [front, back] = support.sides;
    let sides = if Vec3::from(here).dot(Vec3::from(there)) >= 0.0 {
        [front, back]
    } else {
        [back, front]
    };
    let id = draft.add_face(FaceRecord::new(
        surface.clone(),
        sides,
        vec![LoopRecord::new(uses)],
    ))?;
    draft.derive(id, Origin::Edge(edge))?;
    Ok(id)
}

/// The surfaces' normals read from above in both directions.
const ABOVE: [scx_nurbs::Approach; 2] = [scx_nurbs::Approach::Above, scx_nurbs::Approach::Above];

/// Splits rail 0's support `top` along the rail's kept `pieces`: its loops lose the edge's
/// use (the strip inside the rail goes) and the shared edges' middles, and the uses left
/// are chained with the pieces into loops, the first kept by `top` and each other a new face
/// on its surface. The middles and the edge itself are removed once no face uses them.
fn split_top(
    draft: &mut Draft,
    top: FaceId,
    edge: EdgeId,
    notched: &[Notch],
    pieces: &Pieces,
    r0: &FaceRail,
    bound: Option<&Arc<Recorded>>,
) -> Result<(), InsertError> {
    let lost = InsertError::Loop { face: top };
    let rec = draft
        .face(top)
        .ok_or_else(|| lost.clone())?
        .record()
        .clone();
    let gone = |e: EdgeId| e == edge || notched.iter().any(|n| n.middle == e);
    let mut pool: Vec<EdgeUse> = rec
        .loops
        .iter()
        .flat_map(|l| l.uses.iter().filter(|u| !gone(u.edge)).cloned())
        .collect();
    let ends_of = |d: &Draft, u: &EdgeUse| {
        d.edge(u.edge).map(|x| {
            let [a, b] = x.ends();
            if u.sense == Sense::Forward {
                [a, b]
            } else {
                [b, a]
            }
        })
    };
    let mut free: Vec<&(EdgeId, [VertexId; 2], Extent1d)> = pieces.iter().collect();
    let mut loops: Vec<Vec<EdgeUse>> = Vec::new();
    while !pool.is_empty() {
        let first = pool.remove(0);
        let [start, mut at] = ends_of(draft, &first).ok_or_else(|| lost.clone())?;
        let mut lp = vec![first];
        while at != start {
            if let Some(k) = pool
                .iter()
                .position(|u| ends_of(draft, u).is_some_and(|e| e[0] == at))
            {
                let u = pool.remove(k);
                at = ends_of(draft, &u).ok_or_else(|| lost.clone())?[1];
                lp.push(u);
                continue;
            }
            let k = free
                .iter()
                .position(|p| p.1.contains(&at))
                .ok_or_else(|| lost.clone())?;
            let (id, ends, over) = *free.remove(k);
            let (sense, next) = if ends[0] == at {
                (Sense::Forward, ends[1])
            } else {
                (Sense::Reversed, ends[0])
            };
            let mut u = EdgeUse::new(
                id,
                sense,
                UseGeom::Pcurve {
                    curve: r0.on_support.clone(),
                    interval: over,
                },
            );
            u.bound = bound.cloned();
            lp.push(u);
            at = next;
        }
        loops.push(lp);
    }
    if !free.is_empty() {
        return Err(lost);
    }
    let mut loops = loops.into_iter();
    let kept = loops.next().ok_or_else(|| lost.clone())?;
    draft
        .edit_face(top, |r| r.loops = vec![LoopRecord::new(kept)])
        .ok_or_else(|| lost.clone())?;
    for lp in loops {
        let mut r = rec.clone();
        r.loops = vec![LoopRecord::new(lp)];
        let id = draft.add_face(r)?;
        draft.derive(id, Origin::Face(top))?;
    }
    for n in notched {
        draft.remove_edge(n.middle).ok_or_else(|| lost.clone())?;
    }
    Ok(())
}

/// Rail 1's edges on the cylinder, in its order, and the vertex at its start (the rib's).
type Ring = (Vec<(EdgeId, Extent1d)>, VertexId);

/// Puts the closed rail 1 in place of the edge on the cylinder `wall`, as the insert writes a
/// closed rail ([`crate::insert`]): the rail is cut where it crosses the cylinder's seam
/// (the seam's root of the rail's signed offset, [`crate::insert::crossing`]) and at its
/// start, the rib's end; the seam is split at the crossing and its piece below goes, with
/// the edge's vertex `v0` and the edge itself.
///
/// # Errors
///
/// [`InsertError::AtSeam`] where the rail does not cross the seam inside its span;
/// [`InsertError::Loop`] where the cylinder's loop is not as read.
#[expect(
    clippy::too_many_arguments,
    reason = "the parts of one write, each read once"
)]
fn ring_wall(
    draft: &mut Draft,
    wall: FaceId,
    edge: EdgeId,
    v0: VertexId,
    r1: &FaceRail,
    bound: Option<&Arc<Recorded>>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Ring, InsertError> {
    let lost = InsertError::Loop { face: wall };
    let rec = draft
        .face(wall)
        .ok_or_else(|| lost.clone())?
        .record()
        .clone();
    let all: Vec<EdgeId> = rec
        .loops
        .iter()
        .flat_map(|l| l.uses.iter().map(|u| u.edge))
        .collect();
    let seam = all
        .iter()
        .copied()
        .find(|e| *e != edge && all.iter().filter(|x| *x == e).count() == 2)
        .ok_or_else(|| lost.clone())?;
    let Some(EdgeShape::Curve { curve, interval }) =
        draft.edge(seam).map(|x| x.geometry().shape.clone())
    else {
        return Err(lost);
    };
    let over = r1.over;
    budget.charge(1)?;
    let at_seam = InsertError::AtSeam { seam, face: wall };
    let (t, _) = crate::insert::crossing(
        &curve,
        &interval,
        r1,
        &rec.surface,
        reach,
        None,
        budget,
        stop,
    )?
    .filter(|(t, _)| over.min() < *t && *t < over.max())
    .ok_or_else(|| at_seam.clone())?;
    // the crossing proved as the insert proves a closed rail's cuts: the one place the rail
    // and the seam meet within the reach; otherwise its vertex owes the proof, as there
    let places = r1
        .curve
        .proved_places(over, &curve, interval, reach, stop)?;
    let proved = matches!(places.as_deref(), Some([p]) if p.at[0].contains_value(t, 0.0));
    let scx_curve::Inversion::Inside(on) = curve
        .invert_within(r1.curve.point(t), Some(&interval), budget, stop)
        .map_err(|_| at_seam.clone())?
    else {
        return Err(at_seam);
    };
    let starts_low = draft.edge(seam).is_some_and(|x| x.ends()[0] == v0);
    let (cut, upper) = draft.split_edge(seam, on.at).map_err(|_| lost.clone())?;
    if !proved {
        crate::insert::owe_vertex(
            draft,
            cut,
            (r1.curve.point(t) - curve.point(on.at)).length(),
            scx_num::cert::Owed::RailEnd,
        );
    }
    let lower = if starts_low { seam } else { upper };
    let start = draft.add_vertex(scx_brep::VertexRecord::new(r1.curve.point(over.min())))?;
    let mut pieces = Vec::with_capacity(2);
    let mut news = Vec::with_capacity(2);
    for (a, b, ends) in [(over.min(), t, [start, cut]), (t, over.max(), [cut, start])] {
        let span = Extent1d::new(a, b).ok_or_else(|| at_seam.clone())?;
        let id = draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: r1.curve.clone(),
                interval: span,
            },
            ends,
        ))?;
        draft.derive(id, Origin::Edge(edge))?;
        let mut u = EdgeUse::new(
            id,
            Sense::Forward,
            UseGeom::Pcurve {
                curve: r1.on_support.clone(),
                interval: span,
            },
        );
        u.bound = bound.cloned();
        news.push(u);
        pieces.push((id, span));
    }
    let surface = rec.surface.clone();
    let ids: Vec<EdgeId> = pieces.iter().map(|p| p.0).collect();
    let mut fitted = true;
    let n = draft.edit_face(wall, |r| {
        let mut n = 0;
        for l in &mut r.loops {
            l.uses.retain(|u| u.edge != lower);
            if let Some(k) = l.uses.iter().position(|u| u.edge == edge) {
                let sense = l.uses.get(k).map_or(Sense::Forward, |u| u.sense);
                // the edge's use ran from its vertex on the seam: the rail from the cut
                let mut put: Vec<EdgeUse> = news
                    .iter()
                    .rev()
                    .cloned()
                    .map(|mut x| {
                        x.sense = sense;
                        x
                    })
                    .collect();
                if sense == Sense::Reversed {
                    put.reverse();
                }
                l.uses.splice(k..=k, put);
                n += 1;
            }
            if let Some(k) = l.uses.iter().position(|u| !ids.contains(&u.edge)) {
                fitted &= crate::insert::fit_loop(&mut l.uses, k, &surface.domain());
            }
        }
        n
    });
    if n != Some(1) || !fitted {
        return Err(lost);
    }
    draft.remove_edge(lower).ok_or_else(|| lost.clone())?;
    draft.remove_edge(edge).ok_or_else(|| lost.clone())?;
    draft.remove_vertex(v0).ok_or(lost)?;
    Ok((pieces, start))
}

/// Moves each crease end that lies past rail 0's support face (row `PF2397`) to rail 0's
/// crossing of that face's boundary, so every use of the rail's pieces stays inside its
/// face's domain.
///
/// Where the support's continuation and the face across nearly coincide, the round's rail
/// meets the face across (the crease's end, certified on that face) a little past the
/// support's boundary, and crosses the boundary a little further on. The end moves along
/// the rail, away from the crease's other end, to the first parameter the rail's pcurve on
/// the support holds inside the domain (found by halving between a parameter past it and
/// one inside it); the edge's parameter is that point's on the shared edge. The vertex
/// there later covers the certified gap to the crease's own end
/// ([`crate::insert::cover_ends`]).
///
/// Both points lie on the two surfaces: the crease's end on the face across by the branch's
/// certificate and on the support's continuation by the rail's bound; the crossing on the
/// support by the rail's bound and on the face across by lying on the shared edge within
/// its reach.
///
/// # Errors
///
/// `apart` where no crossing is found within [`MOVE_LIMIT`] of the end, the crossing passes
/// the crease's other end, or it is off the shared edge by more than the edge's reach; the
/// budget's refusal.
fn onto_support(
    body: &Brep,
    rail: &FaceRail,
    creases: &mut [Crease],
    tol: f64,
    apart: &InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    use scx_num::domain::ParamDomain;
    let refuse = || apart.clone();
    let support = body.face(rail.face).ok_or_else(refuse)?;
    let dom = support.surface().domain();
    let outside = |d: &ParamDomain, x: f64| match *d {
        ParamDomain::Bounded(e) => (e.min() - x).max(x - e.max()).max(0.0),
        ParamDomain::AtLeast { from, .. } => (from - x).max(0.0),
        ParamDomain::AtMost { to, .. } => (x - to).max(0.0),
        _ if x.is_nan() => f64::INFINITY,
        _ => 0.0,
    };
    let past = |t: f64| {
        let uv = rail.on_support.point(t);
        outside(&dom.u, uv.x).max(outside(&dom.v, uv.y)) > 0.0
    };
    for c in creases.iter_mut() {
        for k in 0..2 {
            let Some((&rt, &other)) = c.rail_t.get(k).zip(c.rail_t.get(1 - k)) else {
                continue;
            };
            if !past(rt) {
                continue;
            }
            let dir = if rt >= other { 1.0 } else { -1.0 };
            // a parameter inside: the step doubled from the end's own spacing
            let mut step = f64::EPSILON * rt.abs().max(1.0);
            let inside = loop {
                budget.charge(1)?;
                if step > MOVE_LIMIT {
                    return Err(refuse());
                }
                let t = rt + dir * step;
                if !past(t) {
                    break t;
                }
                step *= 2.0;
            };
            // halved to the first parameter inside, its last step a float's spacing
            let [mut a, mut b] = [rt, inside];
            loop {
                let m = 0.5 * (a + b);
                if m == a || m == b {
                    break;
                }
                budget.charge(1)?;
                if past(m) { a = m } else { b = m }
            }
            if !(rail.over.min()..=rail.over.max()).contains(&b) || (b - other) * dir <= 0.0 {
                return Err(refuse());
            }
            let ev = body.edge(c.edge).ok_or_else(refuse)?;
            let EdgeShape::Curve { curve, interval } = ev.shape() else {
                return Err(refuse());
            };
            let p = rail.curve.point(b);
            let Ok(scx_curve::Inversion::Inside(on_edge)) =
                curve.invert_within(p, Some(interval), budget, stop)
            else {
                return Err(refuse());
            };
            let reach = ev.accuracy().map_or(tol, |r| r.acc.length().mm().max(tol));
            let off = scx_surface::vertex_curve_gap(p, curve, on_edge.at).map_err(|_| refuse())?;
            if off.upper() > reach {
                return Err(refuse());
            }
            if let (Some(r), Some(e), Some(m)) =
                (c.rail_t.get_mut(k), c.edge_t.get_mut(k), c.moved.get_mut(k))
            {
                *r = b;
                *e = on_edge.at;
                *m = true;
            }
        }
    }
    Ok(())
}

/// How far along rail 0 [`onto_support`] looks for the support's boundary: a search limit,
/// not a tolerance (the points it finds are checked against the records).
const MOVE_LIMIT: f64 = 1.0e-3;

/// A cut face notched by its crease: the crease's edge, its ends (in the branch's order)
/// and the shared edge's middle piece, now used by rail 0's support alone.
struct Notch {
    crease: EdgeId,
    ends: [VertexId; 2],
    middle: EdgeId,
}

/// Splits each crease's shared edge at its two ends and puts the crease in place of the
/// middle piece in the cut face's loop (the use on rail 0's support is left to the support's
/// own split).
fn notch(draft: &mut Draft, creases: &[Crease]) -> Result<Vec<Notch>, ()> {
    let mut out = Vec::with_capacity(creases.len());
    for c in creases {
        let [lo, hi] = if c.edge_t[0] <= c.edge_t[1] {
            [(c.edge_t[0], 0), (c.edge_t[1], 1)]
        } else {
            [(c.edge_t[1], 1), (c.edge_t[0], 0)]
        };
        let (v_lo, middle) = draft.split_edge(c.edge, lo.0).map_err(|_| ())?;
        let (v_hi, _) = draft.split_edge(middle, hi.0).map_err(|_| ())?;
        // the branch's own ends, in its order
        let mut by_end = [v_lo; 2];
        if let Some(x) = by_end.get_mut(hi.1) {
            *x = v_hi;
        }
        let d = c.branch.curve.domain();
        let over = Extent1d::new(d.min(), d.max()).ok_or(())?;
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::clone(&c.branch.curve)),
                interval: over,
            },
            by_end,
        );
        g.accuracy.clone_from(&c.accuracy);
        let crease = draft.add_edge(g).map_err(|_| ())?;
        let pc = c.branch.pcurves[1].clone();
        let n = draft.edit_face(c.face, |rec| {
            let mut n = 0;
            for l in &mut rec.loops {
                for u in &mut l.uses {
                    if u.edge == middle {
                        // the crease runs as the middle did where it starts at the middle's
                        // start, against it otherwise
                        let sense = if lo.1 == 0 {
                            u.sense
                        } else {
                            u.sense.reversed()
                        };
                        *u = EdgeUse::new(
                            crease,
                            sense,
                            UseGeom::Pcurve {
                                curve: pc.clone(),
                                interval: over,
                            },
                        );
                        u.bound.clone_from(&c.on_face);
                        n += 1;
                    }
                }
            }
            n
        });
        if n != Some(1) {
            return Err(());
        }
        out.push(Notch {
            crease,
            ends: by_end,
            middle,
        });
    }
    Ok(out)
}

/// One crease: where the round's sheet meets a face of the body across a sharp edge its rail
/// 0 crosses (the branch certified by `scx_ssi::general::intersect`, the sheet first), and
/// where each of its two ends lies: rail 0's parameter, and the parameter on the cut face's
/// edge shared with rail 0's support.
struct Crease {
    face: FaceId,
    branch: scx_ssi::general::Branch,
    edge: EdgeId,
    rail_t: [f64; 2],
    edge_t: [f64; 2],
    /// Each end moved from the branch's own end to rail 0's crossing of its support's
    /// boundary ([`onto_support`]): its vertex covers the gap between them.
    moved: [bool; 2],
    /// The crease's edge's record: the branch's certified distance from the intersection.
    accuracy: Option<Arc<Recorded>>,
    /// The record of its pcurve on the round (its certified residual on the net, plus the
    /// net's gap from the round) and on the cut face; `None` within the tolerance.
    on_round: Option<Arc<Recorded>>,
    on_face: Option<Arc<Recorded>>,
}

/// The creases of the round's sheet on the faces beside rail 0's support (module docs),
/// certified. Each face whose box meets the sheet's and that shares an edge with rail 0's
/// support is cut; a face the sheet meets in no branch is not.
///
/// # Errors
///
/// [`InsertError::Unrolled`] ([`RollWhy::NotExact`]) where a pair is refused or a crease is
/// not one arc with both ends on rail 0 and on the shared edge.
fn creases(
    body: &Brep,
    t: &Taken,
    sheet: &Brep,
    round_id: FaceId,
    face: &BlendFace,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<Crease>, InsertError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let not_exact = || InsertError::Crease {
        chain: 0,
        cause: CreaseError::NoRound,
    };
    let sf = sheet.face(round_id).ok_or_else(not_exact)?;
    let rbox = sf.uv_box().ok_or_else(not_exact)?;
    let sbox = sheet.bounding_box().ok_or_else(not_exact)?;
    // The sheet is procedural (the rolling ball's); the march takes it as the net read within
    // the zone, its gap carried as the operand's accuracy.
    let (net, gap) = scx_surface::read_as(sf.surface(), &rbox, res.zone().mm());
    let [top, _] = t.faces;
    let rail = &face.rails[0];
    let edges_of = |f: FaceId| -> Vec<EdgeId> {
        body.face(f).map_or_else(Vec::new, |fv| {
            fv.loops()
                .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
                .collect()
        })
    };
    let top_edges = edges_of(top);
    let shared =
        |f: FaceId| -> Option<EdgeId> { edges_of(f).into_iter().find(|e| top_edges.contains(e)) };
    let mut out = Vec::new();
    for f in body.faces() {
        if t.faces.contains(&f.id()) {
            continue;
        }
        let Some(b) = f.bounding_box() else { continue };
        if b.intersect(sbox).is_none() {
            continue;
        }
        let Some(edge) = shared(f.id()) else { continue };
        let fbox = f.uv_box().ok_or_else(not_exact)?;
        let floor = scx_num::units::Accuracy::new(res.zone()).ok_or_else(not_exact)?;
        let acc = [
            scx_num::units::Accuracy::new(scx_num::units::Length::from_mm(gap)).unwrap_or(floor),
            f.accuracy().unwrap_or(floor),
        ];
        let traced = scx_ssi::general::intersect(
            &net,
            &rbox,
            f.surface(),
            &fbox,
            acc,
            res,
            res.approx(),
            budget,
            cx.stop,
        )
        .map_err(|_| not_exact())?;
        let [branch] = traced.branches.as_slice() else {
            if traced.branches.is_empty() {
                continue;
            }
            return Err(not_exact());
        };
        let ev = body.edge(edge).ok_or_else(not_exact)?;
        let EdgeShape::Curve { curve, interval } = ev.shape() else {
            return Err(not_exact());
        };
        let d = branch.curve.domain();
        let mut rail_t = [0.0; 2];
        let mut edge_t = [0.0; 2];
        for ((at, rt), et) in [d.min(), d.max()]
            .into_iter()
            .zip(rail_t.iter_mut())
            .zip(edge_t.iter_mut())
        {
            let [x, y, z] = branch
                .curve
                .point(at, scx_nurbs::Approach::Above)
                .map_err(|_| not_exact())?;
            let q = Point3::new(x, y, z);
            let on_rail = rail
                .curve
                .invert_within(q, Some(&rail.over), budget, cx.stop)
                .map_err(|_| not_exact())?;
            let on_edge = curve
                .invert_within(q, Some(interval), budget, cx.stop)
                .map_err(|_| not_exact())?;
            let (scx_curve::Inversion::Inside(r), scx_curve::Inversion::Inside(e)) =
                (on_rail, on_edge)
            else {
                return Err(not_exact());
            };
            *rt = r.at;
            *et = e.at;
        }
        // the records, as the Boolean's imprint keeps a traced branch's (its certificate's
        // distance on the edge, each residual on its use), the round's widened by the gap
        // between the net it was traced on and the round
        let cert = &branch.certificate;
        let stated = cert.curve.cert(Reads::NONE);
        let accuracy = scx_num::units::Accuracy::new(stated.bound).map(|acc| {
            Arc::new(Recorded {
                acc,
                basis: Basis::Certified(stated),
            })
        });
        let tol = res.approx().mm();
        let residual = |k: usize, widen: f64| {
            let w = match cert.on_surface.get(k) {
                Some(scx_ssi::general::OnSurface::Within(w)) => w.mm(),
                _ => 0.0,
            } + widen;
            if w <= tol {
                Ok(None)
            } else {
                crate::insert::certified(w * (1.0 + f64::EPSILON)).map(Some)
            }
        };
        let (Ok(on_round), Ok(on_face)) = (residual(0, gap), residual(1, 0.0)) else {
            return Err(not_exact());
        };
        out.push(Crease {
            face: f.id(),
            branch: branch.clone(),
            edge,
            rail_t,
            edge_t,
            moved: [false; 2],
            accuracy,
            on_round,
            on_face,
        });
    }
    Ok(out)
}
