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
//! crosses; each crease's ends lie on rail 0 and on that edge. A planar face is cut on past
//! its own box, over all the sheet covers: the crease beside a rod's end disc runs outside
//! the disc's rim, and the disc grows by the round's section (row PF6104). A crease across the
//! round's seam (the section at the edge's vertex, where the net starts and ends) is traced in
//! two pieces, each from rail 0 to the net's end, meeting on the rib ([`Seam`]). Where both
//! rails run past a planar face (a rod's end disc below the lean where the boss's rail reaches
//! its plane, row PF6104 topology ii), the crease is two arcs, each from rail 0 on to rail 1,
//! and the round's part past them goes whole with the net's seam and the rib ([`Far`]): the
//! plane cuts rail 1's support along its conic between the arcs' ends, which closes the cut
//! face's loop and takes the place of rail 1's part past the plane, crossing the support's
//! seam ([`far_cut`], [`far_wall`]). Then, in one draft:
//! - each such edge is split at its crease's ends, and the crease takes the middle piece's
//!   place in the cut face's loop ([`notch`]);
//! - rail 0 is cut at the creases' ends and at the rib's vertex; its support loses the strip
//!   inside the rail (the edge's use and the middles) and splits into the loops its kept
//!   uses close with rail 0's pieces, each kept use running on to the next of its loop;
//! - rail 1 takes the edge's place on the cylinder, cut where it crosses the cylinder's seam,
//!   as the insert cuts a closed rail (or, where the rail starts on the seam, at its start
//!   only); the seam's piece below it goes, with the edge's vertex;
//! - the round's face is one loop: rail 0's pieces and the creases in turn, the rib, rail 1
//!   and the rib back; across the seam, the rib from the crease's meeting point on it (its
//!   part from rail 0 goes with the round past the crease), the crease's first piece, rail
//!   0's pieces and the other creases, its second piece, the rib, rail 1 and the rib back.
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
//! one radius, one support a cylinder and the other not a plane square to its axis (or both
//! cylinders, the boss the one whose rail stays: a leaning boss on a rod, row PF6104), and
//! every overflow a rail leaving its face ([`Overflow::Leaves`]). Anything else is left to [`crate::crease`].

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin,
    UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{NetFit, Section};

use crate::crease::CreaseError;
use crate::crease_trim::Creased;
use crate::geom::{BlendFace, FaceEnd, FaceRail, Rib};
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, open_face};
use crate::{Bend, BlendAsk, InsertError, Overflow, Plan, RollWhy};

/// A curve's inversion failed: its budget spent and its stop kept as the op's own, any
/// other failure (a miss of the geometry) the caller's refusal.
fn curve_miss(e: scx_curve::CurveError, miss: impl FnOnce() -> InsertError) -> InsertError {
    match e {
        scx_curve::CurveError::Exhausted(x) => InsertError::Exhausted(x),
        scx_curve::CurveError::Stopped => InsertError::Stopped,
        _ => miss(),
    }
}

/// A crease's trace failed: its budget spent and its stop kept as the op's own, any other
/// failure (the trace not finding or not certifying the crease) the caller's refusal.
fn trace_miss(e: scx_ssi::SsiError, miss: impl FnOnce() -> InsertError) -> InsertError {
    match e {
        scx_ssi::SsiError::Budget(x) => InsertError::Exhausted(x),
        scx_ssi::SsiError::Stopped => InsertError::Stopped,
        _ => miss(),
    }
}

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
    // a run the plan traced sampled because the caller samples (row PF3742,
    // `Owed::SampledTrace`) is taken: the route traces the round again, certified
    if run.sampled().is_some_and(|o| o.site().is_none()) || run.edge() != link.edge() {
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
    // the boss is the cylinder whose rail stays on its face: the other rail is the one that
    // leaves (rail 0, the route's `top`); two cylinders crossing (a leaning boss on a rod,
    // row PF6104) are told apart by which rail leaves
    let leaving: Vec<usize> = all
        .iter()
        .filter_map(|o| match o {
            Overflow::Leaves { leave, .. } => Some(leave.rail),
            _ => None,
        })
        .collect();
    let (k, cyl) = match walls.as_slice() {
        [w] => w,
        [_, w @ (1, _)] if leaving.iter().all(|&r| r == 0) => w,
        _ => return None,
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
/// [`InsertError::Unrolled`] ([`RollWhy::Blocked`]) where the result has another count of
/// solids, ([`RollWhy::NotExact`]) where the net does not close on itself within its bound, a
/// crease is not traced, not one certified arc from rail 0 to the shared edge nor two meeting
/// on the round's seam ([`creases`]), or the draft does not finish; the write's own refusals
/// ([`write`], [`ring_wall`]). [`InsertError::Exhausted`] and [`InsertError::Stopped`] where
/// the budget is spent or the op stopped, in the creases' traces and every inversion as in
/// the net: only a geometric miss is a refusal.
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
        // the route is certified whole (module docs): its round is traced so under any
        // proofs, as its net is built
        Proofs::Prove,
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
    let mut creases = creases(
        body,
        &t,
        &sheet,
        round_id,
        face,
        &unrolled(RollWhy::NotExact),
        budget,
        cx,
    )?;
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
    let notched = notch(&mut draft, &creases, *v0).map_err(|()| unrolled(RollWhy::NotExact))?;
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
    // a far crease's vertices on rail 1 and on the seam cover the arcs', the rail's and the
    // conic's ends there
    for f in notched.iter().filter_map(|n| n.far.as_ref()) {
        for v in [f.rail[0], f.rail[1], f.seam_at] {
            crate::insert::cover_ends(&mut draft, doc.resolution().zone().mm(), v);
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
    // a crease across the round's seam (at most one): the round's part past it goes with the
    // rib's part from rail 0 to it, so rail 0 is kept from that crease's first end to its
    // second, not from the rib's vertex round to it
    // likewise a crease whose arcs run on to rail 1 ([`Far`]): the round's part past it goes
    // whole, with the rib
    let wraps = |c: &Crease| c.seam.is_some() || c.far.is_some();
    let wrap = creases.iter().position(wraps);
    if creases.is_empty() || creases.iter().filter(|c| wraps(c)).count() > 1 {
        return Err(trim);
    }
    // rail 0's cuts: each other crease's two ends, beside each other in rail 0's order
    let mut cuts: Vec<(f64, VertexId, usize)> = Vec::with_capacity(2 * creases.len());
    for (k, (c, n)) in creases.iter().zip(notched).enumerate() {
        if wraps(c) {
            continue;
        }
        for (t, v) in c.rail_t.into_iter().zip(n.ends) {
            cuts.push((t, v, k));
        }
    }
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let o0 = r0.over;
    budget.charge(1)?;
    let wrapped = wrap.and_then(|k| creases.get(k).zip(notched.get(k)));
    let far = wrapped.filter(|(c, _)| c.far.is_some());
    let seam = wrapped.filter(|(c, _)| c.seam.is_some());
    let (first, last, rib_at) = match wrapped {
        Some((c, n)) if c.far.is_some() => (
            (c.rail_t[0], n.ends[0]),
            (c.rail_t[1], n.ends[1]),
            n.ends[0],
        ),
        Some((c, n)) => {
            let at = n.at.ok_or_else(|| trim.clone())?;
            ((c.rail_t[0], n.ends[0]), (c.rail_t[1], n.ends[1]), at)
        }
        None => {
            let v = draft.add_vertex(scx_brep::VertexRecord::new(r0.curve.point(o0.min())))?;
            ((o0.min(), v), (o0.max(), v), v)
        }
    };
    let seamed = notched.iter().filter(|n| n.at.is_some()).count();
    if wrap.is_some() && far.is_none() && seamed != 1 {
        return Err(trim);
    }
    let inside = cuts.iter().all(|c| c.0 > first.0 && c.0 < last.0);
    if !inside || cuts.chunks(2).any(|w| !matches!(w, [a, b] if a.2 == b.2)) {
        return Err(trim);
    }
    let mut knots = vec![first];
    knots.extend(cuts.iter().map(|c| (c.0, c.1)));
    knots.push(last);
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
    // rail 1 on its support, and the rib with its span (none where the round's part past a
    // far crease takes it)
    let (rail1, rib) = if let Some((c, n)) = far {
        let (Some(fr), Some(ids)) = (&c.far, &n.far) else {
            return Err(trim);
        };
        let one = far_wall(draft, wall, edge, v0, r1, fr, ids, bound1.as_ref())?;
        (vec![one], None)
    } else {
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
        // the rib, from rail 0's vertex (or the crease across the seam) to rail 1's
        let rs = rib0.curve.point(rib0.over.min());
        let p0 = r0.curve.point(o0.min());
        let p1 = r1.curve.point(r1.over.min());
        let rib_fw = (rs - p0).length() <= (rs - p1).length();
        let over = match seam.and_then(|(c, _)| c.seam.as_ref()) {
            None => rib0.over,
            Some(s) => {
                let scx_curve::Inversion::Inside(on) = rib0
                    .curve
                    .invert_within(s.at, Some(&rib0.over), budget, stop)
                    .map_err(|e| curve_miss(e, || trim.clone()))?
                else {
                    return Err(trim);
                };
                if (rib0.curve.point(on.at) - s.at).length() > reach {
                    return Err(trim);
                }
                let (a, b) = if rib_fw {
                    (on.at, rib0.over.max())
                } else {
                    (rib0.over.min(), on.at)
                };
                Extent1d::new(a, b).ok_or_else(|| trim.clone())?
            }
        };
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: rib0.curve.clone(),
                interval: over,
            },
            if rib_fw { [rib_at, at1] } else { [at1, rib_at] },
        );
        g.accuracy.clone_from(&rib0.sampled);
        let rib = draft.add_edge(g)?;
        draft.derive(rib, Origin::Vertex(v0))?;
        (rail1, Some((rib, over, rib_fw)))
    };
    // the round's loop: rail 0's pieces and the creases in turn, the rib, rail 1, the rib back
    // (across the seam: from the crease's meeting on the rib, its first piece, rail 0's
    // pieces and the other creases, its second piece back to the rib)
    let pc = |curve: &Curve2, interval: Extent1d| UseGeom::Pcurve {
        curve: curve.clone(),
        interval,
    };
    let piece_use = |p: &Piece, id: EdgeId, sense: Sense| -> Result<EdgeUse, InsertError> {
        let d = p.branch.curve.domain();
        let over = Extent1d::new(d.min(), d.max()).ok_or_else(|| trim.clone())?;
        let mut u = EdgeUse::new(id, sense, pc(&p.branch.pcurves[0], over));
        u.bound.clone_from(&p.on_round);
        Ok(u)
    };
    let mut uses: Vec<EdgeUse> = Vec::with_capacity(2 * creases.len() + 6);
    let mut at = rib_at;
    if let Some((c, n)) = seam {
        // the first piece, from the seam to rail 0: against its sense along the crease
        let (Some(p), Some(&(id, sense))) = (c.pieces.first(), n.creases.first()) else {
            return Err(InsertError::Loop { face: top });
        };
        uses.push(piece_use(p, id, sense.reversed())?);
        at = n.ends[0];
    }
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
            .find(|(c, n)| c.seam.is_none() && n.ends.contains(&at))
            .ok_or(InsertError::Loop { face: top })?;
        let (Some(p), Some(&(id, _))) = (c.pieces.first(), n.creases.first()) else {
            return Err(InsertError::Loop { face: top });
        };
        let (sense, next) = if n.ends[0] == at {
            (Sense::Forward, n.ends[1])
        } else {
            (Sense::Reversed, n.ends[0])
        };
        uses.push(piece_use(p, id, sense)?);
        at = next;
    }
    if let Some((c, n)) = seam {
        // the second piece, from rail 0 back to the seam: against its sense along the crease
        let (Some(p), Some(&(id, sense))) = (c.pieces.get(1), n.creases.get(1)) else {
            return Err(InsertError::Loop { face: top });
        };
        if at != n.ends[1] {
            return Err(InsertError::Loop { face: top });
        }
        uses.push(piece_use(p, id, sense.reversed())?);
        at = rib_at;
    }
    let rail1_back = |uses: &mut Vec<EdgeUse>| {
        for (id, span) in rail1.iter().rev() {
            uses.push(EdgeUse::new(*id, Sense::Reversed, pc(&r1.on_blend, *span)));
        }
    };
    match (rib, far) {
        (Some((rib, over, rib_fw)), _) => {
            if at != rib_at {
                return Err(InsertError::Loop { face: top });
            }
            let (to1, to0) = if rib_fw {
                (Sense::Forward, Sense::Reversed)
            } else {
                (Sense::Reversed, Sense::Forward)
            };
            uses.push(EdgeUse::new(rib, to1, pc(&rib1.on_blend, over)));
            rail1_back(&mut uses);
            uses.push(EdgeUse::new(rib, to0, pc(&rib0.on_blend, over)));
        }
        // a far crease: from its second end on rail 0, its second piece to rail 1, rail 1
        // back, its first piece back to rail 0
        (None, Some((c, n))) => {
            let (Some(fr), Some(ids), [p0, p1]) = (&c.far, &n.far, c.pieces.as_slice()) else {
                return Err(InsertError::Loop { face: top });
            };
            if at != n.ends[1] {
                return Err(InsertError::Loop { face: top });
            }
            let along = |from_rail: bool| {
                if from_rail {
                    Sense::Forward
                } else {
                    Sense::Reversed
                }
            };
            uses.push(piece_use(p1, ids.pieces[1], along(fr.from_rail[1]))?);
            rail1_back(&mut uses);
            uses.push(piece_use(
                p0,
                ids.pieces[0],
                along(fr.from_rail[0]).reversed(),
            )?);
        }
        (None, None) => return Err(InsertError::Loop { face: top }),
    }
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
    // the uses kept, each with its place in its loop: a use runs on to the next in its loop
    // where that is kept (a seam's vertex is met twice in one loop: row PF6104's rod wall)
    let mut pool: Vec<((usize, usize), EdgeUse)> = rec
        .loops
        .iter()
        .enumerate()
        .flat_map(|(li, l)| {
            l.uses
                .iter()
                .enumerate()
                .filter(|(_, u)| !gone(u.edge))
                .map(move |(k, u)| ((li, k), u.clone()))
        })
        .collect();
    let next_of = |(li, k): (usize, usize)| {
        rec.loops
            .get(li)
            .map(|l| (li, (k + 1) % l.uses.len().max(1)))
    };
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
        let (key, first) = pool.remove(0);
        let [start, mut at] = ends_of(draft, &first).ok_or_else(|| lost.clone())?;
        let mut lp = vec![first];
        let mut after = Some(key);
        loop {
            // the next kept use of the same loop
            if let Some(succ) = after.and_then(next_of) {
                if succ == key {
                    break;
                }
                if let Some(k) = pool.iter().position(|(x, _)| *x == succ) {
                    let (x, u) = pool.remove(k);
                    at = ends_of(draft, &u).ok_or_else(|| lost.clone())?[1];
                    lp.push(u);
                    after = Some(x);
                    continue;
                }
            }
            // past a piece, back at the loop's start
            if after.is_none() && at == start {
                break;
            }
            if let Some(k) = free.iter().position(|p| p.1.contains(&at)) {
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
                after = None;
                continue;
            }
            let k = pool
                .iter()
                .position(|(_, u)| ends_of(draft, u).is_some_and(|e| e[0] == at))
                .ok_or_else(|| lost.clone())?;
            let (x, u) = pool.remove(k);
            at = ends_of(draft, &u).ok_or_else(|| lost.clone())?[1];
            lp.push(u);
            after = Some(x);
        }
        // on a periodic support (a rod's wall, row PF6104) the rail's pieces are moved by
        // the period to follow the face's own uses, from the loop's first
        if !crate::insert::fit_loop(&mut lp, 0, &rec.surface.domain()) {
            return Err(lost);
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
    // the rail's start on the seam (the edge's vertex where the Boolean put it, on the
    // cylinder's seam: row PF6104's boss): the seam is cut there and the rail is one closed
    // edge, as the insert takes a rail whose end meets the seam within reach (no crossing)
    let first = r1.curve.point(over.min());
    // only a miss of the seam lets the crossing be looked for: a spent budget or a stop ends
    // the op
    let starts_on = match curve.invert_within(first, Some(&interval), budget, stop) {
        Ok(scx_curve::Inversion::Inside(on)) => (on.distance <= reach).then_some(on.at),
        Err(e @ (scx_curve::CurveError::Exhausted(_) | scx_curve::CurveError::Stopped)) => {
            return Err(curve_miss(e, || at_seam.clone()));
        }
        _ => None,
    };
    let (t, at) = if let Some(at) = starts_on {
        (None, at)
    } else {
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
        let scx_curve::Inversion::Inside(on) = curve
            .invert_within(r1.curve.point(t), Some(&interval), budget, stop)
            .map_err(|e| curve_miss(e, || at_seam.clone()))?
        else {
            return Err(at_seam);
        };
        (Some(t), on.at)
    };
    let starts_low = draft.edge(seam).is_some_and(|x| x.ends()[0] == v0);
    let (cut, upper) = draft.split_edge(seam, at).map_err(|_| lost.clone())?;
    if let Some(t) = t {
        // the crossing proved as the insert proves a closed rail's cuts: the one place the
        // rail and the seam meet within the reach; otherwise its vertex owes the proof, as
        // there
        let places = r1
            .curve
            .proved_places(over, &curve, interval, reach, stop)?;
        let proved = matches!(places.as_deref(), Some([p]) if p.at[0].contains_value(t, 0.0));
        if !proved {
            crate::insert::owe_vertex(
                draft,
                cut,
                (r1.curve.point(t) - curve.point(at)).length(),
                Owed::RailEnd,
            );
        }
    }
    let lower = if starts_low { seam } else { upper };
    let (start, spans) = match t {
        Some(t) => {
            let start = draft.add_vertex(scx_brep::VertexRecord::new(first))?;
            (
                start,
                vec![(over.min(), t, [start, cut]), (t, over.max(), [cut, start])],
            )
        }
        None => (cut, vec![(over.min(), over.max(), [cut, cut])]),
    };
    let mut pieces = Vec::with_capacity(2);
    let mut news = Vec::with_capacity(2);
    for (a, b, ends) in spans {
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

/// Puts rail 1's part kept by a [`Far`] crease in place of the edge on the cylinder `wall`,
/// closed by the plane's conic: in the rail's sense, the conic from the seam back to the first
/// arc's end, the rail to the second's, and the conic on to the seam. The seam's piece below
/// the conic goes, with the edge's vertex `v0` and the edge itself. The rail's edge and span.
///
/// # Errors
///
/// [`InsertError::Trim`] where the rail's ends do not rise; [`InsertError::Loop`] where the
/// cylinder's loop is not as read.
#[expect(
    clippy::too_many_arguments,
    reason = "the parts of one write, each read once"
)]
fn far_wall(
    draft: &mut Draft,
    wall: FaceId,
    edge: EdgeId,
    v0: VertexId,
    r1: &FaceRail,
    fr: &Far,
    ids: &FarIds,
    bound: Option<&Arc<Recorded>>,
) -> Result<(EdgeId, Extent1d), InsertError> {
    let lost = InsertError::Loop { face: wall };
    let span =
        Extent1d::new(fr.rail_t[0], fr.rail_t[1]).ok_or(InsertError::Trim { edge, vertex: v0 })?;
    let id = draft.add_edge(EdgeGeom::new(
        EdgeShape::Curve {
            curve: r1.curve.clone(),
            interval: span,
        },
        ids.rail,
    ))?;
    draft.derive(id, Origin::Edge(edge))?;
    let pc = |curve: &Curve2, interval: Extent1d| UseGeom::Pcurve {
        curve: curve.clone(),
        interval,
    };
    let mut rail = EdgeUse::new(id, Sense::Forward, pc(&r1.on_support, span));
    rail.bound = bound.cloned();
    let [w0, w1] = &fr.on_wall;
    let news = [
        EdgeUse::new(ids.arcs[0], Sense::Reversed, pc(w0, fr.over[0])),
        rail,
        EdgeUse::new(ids.arcs[1], Sense::Reversed, pc(w1, fr.over[1])),
    ];
    let surface = draft
        .face(wall)
        .ok_or_else(|| lost.clone())?
        .record()
        .surface
        .clone();
    let mine = [ids.arcs[0], id, ids.arcs[1]];
    let mut fitted = true;
    let n = draft.edit_face(wall, |r| {
        let mut n = 0;
        for l in &mut r.loops {
            l.uses.retain(|u| u.edge != ids.lower);
            if let Some(k) = l.uses.iter().position(|u| u.edge == edge) {
                let sense = l.uses.get(k).map_or(Sense::Forward, |u| u.sense);
                // the edge's use ran in the rail's sense, or against it
                let mut put: Vec<EdgeUse> = news.to_vec();
                if sense == Sense::Reversed {
                    put.reverse();
                    for u in &mut put {
                        u.sense = u.sense.reversed();
                    }
                }
                l.uses.splice(k..=k, put);
                n += 1;
            }
            if let Some(k) = l.uses.iter().position(|u| !mine.contains(&u.edge)) {
                fitted &= crate::insert::fit_loop(&mut l.uses, k, &surface.domain());
            }
        }
        n
    });
    if n != Some(1) || !fitted {
        return Err(lost);
    }
    draft.remove_edge(ids.lower).ok_or_else(|| lost.clone())?;
    draft.remove_edge(edge).ok_or_else(|| lost.clone())?;
    draft.remove_vertex(v0).ok_or(lost)?;
    Ok((id, span))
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
            // away from the round's part past the crease: past the other end, or (a crease
            // across the round's seam, which goes with the part past it) towards it
            let wraps = c.seam.is_some() || c.far.is_some();
            let dir = if (rt >= other) == wraps { -1.0 } else { 1.0 };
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
            let beyond = if wraps { other - b } else { b - other };
            if !(rail.over.min()..=rail.over.max()).contains(&b) || beyond * dir <= 0.0 {
                return Err(refuse());
            }
            let ev = body.edge(c.edge).ok_or_else(refuse)?;
            let EdgeShape::Curve { curve, interval } = ev.shape() else {
                return Err(refuse());
            };
            let p = rail.curve.point(b);
            let scx_curve::Inversion::Inside(on_edge) = curve
                .invert_within(p, Some(interval), budget, stop)
                .map_err(|e| curve_miss(e, refuse))?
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

/// A cut face notched by its crease: the crease's edges (one, or two meeting on the round's
/// seam at `at`), each with its sense from the crease's first end to its second, its ends (in
/// the crease's order: the branch's, or the first piece's on rail 0 then the second's) and the
/// shared edge's middle piece, now used by rail 0's support alone.
struct Notch {
    creases: Vec<(EdgeId, Sense)>,
    ends: [VertexId; 2],
    at: Option<VertexId>,
    middle: EdgeId,
    far: Option<FarIds>,
}

/// A [`Far`] crease's parts in the draft: its two pieces' edges, their vertices on rail 1,
/// the conic's two edges (from piece 0's end to the seam, and on), the vertex on the seam and
/// the seam's piece below it (from the edge's vertex), which goes.
struct FarIds {
    pieces: [EdgeId; 2],
    rail: [VertexId; 2],
    arcs: [EdgeId; 2],
    seam_at: VertexId,
    lower: EdgeId,
}

/// Splits each crease's shared edge at its two ends and puts the crease in place of the
/// middle piece in the cut face's loop (the use on rail 0's support is left to the support's
/// own split).
/// A crease piece's edge, its sense along the crease, its pcurve on the cut face, the
/// pcurve's interval and its accuracy record.
type ChainPiece = (EdgeId, Sense, Curve2, Extent1d, Option<Arc<Recorded>>);

fn notch(draft: &mut Draft, creases: &[Crease], v0: VertexId) -> Result<Vec<Notch>, ()> {
    let mut out = Vec::with_capacity(creases.len());
    for c in creases {
        let [lo, hi] = if c.edge_t[0] <= c.edge_t[1] {
            [(c.edge_t[0], 0), (c.edge_t[1], 1)]
        } else {
            [(c.edge_t[1], 1), (c.edge_t[0], 0)]
        };
        let (v_lo, middle) = draft.split_edge(c.edge, lo.0).map_err(|_| ())?;
        let (v_hi, _) = draft.split_edge(middle, hi.0).map_err(|_| ())?;
        // the crease's own ends, in its order
        let mut by_end = [v_lo; 2];
        if let Some(x) = by_end.get_mut(hi.1) {
            *x = v_hi;
        }
        let at = match &c.seam {
            Some(s) => Some(
                draft
                    .add_vertex(scx_brep::VertexRecord::new(s.at))
                    .map_err(|_| ())?,
            ),
            None => None,
        };
        // each piece's edge, its sense along the crease, and its pcurve on the cut face
        let mut chain: Vec<ChainPiece> = Vec::with_capacity(4);
        let mut far = None;
        if let Some(fr) = &c.far {
            let (chain4, ids) = far_chain(draft, c, fr, by_end, v0)?;
            chain = chain4;
            far = Some(ids);
        }
        // (a far crease's chain is [`far_chain`]'s)
        for (k, p) in c.pieces.iter().enumerate().filter(|_| c.far.is_none()) {
            let d = p.branch.curve.domain();
            let over = Extent1d::new(d.min(), d.max()).ok_or(())?;
            // the piece's ends in its branch's order, and whether that is the crease's
            let (ends, forward) = match (&c.seam, at) {
                (None, _) => (by_end, true),
                (Some(s), Some(x)) => {
                    let r = *by_end.get(k).ok_or(())?;
                    let rail_end = *s.rail_end.get(k).ok_or(())?;
                    // the first piece runs from rail 0 to the seam, the second back
                    let ends = if rail_end { [x, r] } else { [r, x] };
                    (ends, (k == 0) != rail_end)
                }
                (Some(_), None) => return Err(()),
            };
            let mut g = EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Nurbs(Arc::clone(&p.branch.curve)),
                    interval: over,
                },
                ends,
            );
            g.accuracy.clone_from(&p.accuracy);
            let id = draft.add_edge(g).map_err(|_| ())?;
            let sense = if forward {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            chain.push((
                id,
                sense,
                p.branch.pcurves[1].clone(),
                over,
                p.on_face.clone(),
            ));
        }
        let n = draft.edit_face(c.face, |rec| {
            let mut n = 0;
            for l in &mut rec.loops {
                let Some(k) = l.uses.iter().position(|u| u.edge == middle) else {
                    continue;
                };
                let Some(sense) = l.uses.get(k).map(|u| u.sense) else {
                    continue;
                };
                // the crease runs as the middle did where it starts at the middle's start,
                // against it otherwise
                let along = (lo.1 == 0) == (sense == Sense::Forward);
                let mut put: Vec<EdgeUse> = chain
                    .iter()
                    .map(|(id, s, pc, over, bound)| {
                        let mut u = EdgeUse::new(
                            *id,
                            if along { *s } else { s.reversed() },
                            UseGeom::Pcurve {
                                curve: pc.clone(),
                                interval: *over,
                            },
                        );
                        u.bound.clone_from(bound);
                        u
                    })
                    .collect();
                if !along {
                    put.reverse();
                }
                l.uses.splice(k..=k, put);
                n += 1;
            }
            n
        });
        if n != Some(1) {
            return Err(());
        }
        out.push(Notch {
            creases: chain.iter().map(|x| (x.0, x.1)).collect(),
            ends: by_end,
            at,
            middle,
            far,
        });
    }
    Ok(out)
}

/// A [`Far`] crease's chain on the cut face, from its first end on rail 0 to its second:
/// piece 0 to rail 1, the conic to the seam of rail 1's support and on to piece 1's end, and
/// piece 1 back to rail 0; the seam split where the plane crosses it, its piece from the
/// edge's vertex `v0` the one that goes.
fn far_chain(
    draft: &mut Draft,
    c: &Crease,
    fr: &Far,
    by_end: [VertexId; 2],
    v0: VertexId,
) -> Result<(Vec<ChainPiece>, FarIds), ()> {
    let [p0, p1] = c.pieces.as_slice() else {
        return Err(());
    };
    let [o0, o1] = fr.over;
    let [r0, r1] = [o0.min(), o1.max()].map(|t| {
        draft
            .add_vertex(scx_brep::VertexRecord::new(fr.arc.point(t)))
            .map_err(|_| ())
    });
    let rail = [r0?, r1?];
    let ends = draft.edge(fr.seam).map(scx_brep::Edge::ends).ok_or(())?;
    if !ends.contains(&v0) {
        return Err(());
    }
    let (seam_at, upper) = draft.split_edge(fr.seam, fr.seam_t).map_err(|_| ())?;
    let lower = if ends[0] == v0 { fr.seam } else { upper };
    // each piece's edge, ends in its branch's order; along the chain piece 0 runs from rail 0
    // to rail 1, piece 1 back
    let mut piece = |first: bool, p: &Piece, q: VertexId, r: VertexId, from_rail: bool| {
        let d = p.branch.curve.domain();
        let over = Extent1d::new(d.min(), d.max()).ok_or(())?;
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::clone(&p.branch.curve)),
                interval: over,
            },
            if from_rail { [q, r] } else { [r, q] },
        );
        g.accuracy.clone_from(&p.accuracy);
        let id = draft.add_edge(g).map_err(|_| ())?;
        let sense = if from_rail == first {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let item: ChainPiece = (
            id,
            sense,
            p.branch.pcurves[1].clone(),
            over,
            p.on_face.clone(),
        );
        Ok::<_, ()>(item)
    };
    let first = piece(true, p0, by_end[0], rail[0], fr.from_rail[0])?;
    let second = piece(false, p1, by_end[1], rail[1], fr.from_rail[1])?;
    // the conic between, from piece 0's end through the seam to piece 1's
    let mut arc = |span: Extent1d, ab: [VertexId; 2]| {
        draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: fr.arc.clone(),
                    interval: span,
                },
                ab,
            ))
            .map_err(|_| ())
    };
    let arcs = [arc(o0, [rail[0], seam_at])?, arc(o1, [seam_at, rail[1]])?];
    let [f0, f1] = fr.on_face.clone();
    let ids = FarIds {
        pieces: [first.0, second.0],
        rail,
        arcs,
        seam_at,
        lower,
    };
    let chain = vec![
        first,
        (arcs[0], Sense::Forward, f0, o0, None),
        (arcs[1], Sense::Forward, f1, o1, None),
        second,
    ];
    Ok((chain, ids))
}

/// The cut of rail 1's support by the plane of a face both rails run past ([`Far`]): the
/// plane's section of the support (`scx_ssi::analytic::section_by_plane`, a conic) through
/// both arcs' ends on rail 1, run from the first through the support's seam to the second
/// (the seam runs from the edge's vertex, the net's start, past the plane: the arc it
/// crosses is the one on the round's side, nearer rail 1's start than the other), with its
/// exact pcurves on the plane and the support (`scx_surface::pcurve_of`).
///
/// `ends`: each arc's end on rail 1, rail 1's parameter there and whether the arc starts on
/// rail 0. `reach`: how far an end may stand from the section (the arcs' bounds and rail 1's).
///
/// # Errors
///
/// `refused` where the plane's section is not one closed conic through both ends, the seam is
/// not a line crossing the plane on the arc on the round's side, or a pcurve has no closed
/// form; a spent budget or a stop.
#[expect(
    clippy::too_many_arguments,
    reason = "the parts of one cut, each read once"
)]
fn far_cut(
    body: &Brep,
    r1: &FaceRail,
    face: &Surface,
    plane: &scx_surface::Plane,
    fbox: &Extent2d,
    ends: [(Point3, f64, bool); 2],
    reach: f64,
    res: scx_num::units::Resolution,
    refused: impl Fn() -> InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Far, InsertError> {
    use core::f64::consts::TAU;
    let wall = body.face(r1.face).ok_or_else(&refused)?;
    let wbox = wall.uv_box().ok_or_else(&refused)?;
    let fine = scx_num::units::Resolution::new(res.approx()).unwrap_or(res);
    let scx_surface::Closed::Solved(scx_ssi::analytic::Intersection::Pieces { curves, .. }) =
        scx_ssi::analytic::section_by_plane(wall.surface(), &wbox, plane, fbox, fine)
    else {
        return Err(refused());
    };
    let [(e0, s0, f0), (e1, s1, f1)] = ends;
    // the closed conic through both ends, and its parameters there
    let mut found = None;
    for c in curves {
        if !matches!(c.curve, Curve::Ellipse(_) | Curve::Circle(_))
            || c.near != scx_num::units::Length::ZERO
        {
            continue;
        }
        let mut t = [0.0; 2];
        let mut on = true;
        for (slot, p) in t.iter_mut().zip([e0, e1]) {
            let i = c
                .curve
                .invert_within(p, None, budget, stop)
                .map_err(|e| curve_miss(e, &refused))?;
            // a NaN is no incidence
            if i.foot().distance <= reach {
                *slot = i.foot().at;
            } else {
                on = false;
            }
        }
        if on {
            found = Some((c.curve, t));
            break;
        }
    }
    let (curve, [t0, t1]) = found.ok_or_else(&refused)?;
    // the support's seam (the edge its loop uses twice), a line, where it crosses the plane
    let all: Vec<EdgeId> = wall
        .loops()
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect();
    let seam = all
        .iter()
        .copied()
        .find(|e| all.iter().filter(|x| *x == e).count() == 2)
        .ok_or_else(&refused)?;
    let Some(EdgeShape::Curve {
        curve: line @ Curve::Line(_),
        interval,
    }) = body.edge(seam).map(|x| x.shape().clone())
    else {
        return Err(refused());
    };
    let (a, b) = (line.point(interval.min()), line.point(interval.max()));
    let n = Vec3::from(plane.frame().z());
    let o = plane.frame().origin();
    let across = n.dot(b - a);
    let k = n.dot(o - a) / across;
    // the line's point is affine in its parameter: the crossing's parameter in closed form
    let inside = 0.0 < k && k < 1.0;
    if !inside {
        return Err(refused());
    }
    let seam_t = interval.min() + k * interval.length();
    let x = line.point(seam_t);
    let at_seam = curve
        .invert_within(x, None, budget, stop)
        .map_err(|e| curve_miss(e, &refused))?;
    let on = at_seam.foot().distance <= reach;
    if !on {
        return Err(refused());
    }
    // run from the first end through the seam to the second: the conic as it is where the
    // seam comes first going up from the first end, else reversed (`C'(t) = C(-t)`)
    let up = (at_seam.foot().at - t0).rem_euclid(TAU);
    let to = (t1 - t0).rem_euclid(TAU);
    let apart = up > 0.0 && to > 0.0 && up != to;
    if !apart {
        return Err(refused());
    }
    let (arc, start, mid, end) = if up < to {
        (curve, t0, t0 + up, t0 + to)
    } else {
        (curve.reversed(), -t0, -t0 + (TAU - up), -t0 + (TAU - to))
    };
    // the arc on the round's side: rail 1's start (on the net's seam, past the plane) nearer
    // its middle than the other arc's
    let r1s = r1.curve.point(r1.over.min());
    let inner = arc.point(0.5 * (start + end));
    let outer = arc.point(end + 0.5 * (TAU - (end - start)));
    let nearer = (r1s - inner).length() < (r1s - outer).length();
    if !nearer {
        return Err(refused());
    }
    let over = [
        Extent1d::new(start, mid).ok_or_else(&refused)?,
        Extent1d::new(mid, end).ok_or_else(&refused)?,
    ];
    let pc = |s: &Surface, o: Extent1d| scx_surface::pcurve_of(&arc, s, o, res).ok();
    let (Some(f0p), Some(f1p), Some(w0p), Some(w1p)) = (
        pc(face, over[0]),
        pc(face, over[1]),
        pc(wall.surface(), over[0]),
        pc(wall.surface(), over[1]),
    ) else {
        return Err(refused());
    };
    Ok(Far {
        rail_t: [s0, s1],
        from_rail: [f0, f1],
        arc,
        over,
        on_face: [f0p, f1p],
        on_wall: [w0p, w1p],
        seam,
        seam_t,
    })
}

/// One crease: where the round's sheet meets a face of the body across a sharp edge its rail
/// 0 crosses (the branch certified by `scx_ssi::general::intersect`, the sheet first), and
/// where each of its two ends lies: rail 0's parameter, and the parameter on the cut face's
/// edge shared with rail 0's support.
struct Crease {
    face: FaceId,
    /// The crease's arcs: one from rail 0 back to rail 0, or two meeting on the round's seam
    /// ([`Seam`]), the first on the seam's side at the net's `u` min.
    pieces: Vec<Piece>,
    /// Where the crease crosses the round's seam, if it does.
    seam: Option<Seam>,
    edge: EdgeId,
    /// Rail 0's parameter at each end on rail 0: the branch's ends in its order, or each
    /// piece's end on rail 0 (first, then second) across the seam.
    rail_t: [f64; 2],
    edge_t: [f64; 2],
    /// Each end moved from the branch's own end to rail 0's crossing of its support's
    /// boundary ([`onto_support`]): its vertex covers the gap between them.
    moved: [bool; 2],
    /// Where the crease's two arcs each run from rail 0 on to rail 1 ([`Far`]).
    far: Option<Far>,
}

/// A crease of two arcs, each from rail 0 to rail 1: both rails run past the cut face's
/// plane, so the round's part past it goes whole, the net's seam with it (row PF6104 below
/// lean 29.87, the rib past the plane too). Its pieces are in rail 0's order; between their ends on rail 1 the plane
/// cuts rail 1's support along a conic ([`far_cut`]), which takes the place of rail 1's part
/// past the plane on the support and closes the cut face's loop, crossing the support's seam.
struct Far {
    /// Rail 1's parameter at each piece's end on it, rising.
    rail_t: [f64; 2],
    /// Whether each piece's branch starts on rail 0.
    from_rail: [bool; 2],
    /// The section of rail 1's support by the plane, run from piece 0's end through the
    /// support's seam to piece 1's.
    arc: Curve,
    /// Its spans: from piece 0's end to the seam, and on to piece 1's end.
    over: [Extent1d; 2],
    /// Each span's pcurve on the cut face's plane and on rail 1's support.
    on_face: [Curve2; 2],
    on_wall: [Curve2; 2],
    /// Rail 1's support's seam and its parameter where the plane crosses it.
    seam: EdgeId,
    seam_t: f64,
}

/// A crease across the round's seam: the net, traced whole round the edge from the edge's
/// vertex, ends on the section there, so the crease's arc is traced in two, each from rail 0
/// to the net's end. They meet on the section (the rib), which the crease cuts: the rib's part
/// from rail 0 to the crease goes with the round's part past the crease.
struct Seam {
    /// The point on the rib where the two pieces meet.
    at: Point3,
    /// Whether each piece's end on rail 0 is its branch's end (else its start).
    rail_end: [bool; 2],
}

/// One certified arc of a crease, with its records.
struct Piece {
    branch: scx_ssi::general::Branch,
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
/// `refused` ([`InsertError::Unrolled`], [`RollWhy::NotExact`]) where a pair is refused or a
/// crease is neither one arc with both ends on rail 0 and on the shared edge nor two meeting
/// on the round's seam nor two each from rail 0 on to rail 1 with the rib past the plane
/// ([`Far`]): a crease from rail 1 back to it, the rib dipping back across the plane (row
/// PF6104 topology iii, leans 29.87 to 30.31236), is refused.
#[expect(
    clippy::too_many_arguments,
    reason = "the parts of one trace, each read once"
)]
fn creases(
    body: &Brep,
    t: &Taken,
    sheet: &Brep,
    round_id: FaceId,
    face: &BlendFace,
    refused: &InsertError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<Crease>, InsertError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let not_exact = || refused.clone();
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
        // a plane is cut on past its face, over all the sheet covers: a crease beside a
        // planar end disc runs outside the disc's rim, where the disc grows by the round's
        // section (row PF6104, a boss's round run past a rod's end); a curved face is cut
        // over its own box, its surface not continued
        let fbox = match f.surface() {
            Surface::Plane(p) => {
                let [u, v] = p.foot_over(&sbox, 0.0);
                Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi).map_or(fbox, |b| fbox.union(b))
            }
            _ => fbox,
        };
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
        .map_err(|e| trace_miss(e, not_exact))?;
        if traced.branches.is_empty() {
            continue;
        }
        let ev = body.edge(edge).ok_or_else(not_exact)?;
        let EdgeShape::Curve { curve, interval } = ev.shape() else {
            return Err(not_exact());
        };
        let tol = res.approx().mm();
        // the records, as the Boolean's imprint keeps a traced branch's (its certificate's
        // distance on the edge, each residual on its use), the round's widened by the gap
        // between the net it was traced on and the round
        let piece = |branch: &scx_ssi::general::Branch| -> Option<Piece> {
            let cert = &branch.certificate;
            let stated = cert.curve.cert(Reads::NONE);
            let accuracy = scx_num::units::Accuracy::new(stated.bound).map(|acc| {
                Arc::new(Recorded {
                    acc,
                    basis: Basis::Certified(stated),
                })
            });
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
                return None;
            };
            Some(Piece {
                branch: branch.clone(),
                accuracy,
                on_round,
                on_face,
            })
        };
        // each end of a branch: on rail 0 and on the shared edge, or (a crease across the
        // round's seam, cut there in two by the net's ends) on the net's end, `u` at its
        // box's side
        let mut ends: Vec<(usize, [Point3; 2], [bool; 2])> = Vec::with_capacity(2);
        for (k, b) in traced.branches.iter().enumerate() {
            let d = b.curve.domain();
            let mut pts = [Point3::new(0.0, 0.0, 0.0); 2];
            let mut at_seam = [false; 2];
            for ((at, p), s) in [d.min(), d.max()]
                .into_iter()
                .zip(pts.iter_mut())
                .zip(at_seam.iter_mut())
            {
                let [x, y, z] = b
                    .curve
                    .point(at, scx_nurbs::Approach::Above)
                    .map_err(|_| not_exact())?;
                *p = Point3::new(x, y, z);
                let u = b.pcurves[0].point(at).x;
                *s = u <= rbox.x_min() || u >= rbox.x_max();
            }
            ends.push((k, pts, at_seam));
        }
        // a branch's end on rail 0 and on the shared edge: their nearest parameters, the end
        // on both within reach (the branch's certified bound, and the rail's gap to the net or
        // the edge's accuracy): an end anywhere else (on rail 1, below the lean where both
        // rails pass the disc) is not the crease's
        let edge_acc = ev.accuracy().map_or(tol, |r| r.acc.length().mm().max(tol));
        let rail_acc = tol + gap + rail.bound.unwrap_or(0.0);
        let on_rail_edge =
            |q: Point3, branch: usize, budget: &mut Budget| -> Result<(f64, f64), InsertError> {
                let own = traced
                    .branches
                    .get(branch)
                    .ok_or_else(not_exact)?
                    .certificate
                    .curve
                    .cert(Reads::NONE)
                    .bound
                    .mm();
                let on_rail = rail
                    .curve
                    .invert_within(q, Some(&rail.over), budget, cx.stop)
                    .map_err(|e| curve_miss(e, not_exact))?;
                let on_edge = curve
                    .invert_within(q, Some(interval), budget, cx.stop)
                    .map_err(|e| curve_miss(e, not_exact))?;
                let (scx_curve::Inversion::Inside(r), scx_curve::Inversion::Inside(e)) =
                    (on_rail, on_edge)
                else {
                    return Err(not_exact());
                };
                let off_rail = (rail.curve.point(r.at) - q).length();
                let off_edge = (curve.point(e.at) - q).length();
                // a NaN is no incidence
                let on_both = off_rail <= rail_acc + own && off_edge <= edge_acc + own;
                if !on_both {
                    return Err(not_exact());
                }
                Ok((r.at, e.at))
            };
        // a branch's end on rail 1 (its parameter there), within the branch's bound and the
        // rail's gap to the net
        let r1 = &face.rails[1];
        let rail1_acc = tol + gap + r1.bound.unwrap_or(0.0);
        let on_rail1 = |q: Point3, budget: &mut Budget| -> Result<(f64, f64), InsertError> {
            let scx_curve::Inversion::Inside(r) = r1
                .curve
                .invert_within(q, Some(&r1.over), budget, cx.stop)
                .map_err(|e| curve_miss(e, not_exact))?
            else {
                return Err(not_exact());
            };
            Ok((r.at, (r1.curve.point(r.at) - q).length()))
        };
        let own_of = |branch: usize| -> Option<f64> {
            traced
                .branches
                .get(branch)
                .map(|b| b.certificate.curve.cert(Reads::NONE).bound.mm())
        };
        let mut rail_t = [0.0; 2];
        let mut edge_t = [0.0; 2];
        let mut far = None;
        let (pieces, seam) = match ends.as_slice() {
            // one arc from rail 0 back to rail 0
            [(k, pts, [false, false])] => {
                for ((q, rt), et) in pts.iter().zip(rail_t.iter_mut()).zip(edge_t.iter_mut()) {
                    (*rt, *et) = on_rail_edge(*q, *k, budget)?;
                }
                (
                    vec![piece(traced.branches.get(*k).ok_or_else(not_exact)?)],
                    None,
                )
            }
            // one arc across the round's seam, traced as two: each from rail 0 to the net's
            // end, the first on the seam's side at `u` min (row PF6104: the boss's round
            // whose rail on the rod runs over the rod's rim where the run starts)
            [a, b] if a.2[0] != a.2[1] && b.2[0] != b.2[1] => {
                let low = |e: &(usize, [Point3; 2], [bool; 2])| {
                    let s = usize::from(e.2[1]);
                    let br = traced.branches.get(e.0)?;
                    let d = br.curve.domain();
                    let at = if s == 0 { d.min() } else { d.max() };
                    Some(br.pcurves[0].point(at).x <= rbox.x_min())
                };
                let (first, second) = match (low(a), low(b)) {
                    (Some(true), Some(false)) => (a, b),
                    (Some(false), Some(true)) => (b, a),
                    _ => return Err(not_exact()),
                };
                let mut rail_end = [false; 2];
                let mut seam_at = [Point3::new(0.0, 0.0, 0.0); 2];
                for (k, e) in [first, second].into_iter().enumerate() {
                    let s = usize::from(e.2[1]);
                    let r = 1 - s;
                    let (q, x) = (e.1.get(r).copied(), e.1.get(s).copied());
                    let (Some(q), Some(x)) = (q, x) else {
                        return Err(not_exact());
                    };
                    let (rt, et) = on_rail_edge(q, e.0, budget)?;
                    if let (Some(a), Some(b), Some(c), Some(d)) = (
                        rail_t.get_mut(k),
                        edge_t.get_mut(k),
                        rail_end.get_mut(k),
                        seam_at.get_mut(k),
                    ) {
                        (*a, *b, *c, *d) = (rt, et, r == 1, x);
                    }
                }
                // the two pieces meet on the seam, and run outwards from it along rail 0
                let [x0, x1] = seam_at;
                if (x0 - x1).length() > tol || rail_t[0] >= rail_t[1] {
                    return Err(not_exact());
                }
                let pieces = vec![
                    piece(traced.branches.get(first.0).ok_or_else(not_exact)?),
                    piece(traced.branches.get(second.0).ok_or_else(not_exact)?),
                ];
                (pieces, Some(Seam { at: x0, rail_end }))
            }
            // two arcs, each from rail 0 on to rail 1: both rails run past the face (row
            // PF6104 below lean 29.87); the round's part past them goes whole, the net's
            // seam with it ([`Far`])
            [a, b] if a.2 == [false, false] && b.2 == [false, false] => {
                let Surface::Plane(plane) = f.surface() else {
                    return Err(not_exact());
                };
                // per arc: its end on rail 0 (rail 0's and the edge's parameters), on rail 1
                // (rail 1's, and the point), whether it starts on rail 0, its bound
                let mut two = Vec::with_capacity(2);
                for e in [a, b] {
                    let own = own_of(e.0).ok_or_else(not_exact)?;
                    let [q0, q1] = e.1;
                    let ((t0, d0), (t1, d1)) = (on_rail1(q0, budget)?, on_rail1(q1, budget)?);
                    // the end on rail 1 is the nearer; the other must be on rail 0 and the edge
                    let (from_rail, t, d, q, p) = if d1 < d0 {
                        (true, t1, d1, q0, q1)
                    } else {
                        (false, t0, d0, q1, q0)
                    };
                    // a NaN is no incidence
                    let on = d <= rail1_acc + own;
                    if !on {
                        return Err(not_exact());
                    }
                    let (rt, et) = on_rail_edge(q, e.0, budget)?;
                    two.push((rt, et, t, from_rail, e.0, p, own));
                }
                two.sort_by(|x, y| x.0.total_cmp(&y.0));
                let [lo, hi] = two.as_slice() else {
                    return Err(not_exact());
                };
                // both rails rise from the first arc to the second, and the part of rail 0 kept
                // between them lies on the joint's side of the plane, the net's start (its
                // seam) past it
                let n = Vec3::from(plane.frame().z());
                let o = plane.frame().origin();
                let side = |x: Point3| n.dot(x - o);
                let joint = match body.edge(face.edge).map(|x| x.shape().clone()) {
                    Some(EdgeShape::Curve { curve, interval }) => curve.point(interval.mid()),
                    _ => return Err(not_exact()),
                };
                let kept = side(rail.curve.point(0.5 * (lo.0 + hi.0))) * side(joint);
                let gone = side(rail.curve.point(rail.over.min())) * side(joint);
                // a NaN is no side
                let ordered = lo.2 < hi.2 && kept > 0.0 && gone < 0.0;
                if !ordered {
                    return Err(not_exact());
                }
                rail_t = [lo.0, hi.0];
                edge_t = [lo.1, hi.1];
                far = Some(far_cut(
                    body,
                    r1,
                    f.surface(),
                    plane,
                    &fbox,
                    [(lo.5, lo.2, lo.3), (hi.5, hi.2, hi.3)],
                    rail1_acc + lo.6.max(hi.6),
                    res,
                    not_exact,
                    budget,
                    cx.stop,
                )?);
                (
                    vec![
                        piece(traced.branches.get(lo.4).ok_or_else(not_exact)?),
                        piece(traced.branches.get(hi.4).ok_or_else(not_exact)?),
                    ],
                    None,
                )
            }
            _ => return Err(not_exact()),
        };
        let mut recorded = Vec::with_capacity(pieces.len());
        for p in pieces {
            recorded.push(p.ok_or_else(not_exact)?);
        }
        out.push(Crease {
            face: f.id(),
            pieces: recorded,
            seam,
            edge,
            rail_t,
            edge_t,
            moved: [false; 2],
            far,
        });
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::blend::Section;

    use super::*;
    use crate::Size;

    /// Row `PF6104`'s case: cylinder `a` (radius 1, length 6, along `x`) united with `b`
    /// (radius 0.49) leaning 30.5 degrees from `x` towards `z`, and the ask of a round of 0.1
    /// on their joint.
    fn case() -> (Brep, [BlendAsk; 1]) {
        let doc = Document::default();
        let mm = Length::from_mm;
        let fa = Frame::new(Point3::new(-3.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let a = scx_testkit::bodies::made::cylinder(&fa, mm(1.0), mm(6.0), &doc)
            .unwrap()
            .body;
        let t = 30.5_f64.to_radians();
        let d = Vec3::new(scx_num::fmath::cos(t), 0.0, scx_num::fmath::sin(t));
        let fb = Frame::new(Point3::new(0.0, 0.0, 0.0), d, Vec3::X).unwrap();
        let b = scx_testkit::bodies::made::cylinder(
            &fb,
            mm(0.49),
            mm(1.0 / scx_num::fmath::sin(t) + 2.0),
            &doc,
        )
        .unwrap()
        .body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = scx_boolean::boolean(&a, &b, scx_boolean::BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        // the joint: the edge whose middle lies on both walls
        let joint = body
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let q = curve.point(interval.mid());
                    let v = Vec3::new(q.x, q.y, q.z);
                    let off = (v - d * v.dot(d)).length();
                    (scx_num::fmath::hypot(q.y, q.z) - 1.0).abs() <= 1e-7
                        && (off - 0.49).abs() <= 1e-7
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![joint],
            size: Size::Radius(mm(0.1)),
            section: Section::Circle,
        };
        (body, [ask])
    }

    /// The crease's trace keeps the op's spent budget and its stop: neither is reported as
    /// the trace's refusal (`Unrolled`, `NotExact`), which a geometric miss is.
    #[test]
    fn the_crease_trace_keeps_a_spent_budget_and_a_stop() {
        let (body, asks) = case();
        let doc = Document::default();
        let tol = doc.resolution().approx();
        let fresh = Stop::new();
        let mut unlimited = Budget::unlimited();
        let plan = crate::plan::plan(&body, &asks, tol, &mut unlimited, &fresh).unwrap();
        let t = taken(&body, &plan, &asks).unwrap();
        let past = crate::plan::plan_continuing(
            &body,
            &asks,
            t.faces,
            [None, None],
            tol,
            &mut unlimited,
            &fresh,
            Proofs::Prove,
        )
        .unwrap();
        let faces = crate::geom::faces(&body, &past, 0, tol, NetFit::Exact, &mut unlimited, &fresh)
            .unwrap();
        let [face] = faces.as_slice() else {
            panic!("one face")
        };
        let (FaceEnd::Join { rib: rib0, .. }, FaceEnd::Join { rib: rib1, .. }) =
            (&face.ends[0], &face.ends[1])
        else {
            panic!("a closed run")
        };
        let (sheet, round_id) = round_sheet(face, rib0, rib1, tol.mm(), doc).unwrap();
        let refused = InsertError::Crease {
            chain: 0,
            cause: CreaseError::NoRound,
        };
        let settings = Settings::new();
        let run = |budget: &mut Budget, stop: &Stop| {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            creases(&body, &t, &sheet, round_id, face, &refused, budget, &mut cx)
        };
        // the geometry: one crease, on the disc, across the round's seam
        let found = run(&mut Budget::unlimited(), &fresh).unwrap();
        assert_eq!(found.len(), 1);
        assert!(found[0].seam.is_some());
        // a spent budget
        assert!(matches!(
            run(&mut Budget::new(0), &fresh),
            Err(InsertError::Exhausted(_))
        ));
        // a stop
        let stopped = Stop::new();
        stopped.set();
        assert!(matches!(
            run(&mut Budget::unlimited(), &stopped),
            Err(InsertError::Stopped)
        ));
    }
}
