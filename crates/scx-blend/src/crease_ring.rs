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
//! ([`crate::geom::chain_faces`] on the plan traced past both faces), its net whole round the
//! edge by the `TurnNet` fork, as this route decides on it. The creases are its certified crossings (`scx_ssi::general::intersect`, the net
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
//! seam ([`far_cut`], [`far_wall`]). Where both rails run past the plane but the rib at the
//! round's seam dips back across it (topology iii), the plane cuts the round in two across
//! the seam: a crease from rail 0 back to it (the cut face's crescent, as above) and one from
//! rail 1 back to it ([`Dip`]), the rib kept between their meetings on it; rail 1's support is
//! cut by the conic between the second crease's ends as for [`Far`], and that crease and the
//! conic bound a planar face of their own on the plane ([`dip_face`]). Then, in one draft:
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
//!   0's pieces and the other creases, its second piece, the rib, rail 1 and the rib back;
//!   with a [`Dip`], the rib only to the dip's meeting on it, the dip's second piece, rail 1
//!   between the dip's ends, its first piece and the rib back.
//!
//! **Certified** under [`Proofs::Prove`](scx_num::cert::Proofs::Prove) and
//! [`Proofs::Defer`](scx_num::cert::Proofs::Defer): the net's bound, the rails on it, the creases by
//! their certificates (each edge records its distance from the crossing of the net with the
//! face, not from the exact round's crossing; each pcurve its residual, the round's widened by
//! the net's gap from the round). No sampled section. Defer proves too: the crossings of the
//! net choose the loops (which faces are cut, one arc, a seam pair, a [`Dip`], a [`Far`] cut or
//! a refusal), and a net refined later cannot repair a loop already chosen.
//!
//! **Decided** under [`Proofs::Sample`](scx_num::cert::Proofs::Sample): the round is traced whole round the edge by the pin's
//! samples (row PF7140, the [`DecisionSite::SampledTrace`](scx_num::cert::DecisionSite::SampledTrace)
//! fork every plan's trace takes) and its net is the pin's sampled fit (`sampled_span_error`)
//! on it, and those choices rest on both. The mark is the trace's ([`Owed::SampledTrace`]).
//! Where that fork keeps the certified trace, the net alone is sampled, through the
//! [`DecisionSite::TurnNet`](scx_num::cert::DecisionSite::TurnNet) fork
//! ([`crate::geom::NetPlan`], row PF3782), and the mark is [`Owed::TurnNet`]. The rails' uses,
//! the ribs, the creases' edges and their uses on the round, and every vertex of the round's
//! loop take the face's basis
//! ([`Basis::Decided`], [`BlendFace::sampled`]), each with its own number as above: the
//! branch's distance on the edge, the residual and the net's (sampled) gap on the round's use.
//! The use on the cut face keeps its certified residual, which reads the crease and that face
//! alone. The operation is noted decided ([`Cx::rest_pending`]). An exact net (revolved or
//! walled) on a certified trace is the same in every mode and unmarked; on a sampled trace it
//! carries the trace's mark.
//!
//! **Exact where the creases end**: in every mode the net is the round's exact section at each
//! place a rail crosses an edge of its face ([`rail_crossings`]), where a crease runs nearly along
//! the edge and the net's distance from the round would move its end far along it. A sampled
//! trace only starts the search for such a place: it is solved on the ball's own stations
//! ([`on_the_edge`]).
//!
//! **Checked, not assumed**: the draft's finish checks the faces it touched; the result must
//! have the body's count of solids.
//!
//! **Taken** (decided from the plan before anything is built): one concave chain of one link,
//! a closed edge, a run traced again (certified, or by the caller's samples), a circular round of
//! one radius, one support a cylinder and the other not a plane square to its axis (or both
//! cylinders, the boss the one whose rail stays: a leaning boss on a rod, row PF6104), and
//! every overflow a rail leaving its face ([`Overflow::Leaves`]). A net that closes on itself is a
//! wall as a cylinder is, and is read as the net it is (row PF6205): the boss is told by which rail
//! leaves alone, the plane's section of it is traced ([`net_cut`]) and its seam is crossed on
//! whatever curve it is. A face the round is cut by that is a planar net is continued as the net
//! it is over what the round covers ([`CutFace`]); its plane tells the sides alone, each past the
//! most the continued net strays from it ([`Sides`]). The section of a net wall is taken only where each end is
//! on one branch, at the rail's own place of the wall ([`meets_rail`]): a wall folded to within the reach of itself there is refused. A net boss on a plane is not taken (whether the plane is square to it is
//! not read off a net), nor one in a groove. A round over a net's own seam is traced by the pin's
//! samples on the net unrolled there in every mode, Prove's too, and owes
//! [`Owed::TraceAtSeam`] on its records, as such a round does everywhere. Anything else is left to [`crate::crease`].

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin,
    UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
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
/// its supports is the boss.
struct Taken {
    /// The run's faces, in its supports' order.
    faces: [FaceId; 2],
    ask: usize,
}

/// Whether `owed` is the debt of a trace every mode runs by the pin's samples on a net wall:
/// over the net's own seam, unrolled there ([`Owed::TraceAtSeam`]), or where its box test held
/// under the rails' steps ([`Owed::TraceContraction`]).
fn on_a_net(owed: Owed) -> bool {
    matches!(owed, Owed::TraceAtSeam | Owed::TraceContraction)
}

/// Whether the plan is this module's (module docs, "Taken"), read from the plan alone.
fn taken(body: &Brep, plan: &Plan, asks: &[BlendAsk], tol: f64) -> Option<Taken> {
    let [one] = plan.chains() else {
        return None;
    };
    if one.bend() != Bend::Concave {
        return None;
    }
    let [link] = one.chain().links() else {
        return None;
    };
    let edge = body.edge(link.pieces().single()?)?;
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
    // `Owed::SampledTrace`) is taken: the route traces the round again. So is one on a net that
    // every mode traces by the pin's samples ([`on_a_net`], row PF6205), but in a groove, which
    // has its route
    let over_seam = run.sampled().is_some_and(on_a_net);
    let other = run.sampled().is_some_and(|o| o.site().is_none()) && !over_seam;
    if other || !link.pieces().same(run.pieces()) {
        return None;
    }
    let groove = || crate::groove_rim::takes(body, plan, tol);
    if over_seam && groove() {
        return None;
    }
    // a wall is a cylinder or a net that closes on itself, read off the face: the support of a
    // net may be its copy unrolled across its seam
    let walls: Vec<(usize, Option<scx_surface::Cylinder>)> = run
        .faces()
        .into_iter()
        .enumerate()
        .filter_map(|(k, f)| match body.face(f)?.surface() {
            Surface::Cylinder(c) => Some((k, Some(*c))),
            Surface::Nurbs(n) => crate::unroll::closed_axis(n).map(|_| (k, None)),
            _ => None,
        })
        .collect();
    // the boss is the wall whose rail stays on its face: the other rail is the one that
    // leaves (rail 0, the route's `top`); two walls crossing (a leaning boss on a rod,
    // row PF6104) are told apart by which rail leaves
    let stays = all
        .iter()
        .all(|o| matches!(o, Overflow::Leaves { leave, .. } if leave.rail == 0));
    let (k, wall) = match walls.as_slice() {
        [_, w @ (1, _)] if stays => w,
        [w @ (1, None)] if stays => w,
        // one cylinder, whatever the other face is
        [w @ (_, Some(_))] | [w @ (_, Some(_)), (_, None)] | [(_, None), w @ (_, Some(_))] => w,
        _ => return None,
    };
    let other = run.faces().get(1 - *k).and_then(|f| body.face(*f))?;
    let Some(cyl) = wall else {
        let left = matches!(other.surface(), Surface::Plane(_)) || groove();
        return (!left).then(|| Taken {
            faces: run.faces(),
            ask: one.ask(),
        });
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

/// A rail's record on its uses: its bound certified, or, on a net fitted by samples, its
/// sampled distance with the face's basis ([`BlendFace::sampled`]).
fn rail_record(
    face: &BlendFace,
    rail: &FaceRail,
) -> Result<Option<Arc<Recorded>>, crate::insert::Uncertified> {
    match face.sampled {
        Some(basis) => crate::insert::sampled_bound(rail.bound, basis),
        None => crate::insert::use_bound(rail.bound),
    }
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
        let bound = rail_record(face, r).ok()?;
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

/// The spine parameters where a rail of `run` meets a boundary edge of its face, other than
/// the run's own edge and a seam, in order: every one, where it leaves the face and where it
/// comes back (the plan's leaves stop at the first each way). They are where the net is asked
/// for its exact section, and decide nothing. Each rail is searched as the cubic in space with
/// the traced spans' ends and tangents, and each crossing found is then solved on the ball's own
/// stations ([`on_the_edge`]): a net's knot line a few `1e-9` beside the corner where its crease
/// ends is a second crossing there that the intersector cannot tell from the first. A stretch
/// run along an edge gives its two ends. None on a closed-form run, whose net is exact.
///
/// # Errors
///
/// Those of [`Curve::meetings`], an edge or a rail that has no curve passed over.
pub(crate) fn rail_crossings(
    body: &Brep,
    run: &crate::Run,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, scx_curve::CurveError> {
    let mut out = Vec::new();
    for (j, (support, face)) in run.blend().supports().iter().zip(run.faces()).enumerate() {
        let Some(rail) = rail_curve(run, j, support.surface()) else {
            continue;
        };
        let (Some(first), Some(last)) = (run.spans().first(), run.spans().last()) else {
            continue;
        };
        let Some(over) = Extent1d::new(first.t()[0], last.t()[1]) else {
            continue;
        };
        let edges = crate::leave::candidates_of(body, None, face).unwrap_or_default();
        for c in edges.iter().filter(|c| !run.covers(c.edge)) {
            let [a, b] = c.interval;
            let Some(edge_over) = Extent1d::new(a, b) else {
                continue;
            };
            let reach = tol + run.bound() + c.accuracy;
            let met = rail.meetings(over, c.curve, edge_over, reach, budget, stop)?;
            for m in met.meets {
                match m {
                    scx_curve::Meeting::Point { t: [t, _], .. } => {
                        out.push(on_the_edge(run, j, c.curve, edge_over, t, budget, stop)?);
                    }
                    scx_curve::Meeting::Overlap { over: [r, _], .. } => {
                        out.extend([r.min(), r.max()]);
                    }
                }
            }
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    Ok(out)
}

/// The spine parameter by `t` where rail `j`'s foot, at the ball's exact station, is on `edge`:
/// Newton along the rail on the foot's distance from the edge's tangent line at its nearest
/// point, until it stops shrinking. `t` as it is where a station or a foot is not found, or the
/// rail runs along the edge there.
fn on_the_edge(
    run: &crate::Run,
    j: usize,
    edge: &Curve,
    over: Extent1d,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, scx_curve::CurveError> {
    let foot = |t: f64| {
        let at = run
            .blend()
            .station_from(t, crate::leave::seed(run.spans(), t));
        at.ok().and_then(|s| s.feet().get(j).copied())
    };
    let (mut best, mut least, mut at) = (t, f64::INFINITY, t);
    for _ in 0..CROSSING_SOLVES {
        budget.charge(1)?;
        // the rail's speed by a central difference: it only steers the step
        let h = 1e-6 * (1.0 + at.abs());
        let (Some(p), Some(a), Some(b)) = (foot(at), foot(at - h), foot(at + h)) else {
            break;
        };
        let near = match edge.invert_within(p, Some(&over), budget, stop) {
            Ok(scx_curve::Inversion::Inside(f)) => f.at,
            Err(e @ (scx_curve::CurveError::Exhausted(_) | scx_curve::CurveError::Stopped)) => {
                return Err(e);
            }
            Ok(_) | Err(_) => break,
        };
        let off = p - edge.point(near);
        let gap = off.length();
        if gap.partial_cmp(&least) != Some(core::cmp::Ordering::Less) {
            break;
        }
        (best, least) = (at, gap);
        let along = edge.jet::<1>(near, scx_nurbs::Approach::Above).d[0];
        let speed = (b - a) * (0.5 / h);
        let across = speed - along * (speed.dot(along) / along.dot(along));
        let rate = across.dot(across);
        if rate.partial_cmp(&(1e-6 * speed.dot(speed))) != Some(core::cmp::Ordering::Greater) {
            break;
        }
        at -= off.dot(across) / rate;
    }
    Ok(best)
}

/// The most steps [`on_the_edge`] takes: each squares the error of a start within the approximation
/// tolerance, so three reach the rounding.
const CROSSING_SOLVES: usize = 8;

/// Rail `j` of `run` on its support's `surface` in space, over the spine's parameter: the cubic
/// with the ends and the tangents of each traced span.
fn rail_curve(run: &crate::Run, j: usize, surface: &Surface) -> Option<Curve> {
    let (mut knots, mut points) = (Vec::new(), Vec::new());
    for span in run.spans() {
        let [a, b] = span.t();
        let [p0, p1, p2, p3] = *span.controls().get(j)?;
        let at = |uv, leg: scx_num::vector2d::Vec2, side| {
            let jet = surface.jet::<1>(uv, [side; 2]);
            let zero = Vec3::new(0.0, 0.0, 0.0);
            let part = |i, k| jet.get(i, k).unwrap_or(zero);
            let (su, sv) = (part(1, 0), part(0, 1));
            (Point3::ORIGIN + jet.point(), su * leg.x + sv * leg.y)
        };
        // a Bezier leg is a third of the span's derivative, in uv as in space
        let (q0, d0) = at(p0, p1 - p0, scx_nurbs::Approach::Above);
        let (q3, d3) = at(p3, p3 - p2, scx_nurbs::Approach::Below);
        if knots.is_empty() {
            knots.extend([a; 4]);
            points.push(q0.to_array());
        }
        knots.extend([b; 3]);
        points.extend([q0 + d0, q3 - d3, q3].map(Point3::to_array));
    }
    knots.extend(knots.last().copied());
    let knots = scx_nurbs::KnotVector::new(3, knots).ok()?;
    scx_nurbs::NurbsCurve::new(knots, points, None)
        .ok()
        .map(|c| Curve::Nurbs(Arc::new(c)))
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
    let doc = *cx.doc;
    let tol = doc.resolution().approx().mm();
    let Some(t) = taken(body, plan, asks, tol) else {
        return Ok(None);
    };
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
    // from the start, as the pin's trace runs on them (`plan_whole_round`)
    // perf: the chain is planned a second time, on the continued supports
    let past = crate::plan::plan_whole_round(
        body,
        asks,
        t.faces,
        doc.resolution().approx(),
        budget,
        cx.stop,
        // the trace picks the loops with the net: every fork a plan's trace takes is a decision
        // site, opened under Sample alone, so Defer keeps the certified trace
        plan.reads(cx.settings.proofs),
        cx.promotes(),
    )
    .map_err(InsertError::Plan)?;
    let run = match past.chains() {
        [one] => match one.trace().map(crate::trace::Trace::runs) {
            // certified, or traced by the pin's samples because the caller samples or, on a net,
            // in every mode
            Some([run])
                if (run.sampled()).is_none_or(|o| o == Owed::SampledTrace || on_a_net(o)) =>
            {
                run
            }
            _ => return Err(unrolled(RollWhy::Chain)),
        },
        _ => return Err(unrolled(RollWhy::Chain)),
    };
    let blend = run.blend();
    // the round's face whole round the edge, as the insert builds a closed run's face: its
    // net, the rails with their pcurves on both supports, and the section at the edge's
    // vertex where it closes. The creases decide on the net itself, so it goes through the
    // `TurnNet` fork (`Ctx::closing_net`): certified under Prove and Defer, the pin's sampled
    // fit under Sample (row PF3782); on a trace the caller samples the net is that fit
    // already, owing the trace (`Ctx::sampled_net`)
    // perf: under Prove and Defer the certified net is most of the op: #17016's round costs 212.6e9
    // instructions:u (about 10 s) against main's refusal at 19.7e9 and the pin's 1.13 s; the
    // net alone about 6 s (blend-roll14, SD row asked)
    // Each crease ends where rail 0 crosses a sharp edge, and runs along that edge there (the
    // round touches rail 0's support, which the edge bounds). A net off the round by its
    // allowance meets the face beside the edge there far off along it: #17016's sampled net,
    // within 5e-6 mm, by 2e-3 mm, past what the crease's ends are held to. So the net is the
    // exact section at each crossing, as at the point two mitred rounds share
    // (`Run::stations`, row PF2811), in every mode
    // perf: one search of each rail against each edge of its face, and up to a span more in the
    // net for each crossing
    let crossings = rail_crossings(body, run, tol, budget, cx.stop)
        .map_err(|e| curve_miss(e, || unrolled(RollWhy::NotExact)))?;
    let nets = crate::geom::NetPlan {
        stations: &crossings,
        turned: &[run.lead()],
        proofs: cx.settings.proofs,
        balls: &[],
        small_turns: crate::SmallTurns::Bend,
    };
    let (faces, _) = crate::geom::chain_faces(
        body,
        &past,
        0,
        doc.resolution().approx(),
        NetFit::Exact,
        nets,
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
    // the fork's sampled arm: noted before the creases are read from the net, so a memo filled
    // meanwhile is kept decided, and placed on the round once it is written
    let decided = match face.sampled {
        None => None,
        Some(basis) => match basis.decided() {
            Some(owed @ (Owed::TurnNet | Owed::SampledTrace)) => Some(cx.rest_pending(owed)),
            // the rails' exits read by samples, on a trace every mode samples
            Some(owed @ Owed::ExitSamples) if basis.debts().sampled().all(on_a_net) => {
                Some(cx.rest_pending(owed))
            }
            // such a trace is no fork's: its debt is on the records it gives
            None if basis.debts().deferred().next().is_none()
                && basis.debts().sampled().all(on_a_net) =>
            {
                None
            }
            // a net whose own proof did not close is not this route's
            _ => return Err(unrolled(RollWhy::NotExact)),
        },
    };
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
    let edge = face.lead();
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
    for c in &mut creases {
        if let (Some(net), Some(f)) = (c.grown.take(), draft.face_mut(c.face)) {
            f.surface = net;
        }
    }
    let notched = notch(&mut draft, &creases, *v0).map_err(|()| unrolled(RollWhy::NotExact))?;
    let round = write(
        &mut draft,
        face,
        [rib0, rib1],
        &creases,
        &notched,
        run.one_point(tol),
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
    // and a dip's, and its vertex on the rib the pieces' and the rib's ends there
    let fars = notched
        .iter()
        .filter_map(|n| n.far.as_ref().map(|f| (f, None)));
    let dips = notched
        .iter()
        .filter_map(|n| n.dip.as_ref().map(|d| (&d.far, Some(d.at))));
    for (f, at) in fars.chain(dips) {
        for v in [f.rail[0], f.rail[1], f.seam_at].into_iter().chain(at) {
            crate::insert::cover_ends(&mut draft, doc.resolution().zone().mm(), v);
        }
    }
    // the pieces' own edges, a dip's with them (its conic's never turn so)
    for n in &notched {
        let dip = n.dip.iter().flat_map(|d| d.far.pieces);
        for id in n.creases.iter().map(|x| x.0).chain(dip) {
            cut_turn(&mut draft, id, doc.resolution(), budget, cx.stop)?;
        }
    }
    if let Some(basis) = face.sampled {
        let rails = face.rails.iter().filter_map(|r| r.bound);
        mark_ends(&mut draft, round, rails.fold(0.0, f64::max), basis);
    }
    let Ok((done, changes)) = draft.finish(&doc) else {
        return Err(unrolled(RollWhy::NotExact));
    };
    if crate::crease::solids(&done) != crate::crease::solids(body) {
        return Err(unrolled(RollWhy::Blocked { face: round }));
    }
    if let Some(pending) = &decided {
        cx.place(pending, scx_brep::Entity::Face(round));
    }
    let made = vec![crate::MadeFace {
        wedge: None,
        face: round,
        edge,
        chain: 0,
        ask: t.ask,
        blend: crate::MadeBlend::Rolled(blend.clone()),
    }];
    Ok(Some((done, changes, made, Vec::new())))
}

/// Records on every vertex of the round's loop that its place rests on the samples `basis`
/// names: each is where a rail, a rib or a crease of the sampled round ends or crosses an
/// edge. The figure is at least `rails`, the larger of the two rails' sampled distances, and the
/// largest a crease there carries on the round: a smaller one already recorded is how closely
/// two of the curves meet (rail 1 with its support's seam), not how well their place is known.
/// (The vertex a far cut puts on the seam of rail 1's support is not on the loop: it is
/// the seam's crossing with the plane, which reads neither the trace nor the net.)
fn mark_ends(draft: &mut Draft, round: FaceId, rails: f64, basis: Basis) {
    let mut ends: BTreeMap<VertexId, f64> = BTreeMap::new();
    for u in draft
        .face(round)
        .into_iter()
        .flat_map(|f| &f.record().loops)
        .flat_map(|l| &l.uses)
    {
        let gap = u.bound.as_ref().map_or(0.0, |r| r.acc.length().mm());
        for v in draft
            .edge(u.edge)
            .into_iter()
            .flat_map(scx_brep::Edge::ends)
        {
            let most = ends.entry(v).or_insert(rails);
            *most = most.max(gap);
        }
    }
    for (v, gap) in ends {
        crate::insert::mark_vertex(draft, v, gap, basis);
        let least = scx_num::units::Accuracy::new(scx_num::units::Length::from_mm(gap));
        if let (Some(acc), Some(rec)) = (least, draft.vertex_mut(v))
            && let Some(r) = rec.accuracy.as_deref().copied()
            && r.acc.length().mm() < gap
        {
            rec.accuracy = Some(Arc::new(Recorded { acc, ..r }));
        }
    }
}

/// The halvings [`cut_turn`] tries, past which a piece's end is the turn's own to rounding (the
/// bits of an `f64`'s fraction).
const TURN_HALVINGS: u32 = 53;

/// Cuts the crease `edge` either side of a turn tighter than the check's radius tests allow
/// ([`scx_check::sharp_places`]), the turn left as an edge of its own (row PF6383): where the
/// round crosses the plane nearly tangent, the crossing is a hyperbola whose radius goes to
/// nothing at the transition (1.1e-5 mm at lean 29.86944632), and the tests read it against a
/// ten-thousandth of the whole edge's box. The turn is the crossing's own, but its curvature
/// at one place, fitted, is not the crossing's within any bound the record gives, so the
/// check cannot pass it as a true knee; on a piece with a box of its own it meets the tests as
/// any edge does. It is the rule for a rib that bends so at its end (row PF4052,
/// `scx_curve::bend_pieces`), here for a turn inside the edge.
///
/// The piece runs from the first sharp reading to the last, and on either side a half, a
/// quarter and so on of the way to the edge's end: the longest with no sharp reading on it nor
/// on what is left. The curve and its trims are the same, so each piece keeps the crease's
/// record. A crease with no sharp reading is left whole, as is one no such cut serves (each
/// piece must be longer than the check's least edge), for the check to judge.
///
/// # Errors
///
/// The budget and the stop.
// perf: a crease with no sharp reading costs its readings once (ten each knot span, three
// curves), so as many as its fit has spans: 397470 on the two arcs at lean 29.869 of a Sample
// union, whose fits have 6612 and 6637 spans where a proved one's have 249 and 244 (row
// PF6383). One with a turn costs that again for each halving, one or two of them in every case
// measured
fn cut_turn(
    draft: &mut Draft,
    edge: EdgeId,
    res: scx_num::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let Some(e) = draft.edge(edge) else {
        return Ok(());
    };
    let Some(EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        interval,
    }) = e.shape()
    else {
        return Ok(());
    };
    let (c, whole) = (Arc::clone(c), *interval);
    let vertex = e.ends()[0];
    // the check's least edge length: the edge's recorded accuracy, at least the zone
    let least = e
        .accuracy()
        .map_or(0.0, |r| r.acc.length().mm())
        .max(res.zone().mm());
    let trims: Vec<(Surface, Curve2)> = e
        .uses()
        .flatten()
        .filter_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, .. } => Some((u.face().surface().clone(), curve.clone())),
            UseGeom::Point(_) => None,
        })
        .collect();
    // the sharp readings of the piece over `over`; `None` where it cannot be cut
    let sharp = |over: Extent1d, budget: &mut Budget| -> Result<Option<Vec<f64>>, InsertError> {
        stop.check().map_err(|_| InsertError::Stopped)?;
        let Ok(piece) = c.trimmed(over) else {
            return Ok(None);
        };
        let mut on = Vec::with_capacity(trims.len());
        for (s, t) in &trims {
            match t.restrict(over) {
                Ok(Curve2::Nurbs(n)) => on.push((s, n)),
                Ok(_) => {}
                Err(_) => return Ok(None),
            }
        }
        let on: Vec<_> = on.iter().map(|(s, n)| (*s, &**n)).collect();
        match scx_check::sharp_places(&piece, &on, budget, stop) {
            Ok(at) => Ok(Some(at)),
            Err(scx_check::CheckError::Exhausted { limit }) => {
                Err(InsertError::Exhausted(scx_num::budget::Exhausted { limit }))
            }
            Err(_) => Err(InsertError::Stopped),
        }
    };
    let Some(at) = sharp(whole, budget)? else {
        return Ok(());
    };
    let [Some(&first), Some(&last)] = [at.first(), at.last()] else {
        return Ok(());
    };
    let (lo, hi) = (whole.min(), whole.max());
    let mut way = 1.0;
    for _ in 0..TURN_HALVINGS {
        way *= 0.5;
        let (a, b) = (first - way * (first - lo), last + way * (hi - last));
        let mut parts = Vec::with_capacity(3);
        for (x, y) in [(lo, a), (a, b), (b, hi)] {
            // a turn at the crease's end leaves nothing beyond it
            if x == y {
                continue;
            }
            let Some(over) = Extent1d::new(x, y) else {
                return Ok(());
            };
            parts.push((over, scx_curve::ParamShift::NONE));
        }
        let long = |o: &Extent1d| {
            let p = |t| Curve::Nurbs(Arc::clone(&c)).point(t);
            (p(o.max()) - p(o.min())).length() > least
        };
        if !parts.iter().all(|p| long(&p.0)) {
            return Ok(());
        }
        let mut clear = true;
        for (over, _) in &parts {
            clear = clear && sharp(*over, budget)?.is_some_and(|at| at.is_empty());
        }
        if clear {
            return draft
                .split_edge_into(edge, &parts)
                .map(|_| ())
                .map_err(|_| InsertError::Rib { vertex });
        }
    }
    Ok(())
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
    let edge = face.lead();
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
    // a crease across the seam whose rib dips back across the plane ([`Dip`])
    let dip = seam.filter(|(c, _)| c.dip.is_some());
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
        rail_record(face, r).map_err(|_| InsertError::Unbounded { edge, face: r.face })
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
    // the rib from rail 0's vertex (or a crease across the seam) towards rail 1: whether it
    // runs so, and its parameter at a point on it
    let rs = rib0.curve.point(rib0.over.min());
    let rib_fw =
        (rs - r0.curve.point(o0.min())).length() <= (rs - r1.curve.point(r1.over.min())).length();
    let on_rib = |p: Point3, budget: &mut Budget| -> Result<f64, InsertError> {
        let scx_curve::Inversion::Inside(on) = rib0
            .curve
            .invert_within(p, Some(&rib0.over), budget, stop)
            .map_err(|e| curve_miss(e, || trim.clone()))?
        else {
            return Err(trim.clone());
        };
        if (rib0.curve.point(on.at) - p).length() > reach {
            return Err(trim.clone());
        }
        Ok(on.at)
    };
    // rail 1 on its support, and the rib's span and its vertex towards rail 1 (none where the
    // round's part past a far crease takes the rib)
    let (rail1, rib_span) = if let Some((c, n)) = far {
        let (Some(fr), Some(ids)) = (&c.far, &n.far) else {
            return Err(trim.clone());
        };
        let one = far_wall(draft, wall, edge, v0, r1, fr, ids, bound1.as_ref())?;
        (vec![one], None)
    } else if let Some((c, n)) = dip {
        // the rib kept between the two creases' meetings on it, rail 1 between the dip's
        // ends, its support cut by the plane's conic as for a far crease
        let (Some(s), Some(d), Some(ids)) = (&c.seam, &c.dip, &n.dip) else {
            return Err(trim.clone());
        };
        let one = far_wall(draft, wall, edge, v0, r1, &d.far, &ids.far, bound1.as_ref())?;
        let (a, b) = (on_rib(s.at, budget)?, on_rib(d.at, budget)?);
        let over = if rib_fw {
            Extent1d::new(a, b)
        } else {
            Extent1d::new(b, a)
        };
        (vec![one], Some((over.ok_or_else(|| trim.clone())?, ids.at)))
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
        let over = match seam.and_then(|(c, _)| c.seam.as_ref()) {
            None => rib0.over,
            Some(s) => {
                let on = on_rib(s.at, budget)?;
                let (a, b) = if rib_fw {
                    (on, rib0.over.max())
                } else {
                    (rib0.over.min(), on)
                };
                Extent1d::new(a, b).ok_or_else(|| trim.clone())?
            }
        };
        (rail1, Some((over, at1)))
    };
    let rib = match rib_span {
        Some((over, at1)) => {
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
            Some((rib, over, rib_fw))
        }
        None => None,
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
            match dip.and_then(|(c, n)| c.dip.as_ref().zip(n.dip.as_ref())) {
                // the dip's second piece from the rib to rail 1, rail 1 back, its first piece
                // from rail 1 back to the rib
                Some((d, ids)) => {
                    let [p0, p1] = d.pieces.as_slice() else {
                        return Err(InsertError::Loop { face: top });
                    };
                    let from_rib = |rail_end: bool| {
                        if rail_end {
                            Sense::Forward
                        } else {
                            Sense::Reversed
                        }
                    };
                    uses.push(piece_use(p1, ids.far.pieces[1], from_rib(d.rail_end[1]))?);
                    rail1_back(&mut uses);
                    uses.push(piece_use(
                        p0,
                        ids.far.pieces[0],
                        from_rib(d.rail_end[0]).reversed(),
                    )?);
                }
                None => rail1_back(&mut uses),
            }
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
    if !crate::insert::fit_loop(&mut uses, 0, surface) {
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
    let mut pool: BTreeMap<(usize, usize), EdgeUse> = rec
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
    while let Some((key, first)) = pool.pop_first() {
        let [start, mut at] = ends_of(draft, &first).ok_or_else(|| lost.clone())?;
        let mut lp = vec![first];
        let mut after = Some(key);
        loop {
            // the next kept use of the same loop
            if let Some(succ) = after.and_then(next_of) {
                if succ == key {
                    break;
                }
                if let Some(u) = pool.remove(&succ) {
                    at = ends_of(draft, &u).ok_or_else(|| lost.clone())?[1];
                    lp.push(u);
                    after = Some(succ);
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
            let (x, u) = pool
                .iter()
                .find(|(_, u)| ends_of(draft, u).is_some_and(|e| e[0] == at))
                .map(|(x, _)| *x)
                .and_then(|x| pool.remove_entry(&x))
                .ok_or_else(|| lost.clone())?;
            at = ends_of(draft, &u).ok_or_else(|| lost.clone())?[1];
            lp.push(u);
            after = Some(x);
        }
        // on a periodic support (a rod's wall, row PF6104) the rail's pieces are moved by
        // the period to follow the face's own uses, from the loop's first
        if !crate::insert::fit_loop(&mut lp, 0, &rec.surface) {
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
                fitted &= crate::insert::fit_loop(&mut l.uses, k, &surface);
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
    let arc = |id: EdgeId, a: &CutArc| {
        let mut u = EdgeUse::new(id, a.sense.reversed(), pc(&a.on_wall, a.over));
        u.bound.clone_from(&a.wall_bound);
        u
    };
    let [a0, a1] = &fr.arcs;
    let news = [arc(ids.arcs[0], a0), rail, arc(ids.arcs[1], a1)];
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
                fitted &= crate::insert::fit_loop(&mut l.uses, k, &surface);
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
    dip: Option<DipIds>,
}

/// A [`Dip`]'s parts in the draft: its vertex on the rib, its pieces, rail 1's vertices, the
/// conic's edges and the seam's split as for a [`Far`] crease ([`FarIds`]), and its own
/// planar face.
struct DipIds {
    at: VertexId,
    far: FarIds,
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
            let (chain4, ids) = far_chain(draft, &c.pieces, fr, fr.from_rail, by_end, v0)?;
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
        let dip = match &c.dip {
            Some(d) => Some(dip_face(draft, c.face, d, v0)?),
            None => None,
        };
        out.push(Notch {
            creases: chain.iter().map(|x| (x.0, x.1)).collect(),
            ends: by_end,
            at,
            middle,
            far,
            dip,
        });
    }
    Ok(out)
}

/// A [`Far`] crease's chain on the cut face, from its first end on rail 0 to its second:
/// piece 0 to rail 1, the conic to the seam of rail 1's support and on to piece 1's end, and
/// piece 1 back to rail 0; the seam split where the plane crosses it, its piece from the
/// edge's vertex `v0` the one that goes. A [`Dip`]'s is the same chain from its vertex on the
/// rib and back to it (`by_end` that vertex twice). `from_start`: whether each piece's branch
/// starts at its end in `by_end`.
fn far_chain(
    draft: &mut Draft,
    pieces: &[Piece],
    fr: &Far,
    from_start: [bool; 2],
    by_end: [VertexId; 2],
    v0: VertexId,
) -> Result<(Vec<ChainPiece>, FarIds), ()> {
    let [p0, p1] = pieces else {
        return Err(());
    };
    let [a0, a1] = &fr.arcs;
    let [r0, r1] = [(a0, false), (a1, true)].map(|(a, last)| {
        draft
            .add_vertex(scx_brep::VertexRecord::new(a.curve.point(a.end(last))))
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
    let first = piece(true, p0, by_end[0], rail[0], from_start[0])?;
    let second = piece(false, p1, by_end[1], rail[1], from_start[1])?;
    // the section between, from piece 0's end through the seam to piece 1's
    let mut arc = |a: &CutArc, [from, to]: [VertexId; 2]| {
        let ends = match a.sense {
            Sense::Forward => [from, to],
            Sense::Reversed => [to, from],
        };
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: a.curve.clone(),
                interval: a.over,
            },
            ends,
        );
        g.accuracy.clone_from(&a.accuracy);
        draft.add_edge(g).map_err(|_| ())
    };
    let arcs = [arc(a0, [rail[0], seam_at])?, arc(a1, [seam_at, rail[1]])?];
    let item = |id: EdgeId, a: &CutArc| -> ChainPiece {
        (id, a.sense, a.on_face.clone(), a.over, a.face_bound.clone())
    };
    let ids = FarIds {
        pieces: [first.0, second.0],
        rail,
        arcs,
        seam_at,
        lower,
    };
    let chain = vec![first, item(arcs[0], a0), item(arcs[1], a1), second];
    Ok((chain, ids))
}

/// A [`Dip`]'s planar face on the cut face's plane (its surface and sides): one loop, the
/// dip's first piece from its vertex on the rib to rail 1, the conic through rail 1's
/// support's seam ([`far_chain`]) and its second piece back.
fn dip_face(draft: &mut Draft, cut: FaceId, d: &Dip, v0: VertexId) -> Result<DipIds, ()> {
    let at = draft
        .add_vertex(scx_brep::VertexRecord::new(d.at))
        .map_err(|_| ())?;
    let (chain, far) = far_chain(draft, &d.pieces, &d.far, d.rail_end, [at, at], v0)?;
    let mut uses: Vec<EdgeUse> = chain
        .into_iter()
        .map(|(id, sense, curve, interval, bound)| {
            let mut u = EdgeUse::new(id, sense, UseGeom::Pcurve { curve, interval });
            u.bound = bound;
            u
        })
        .collect();
    let rec = draft.face(cut).ok_or(())?.record().clone();
    crate::insert::turn_outer(&mut uses, &rec.surface, cut).map_err(|_| ())?;
    let face = draft
        .add_face(FaceRecord::new(
            rec.surface,
            rec.sides,
            vec![LoopRecord::new(uses)],
        ))
        .map_err(|_| ())?;
    draft.derive(face, Origin::Face(cut)).map_err(|_| ())?;
    Ok(DipIds { at, far })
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
    (face, face_acc): (&Surface, scx_num::units::Accuracy),
    plane: &scx_surface::Plane,
    fbox: &Extent2d,
    ends: [(Point3, f64, bool); 2],
    reach: f64,
    res: scx_num::units::Resolution,
    refused: impl Fn() -> InsertError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Far, InsertError> {
    use core::f64::consts::TAU;
    let wall = body.face(r1.face).ok_or_else(&refused)?;
    if matches!(wall.surface(), Surface::Nurbs(_)) || matches!(face, Surface::Nurbs(_)) {
        return net_cut(
            wall,
            r1,
            (face, face_acc),
            fbox,
            ends,
            reach,
            res,
            refused,
            budget,
            cx,
        );
    }
    let stop = cx.stop;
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
    // the support's seam, a line, where it crosses the plane: the one edge of it that does
    let n = Vec3::from(plane.frame().z());
    let o = plane.frame().origin();
    let crossed: Vec<_> = seams_of(wall, budget, stop)?
        .into_iter()
        .filter_map(|s| {
            let Curve::Line(_) = s.curve else { return None };
            let a = s.curve.point(s.interval.min());
            let b = s.curve.point(s.interval.max());
            // the line's point is affine in its parameter: the crossing's parameter in closed form
            let k = n.dot(o - a) / n.dot(b - a);
            let inside = 0.0 < k && k < 1.0;
            inside.then(|| (s.id, s.interval.min() + k * s.interval.length(), s.curve))
        })
        .collect();
    let [(seam, seam_t, line)] = crossed.as_slice() else {
        return Err(refused());
    };
    let (seam, seam_t) = (*seam, *seam_t);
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
    let part = |over: Extent1d| -> Option<CutArc> {
        let pc = |s: &Surface| scx_surface::pcurve_of(&arc, s, over, res).ok();
        Some(CutArc {
            on_face: pc(face)?,
            on_wall: pc(wall.surface())?,
            curve: arc.clone(),
            over,
            sense: Sense::Forward,
            accuracy: None,
            face_bound: None,
            wall_bound: None,
        })
    };
    let [first, second] = over.map(part);
    Ok(Far {
        rail_t: [s0, s1],
        from_rail: [f0, f1],
        arcs: [first.ok_or_else(&refused)?, second.ok_or_else(&refused)?],
        seam,
        seam_t,
        crossing: x,
    })
}

/// An edge of a wall's seam ([`seams_of`]).
struct WallSeam {
    id: EdgeId,
    curve: Curve,
    interval: Extent1d,
    /// Its uses' curves in the wall's parameters, over its own: at the turn's start, and one turn
    /// on.
    uses: [Curve2; 2],
}

/// The edges of `wall`'s seam: those its loops use twice, once at each side of the turn it closes
/// over. An edge used twice in one place of the wall (a cut into the face) is none. The uses are
/// read once, each charged. None on a wall that is neither a cylinder nor a net closed on itself.
///
/// # Errors
///
/// A spent budget or a stop.
fn seams_of(
    wall: scx_brep::Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<WallSeam>, InsertError> {
    let (axis, turn) = match wall.surface() {
        // a length: the circle's
        Surface::Cylinder(c) => match c.domain().u.period() {
            Some(period) => (ParamAxis::U, period),
            None => return Ok(Vec::new()),
        },
        Surface::Nurbs(n) => match crate::unroll::closed_axis(n) {
            Some(closed) => closed,
            None => return Ok(Vec::new()),
        },
        _ => return Ok(Vec::new()),
    };
    let mut used: BTreeMap<EdgeId, Vec<_>> = BTreeMap::new();
    for u in wall.uses() {
        budget.charge(1)?;
        stop.check()?;
        used.entry(u.record().edge).or_default().push(u);
    }
    let mut out = Vec::new();
    for (id, uses) in used {
        let [a, b] = uses.as_slice() else { continue };
        let (UseGeom::Pcurve { curve: p, .. }, UseGeom::Pcurve { curve: q, .. }) =
            (a.geom(), b.geom())
        else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = a.edge().shape().clone() else {
            continue;
        };
        let u = |c: &Curve2| along(axis, c.point(interval.mid()));
        let apart = u(q) - u(p);
        if (apart.abs() / turn).round() == 1.0 {
            let uses = if apart > 0.0 { [p, q] } else { [q, p] };
            out.push(WallSeam {
                id,
                curve,
                interval,
                uses: uses.map(Clone::clone),
            });
        }
    }
    Ok(out)
}

/// The parameter of `uv` along `axis`.
fn along(axis: ParamAxis, uv: Point2) -> f64 {
    match axis {
        ParamAxis::U => uv.x,
        ParamAxis::V => uv.y,
    }
}

/// The stretches of `curve` over `over` that come within `reach` of `p`, in order: every one, each
/// widened by at most `reach` where its pieces' balls do not decide. Two passes by `p` with the
/// curve proved away from it between them are two.
///
/// `None` where the stretches are not told apart at `reach`: a piece has no enclosure, or one that is
/// not proved away from `p` cannot be cut to a ball within `reach`. The ball of a single point is the
/// rounding of its coordinates, which no cut takes away: where it is over half of `reach` the search
/// ends at once (from about `1e10` mm from the origin at `1e-5` mm). So it does after [`PIECES`]
/// pieces, and at one with no parameter between its ends.
///
/// # Errors
///
/// A spent budget or a stop.
fn stretches_near(
    curve: &Curve,
    over: Extent1d,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Extent1d>>, InsertError> {
    let mut out: Vec<[f64; 2]> = Vec::new();
    let mut left = vec![[over.min(), over.max()]];
    let mut pieces = 0;
    while let Some([a, b]) = left.pop() {
        budget.charge(1)?;
        stop.check()?;
        pieces += 1;
        if pieces > PIECES {
            return Ok(None);
        }
        let Some((centre, radius)) = curve.piece_ball(a, b) else {
            return Ok(None);
        };
        if (centre - p).length() > reach + radius {
            continue;
        }
        let mid = 0.5 * (a + b);
        // a NaN is no ball within reach
        let within = radius <= reach;
        if !within {
            let floor = curve.piece_ball(mid, mid).map(|(_, r)| r);
            let can = a < mid && mid < b && floor.is_some_and(|r| r <= 0.5 * reach);
            if !can {
                return Ok(None);
            }
            left.extend([[mid, b], [a, mid]]);
            continue;
        }
        match out.last_mut() {
            Some(last) if last[1] == a => last[1] = b,
            _ => out.push([a, b]),
        }
    }
    Ok(out.into_iter().map(|[a, b]| Extent1d::new(a, b)).collect())
}

/// The most pieces [`stretches_near`] reads of one curve: a limit on its work, not a tolerance. A
/// curve that passes the point once is halved down to `reach`, two pieces a halving and a few at the
/// end: under 100 for a metre at `1e-5` mm.
const PIECES: usize = 4096;

/// A branch of a wall's section: its curve, its curve in the wall's parameters and the bound its
/// certificate states.
struct WallArc<'a> {
    curve: Curve,
    over: Extent1d,
    on_wall: &'a Curve2,
    own: f64,
}

/// Where the wall's section `arcs` meets rail 1's end: `p`, at `uv` in the wall's parameters on the
/// rail's own curve there. The arc and its parameter, where one stretch of one arc comes within
/// `reach` (and the arc's bound) of `p` and is there at the rail's own place of the wall: a way on
/// the wall no longer than the two reaches joins them ([`Surface::within_reach`]). `None` where a
/// second stretch comes as near, of another arc or the same one, whatever their order, and where
/// the one that does is on another sheet of the wall.
///
/// # Errors
///
/// `refused` where the inversion fails; a spent budget or a stop.
fn meets_rail(
    wall: &Surface,
    (p, uv): (Point3, Point2),
    arcs: &[WallArc<'_>],
    reach: f64,
    refused: impl Fn() -> InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(usize, f64)>, InsertError> {
    let mut found = None;
    for (k, a) in arcs.iter().enumerate() {
        let Some(near) = stretches_near(&a.curve, a.over, p, reach + a.own, budget, stop)? else {
            return Ok(None);
        };
        for over in near {
            if found.replace((k, a, over)).is_some() {
                return Ok(None);
            }
        }
    }
    let Some((k, a, over)) = found else {
        return Ok(None);
    };
    let foot = a
        .curve
        .invert_within(p, Some(&over), budget, stop)
        .map_err(|e| curve_miss(e, refused))?;
    let foot = foot.foot();
    let within = reach + a.own;
    // a NaN is no incidence
    let on =
        foot.distance <= within && wall.within_reach(uv, a.on_wall.point(foot.at), 2.0 * within);
    Ok(on.then_some((k, foot.at)))
}

/// Whether the wall's section from piece 0's end to piece 1's and rail 1's part past the plane,
/// from piece 1's end back to piece 0's, close without going round the wall: the two bound a part of
/// it, which goes with the round. `rail` and `arcs` are what each moves along the wall's turn, in
/// all, on curves that do not jump there, so a wall or a section that turns back on itself is read
/// as any other.
fn bound_a_part(rail: f64, arcs: f64, turn: f64) -> bool {
    // a NaN bounds nothing
    (rail + arcs).abs() < 0.5 * turn
}

/// [`far_cut`] where rail 1's support is a net that closes on itself, or the cut face a net (row
/// `PF6205`): the plane's section of the wall as it stands, traced by the general intersector over
/// one turn. That ends at the wall's seam, so the section does too: from piece 0's end one arc runs to the net's end on one side of the seam,
/// and from its end on the other side one runs on to piece 1's. Both carry their branch's
/// certificate. Each end is on the one branch that passes it, at the rail's own place of the wall
/// ([`meets_rail`]); the two arcs meet the seam in one point within the approximation tolerance,
/// found on the seam's own curve whatever kind it is, at both its uses' places of the wall; and with
/// rail 1's part past the plane they bound a part of the wall ([`bound_a_part`]).
///
/// # Errors
///
/// `refused` where an end is on no branch or could be on two, no such pair of arcs is found, or the
/// seam is not met between its ends or could be met in two places; a spent budget or a stop.
#[expect(
    clippy::too_many_arguments,
    reason = "the parts of one cut, each read once"
)]
fn net_cut(
    wall: scx_brep::Face<'_>,
    r1: &FaceRail,
    (face, face_acc): (&Surface, scx_num::units::Accuracy),
    fbox: &Extent2d,
    ends: [(Point3, f64, bool); 2],
    reach: f64,
    res: scx_num::units::Resolution,
    refused: impl Fn() -> InsertError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Far, InsertError> {
    let own = wall.uv_box().ok_or_else(&refused)?;
    let seams = seams_of(wall, budget, cx.stop)?;
    // the wall over one turn: a face whose loops stray over a net's seam has a box past it
    let (axis, turn) = match wall.surface() {
        Surface::Nurbs(net) => {
            let (axis, _) = crate::unroll::closed_axis(net).ok_or_else(&refused)?;
            (axis, net.knot_vector(axis).domain())
        }
        // cut by a net: the turn between its seam's two uses, as they are recorded
        Surface::Cylinder(_) => {
            let seam = seams.first().ok_or_else(&refused)?;
            let [lo, hi] = seam.uses.each_ref().map(|c| c.point(seam.interval.mid()).x);
            (ParamAxis::U, Extent1d::new(lo, hi).ok_or_else(&refused)?)
        }
        _ => return Err(refused()),
    };
    let over = |a: ParamAxis, e: Extent1d| if a == axis { turn } else { e };
    let wbox = Extent2d::from_intervals(
        over(ParamAxis::U, own.x_interval()),
        over(ParamAxis::V, own.y_interval()),
    );
    let floor = scx_num::units::Accuracy::new(res.zone()).ok_or_else(&refused)?;
    let traced = scx_ssi::general::intersect(
        wall.surface(),
        &wbox,
        face,
        fbox,
        [wall.accuracy().unwrap_or(floor), face_acc],
        res,
        res.approx(),
        budget,
        cx.stop,
    )
    .map_err(|e| trace_miss(e, &refused))?;
    for owed in traced.debts() {
        cx.scratch.rest_on(owed);
    }
    // where each end is: the branch it is on and its parameter there
    let arcs: Vec<WallArc<'_>> = traced
        .branches
        .iter()
        .map(|b| WallArc {
            curve: Curve::Nurbs(Arc::clone(&b.curve)),
            over: b.curve.domain(),
            on_wall: &b.pcurves[0],
            own: b.certificate.curve.cert(Reads::NONE).bound.mm(),
        })
        .collect();
    let mut at = [(0, 0.0); 2];
    for (slot, (p, s, _)) in at.iter_mut().zip(ends) {
        // rail 1's place there, taken into the turn
        let uv = r1.on_support.point(s);
        let u = turn.min() + (along(axis, uv) - turn.min()).rem_euclid(turn.length());
        let uv = match axis {
            ParamAxis::U => Point2::new(u, uv.y),
            ParamAxis::V => Point2::new(uv.x, u),
        };
        *slot = meets_rail(
            wall.surface(),
            (p, uv),
            &arcs,
            reach,
            &refused,
            budget,
            cx.stop,
        )?
        .ok_or_else(&refused)?;
    }
    // each arc runs from its end to where its branch ends on the net's seam, not over the other
    // piece's end: the side of the seam it is met from
    let side = |k: usize, t: f64| -> Option<bool> {
        let u = along(axis, arcs.get(k)?.on_wall.point(t));
        let near = 1e-9 * turn.length();
        if u <= turn.min() + near {
            Some(false)
        } else if u >= turn.max() - near {
            Some(true)
        } else {
            None
        }
    };
    let to_seam = |own: usize| -> Vec<(bool, f64, f64)> {
        let (Some(&(k, t)), Some(&(j, u))) = (at.get(own), at.get(1 - own)) else {
            return Vec::new();
        };
        let Some(d) = traced.branches.get(k).map(|b| b.curve.domain()) else {
            return Vec::new();
        };
        [d.min(), d.max()]
            .into_iter()
            .filter(|&e| j != k || (u - t) * (u - e) > 0.0)
            .filter_map(|e| side(k, e).map(|s| (s, t, e)))
            .collect()
    };
    let (from, on) = (to_seam(0), to_seam(1));
    let pairs: Vec<_> = from
        .iter()
        .flat_map(|a| on.iter().map(move |b| (*a, *b)))
        .filter(|(a, b)| a.0 != b.0)
        .collect();
    let [((high, t0, e0), (_, t1, e1))] = pairs[..] else {
        return Err(refused());
    };
    // an end's place in space and on the wall
    let point = |own: usize, t: f64| -> Option<(Point3, Point2)> {
        let a = arcs.get(at.get(own)?.0)?;
        Some((a.curve.point(t), a.on_wall.point(t)))
    };
    let (x, on_first) = point(0, e0).ok_or_else(&refused)?;
    let (y, on_second) = point(1, e1).ok_or_else(&refused)?;
    let one = (x - y).length() <= res.approx().mm();
    if !one {
        return Err(refused());
    }
    // the seam's edge there, the one that passes it, once
    let mut passing = Vec::new();
    for s in &seams {
        let near = stretches_near(&s.curve, s.interval, x, reach, budget, cx.stop)?;
        passing.extend(near.ok_or_else(&refused)?.into_iter().map(|over| (s, over)));
    }
    let [(seam, near)] = passing.as_slice() else {
        return Err(refused());
    };
    let on_seam = seam
        .curve
        .invert_within(x, Some(near), budget, cx.stop)
        .map_err(|e| curve_miss(e, &refused))?;
    let on_seam = on_seam.foot();
    let inside = on_seam.distance <= reach
        && seam.interval.min() < on_seam.at
        && on_seam.at < seam.interval.max();
    if !inside {
        return Err(refused());
    }
    // and each arc ends at that edge's use on its own side of the turn
    let [low_use, high_use] = seam.uses.each_ref().map(|c| c.point(on_seam.at));
    let own_uses = if high {
        [high_use, low_use]
    } else {
        [low_use, high_use]
    };
    let slack = 2.0 * (reach + res.approx().mm());
    let met = (own_uses.into_iter().zip([on_first, on_second]))
        .all(|(u, a)| wall.surface().within_reach(u, a, slack));
    if !met {
        return Err(refused());
    }
    // the wall's part between the plane and the round is bounded by the arcs and by rail 1's part
    // past the plane, from piece 1's end over the rail's start to piece 0's
    let [(_, s0, f0), (_, s1, f1)] = ends;
    let on_rail = |t: f64| along(axis, r1.on_support.point(t));
    let gone = (on_rail(r1.over.max()) - on_rail(s1)) + (on_rail(s0) - on_rail(r1.over.min()));
    let on_arc = |own: usize, t: f64| point(own, t).map(|(_, uv)| along(axis, uv));
    let ran = |own: usize, from: f64, to: f64| Some(on_arc(own, to)? - on_arc(own, from)?);
    let cut = ran(0, t0, e0)
        .zip(ran(1, e1, t1))
        .map(|(a, b)| a + b)
        .ok_or_else(&refused)?;
    if !bound_a_part(gone, cut, turn.length()) {
        return Err(refused());
    }
    let arc = |own: usize, t: f64, e: f64, to_seam: bool| -> Option<CutArc> {
        let (k, _) = at.get(own)?;
        let b = traced.branches.get(*k)?;
        let stated = b.certificate.curve.cert(Reads::NONE);
        let within = |k: usize| match b.certificate.on_surface.get(k) {
            Some(scx_ssi::general::OnSurface::Within(w)) => w.mm(),
            _ => 0.0,
        };
        // kept inside the tolerance too, as a crease's are ([`creases`])
        let bound = |k: usize| crate::insert::use_bound(Some(within(k) * (1.0 + f64::EPSILON)));
        Some(CutArc {
            curve: Curve::Nurbs(Arc::clone(&b.curve)),
            over: Extent1d::new(t.min(e), t.max(e))?,
            sense: if (t < e) == to_seam {
                Sense::Forward
            } else {
                Sense::Reversed
            },
            on_face: b.pcurves[1].clone(),
            on_wall: b.pcurves[0].clone(),
            accuracy: scx_num::units::Accuracy::new(stated.bound).map(|acc| {
                Arc::new(Recorded {
                    acc,
                    basis: Basis::Certified(stated),
                })
            }),
            face_bound: bound(1).ok()?,
            wall_bound: bound(0).ok()?,
        })
    };
    Ok(Far {
        rail_t: [s0, s1],
        from_rail: [f0, f1],
        arcs: [
            arc(0, t0, e0, true).ok_or_else(&refused)?,
            arc(1, t1, e1, false).ok_or_else(&refused)?,
        ],
        seam: seam.id,
        seam_t: on_seam.at,
        crossing: x,
    })
}

/// A gap search's bracket: a spent budget and a stop kept as the op's own, a bracket floating
/// point cannot cut finer read as it stands (it decides nothing where it straddles), any other
/// failure the caller's refusal.
fn gap_or(
    r: Result<scx_surface::Bracket, scx_surface::GapError>,
    miss: impl FnOnce() -> InsertError,
) -> Result<scx_surface::Bracket, InsertError> {
    use scx_surface::{GapError, Short};
    match r {
        Ok(b)
        | Err(GapError::Undecided {
            reached: b,
            why: Short::Precision,
        }) => Ok(b),
        Err(GapError::Undecided {
            why: Short::Exhausted(x),
            ..
        }) => Err(InsertError::Exhausted(x)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(InsertError::Stopped),
        Err(_) => Err(miss()),
    }
}

/// Asks that a [`Dip`]'s crescent is a face at the resolution (review 1221zzSK's release
/// condition): its vertex on the rib (`at`) and the conic's on the support's seam each stand
/// from the other side's edges past `apart` (the reach scx-check reads at its vertices and
/// edges and both points' error), decided on the constructed curves (the conic over both
/// spans, each piece over its branch). Near the upper transition it does not: the crescent
/// narrows to nothing much faster than its rail interval does (1.5e-5 mm at lean 30.3, 5.4e-7
/// at 30.31, rb 0.49).
///
/// # Errors
///
/// `refused` where a separation is not proved; a spent budget or a stop.
fn stands_apart(
    pieces: &[Piece],
    at: Point3,
    cut: &Far,
    apart: f64,
    refused: impl Fn() -> InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    use scx_surface::{Aim, point_curve_gap};
    let ask = Aim::Against(apart);
    let mut clear = |p: Point3, c: &Curve, over: &Extent1d| {
        let off = gap_or(point_curve_gap(p, c, over, ask, budget, stop), &refused)?;
        if off.exceeds(apart) == Some(true) {
            Ok(())
        } else {
            Err(refused())
        }
    };
    for a in &cut.arcs {
        clear(at, &a.curve, &a.over)?;
    }
    for p in pieces {
        let d = p.branch.curve.domain();
        let over = Extent1d::new(d.min(), d.max()).ok_or_else(&refused)?;
        clear(
            cut.crossing,
            &Curve::Nurbs(Arc::clone(&p.branch.curve)),
            &over,
        )?;
    }
    Ok(())
}

/// A branch of a crease's trace: its index, its two ends, and whether each lies on the net's
/// end (the round's seam).
type End = (usize, [Point3; 2], [bool; 2]);

/// Reads a piece's end `q` of branch `k` on a rail: the rail's parameter there and another
/// (the shared edge's, on rail 0), or the refusal where it is not on the rail.
type OnRail<'a> = dyn Fn(Point3, usize, &mut Budget) -> Result<(f64, f64), InsertError> + 'a;

/// Two pieces of a crease across the round's seam, each from a rail to the net's end
/// ([`creases`]): their branches (the first on the seam's side at the net's `u` min), the
/// rail's parameter at each end on it (rising) and the other parameter `on` read there (the
/// shared edge's on rail 0), whether that end is the branch's end, the point there, and where
/// the pieces meet on the seam.
struct SeamPair {
    branches: [usize; 2],
    rail_t: [f64; 2],
    edge_t: [f64; 2],
    rail_end: [bool; 2],
    on_rail: [Point3; 2],
    at: Point3,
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
    /// Where the rib at the round's seam dips back across the cut face's plane ([`Dip`]): the
    /// crease's part from rail 1 back to it across the seam.
    dip: Option<Dip>,
    /// The cut face's net continued over what the sheet covers, where it is a planar one
    /// ([`CutFace`]): the face's surface from here on.
    grown: Option<Surface>,
}

/// The sides of a cut face, read off the plane it lies on.
struct Sides {
    plane: scx_surface::Plane,
    /// How far the surface the round is cut by is from the plane at most, wherever it is cut: past
    /// the face too, where a net flat over the face may bow. Nothing for a plane.
    off: f64,
}

impl Sides {
    /// Those of `surface`, cut over `over`, by `plane`. `None` where its distance from the plane is
    /// not bounded there.
    fn of_net(surface: &Surface, over: &Extent2d, plane: scx_surface::Plane) -> Option<Self> {
        let Surface::Nurbs(net) = surface else {
            return None;
        };
        let (o, z) = (plane.frame().origin(), Vec3::from(plane.frame().z()));
        let hulls = scx_surface::rim_plane::hulls_in_domain(net, over)?;
        let past = |s: f64| scx_surface::rim_plane::past_hulls(&hulls, o, z, s);
        let off = past(1.0)?.max(past(-1.0)?);
        Some(Self { plane, off })
    }

    /// Whether the point known as `x` to within `err` is above the surface, along the plane's
    /// normal: its height over the plane, rounding enclosed, past both allowances. `None` where it
    /// is not, and the side is in doubt.
    fn above(&self, x: Point3, err: f64) -> Option<bool> {
        use scx_num::interval::Ivl;
        let (o, z) = (
            self.plane.frame().origin(),
            Vec3::from(self.plane.frame().z()),
        );
        let part = |x: f64, o: f64, z: f64| (Ivl::from(x) - Ivl::from(o)) * Ivl::from(z);
        let square = |z: f64| Ivl::from(z) * Ivl::from(z);
        let length = (square(z.x) + square(z.y) + square(z.z)).sqrt();
        let height = (part(x.x, o.x, z.x) + part(x.y, o.y, z.y) + part(x.z, o.z, z.z)) / length;
        let most = (Ivl::from(self.off) + Ivl::from(err)).hi;
        // a NaN is no side
        if height.lo > most {
            Some(true)
        } else if height.hi < -most {
            Some(false)
        } else {
            None
        }
    }
}

/// A face the round is cut by, as [`creases`] cuts it.
struct CutFace {
    /// The plane it lies on, a planar net's proved within the resolution over the face
    /// ([`crate::flat::proved_plane`]), and how far what it is cut by is from it. It tells the sides
    /// of the cut alone; a net is cut, and stays, the net it is.
    sides: Option<Sides>,
    /// The parameters it is cut over: past the face, over all the sheet covers, where it is
    /// planar.
    over: Extent2d,
    /// A planar net continued over them, on the same parameters.
    grown: Option<Surface>,
}

impl CutFace {
    /// `f`, whose box is `fbox`, for a sheet in `sbox`.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn of(
        body: &Brep,
        f: scx_brep::Face<'_>,
        fbox: Extent2d,
        sbox: &scx_num::extent3d::Extent3d,
        res: scx_num::units::Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let own = Self {
            sides: None,
            over: fbox,
            grown: None,
        };
        if let Surface::Plane(p) = f.surface() {
            let [u, v] = p.foot_over(sbox, 0.0);
            let all = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi);
            return Ok(Self {
                sides: Some(Sides {
                    plane: *p,
                    off: 0.0,
                }),
                over: all.map_or(fbox, |b| fbox.union(b)),
                grown: None,
            });
        }
        let (Surface::Nurbs(_), Some(b), Some(acc)) = (
            f.surface(),
            f.bounding_box(),
            scx_num::units::Accuracy::new(res.zone()),
        ) else {
            return Ok(own);
        };
        // perf: one recognition per net face beside a round that leaves its face
        let Some(plane) = crate::flat::proved_plane(body, f.id(), acc, budget, stop)? else {
            return Ok(own);
        };
        // as far as the sheet reaches past the face's own box
        let past = |lo: f64, hi: f64, a: f64, b: f64| (lo - a).max(b - hi).max(0.0);
        let (l, h, a, c) = (b.min(), b.max(), sbox.min(), sbox.max());
        let far = Vec3::new(
            past(l.x, h.x, a.x, c.x),
            past(l.y, h.y, a.y, c.y),
            past(l.z, h.z, a.z, c.z),
        );
        let over = scx_surface::grown_by(f.surface(), fbox, far.length()).union(fbox);
        // a net that does not go on past its end is cut over the face alone
        Ok(
            match scx_surface::extend_paid(f.surface(), over, budget, stop) {
                Err(scx_surface::SurfaceError::Exhausted(x)) => {
                    return Err(InsertError::Exhausted(x));
                }
                Err(scx_surface::SurfaceError::Stopped) => return Err(InsertError::Stopped),
                Ok(wide) => Self {
                    sides: Sides::of_net(&wide.surface, &over, plane),
                    over,
                    grown: Some(wide.surface),
                },
                Err(_) => Self {
                    sides: Sides::of_net(f.surface(), &fbox, plane),
                    ..own
                },
            },
        )
    }
}

/// The second crease of a cut across the round's seam where both rails run past the cut
/// face's plane but the rib at the seam dips back across it (row PF6104 topology iii, rb
/// 0.49 leans 29.87 to 30.31236): the plane cuts the round in two, a crease from rail 0 back
/// to it across the seam (the crease's own [`Seam`] pieces, the cut face growing by the
/// round's section) and this one, from rail 1 back to it across the seam, traced as two
/// pieces each from rail 1 to the net's end, meeting on the rib. The rib is kept between the
/// two meetings. Between the pieces' ends on rail 1 the plane cuts rail 1's support along
/// its conic ([`far_cut`]), which takes the place of rail 1's part past the plane on the
/// support and closes, with the two pieces, a planar face of its own on the plane: built only
/// where that crescent is a face at the resolution ([`stands_apart`]; near the upper
/// transition, from about lean 30.3023, it is not, and the round is refused).
struct Dip {
    /// The two pieces, the first on the seam's side at the net's `u` min.
    pieces: Vec<Piece>,
    /// The point on the rib where they meet.
    at: Point3,
    /// Whether each piece's end on rail 1 is its branch's end (else its start).
    rail_end: [bool; 2],
    /// The conic between the pieces' ends on rail 1, through rail 1's support's seam.
    far: Far,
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
    /// The section of rail 1's support by the plane: from piece 0's end to the support's seam,
    /// and on to piece 1's end.
    arcs: [CutArc; 2],
    /// Rail 1's support's seam and its parameter where the plane crosses it.
    seam: EdgeId,
    seam_t: f64,
    /// The seam's point there (the vertex the conic's spans meet at).
    crossing: Point3,
}

/// One arc of the plane's section of rail 1's support ([`Far`]), up to the support's seam or on
/// from it.
struct CutArc {
    curve: Curve,
    over: Extent1d,
    /// Whether it runs along its curve on the way from piece 0's end to piece 1's.
    sense: Sense,
    /// Its pcurves on the cut face's plane and on rail 1's support.
    on_face: Curve2,
    on_wall: Curve2,
    /// Its edge's record and its two uses': none where the section is a conic, which is exact.
    accuracy: Option<Arc<Recorded>>,
    face_bound: Option<Arc<Recorded>>,
    wall_bound: Option<Arc<Recorded>>,
}

impl CutArc {
    /// Its end nearer piece 0's along the chain, or the one farther on.
    fn end(&self, last: bool) -> f64 {
        if last == (self.sense == Sense::Forward) {
            self.over.max()
        } else {
            self.over.min()
        }
    }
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
/// ([`Far`]) nor four, two from rail 0 and two from rail 1 each to the net's end, meeting on
/// the rib in two places (the rib dipping back across the plane, row PF6104 topology iii:
/// [`Dip`]), those two places within their vertices' reach of each other, or the dip's
/// crescent not proved a face at the resolution ([`stands_apart`]).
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
    let (zone, proofs) = (res.zone().mm(), cx.settings.proofs);
    let (net, gap) = scx_surface::read_as(sf.surface(), &rbox, zone, proofs, budget, cx.stop)
        .map_err(|e| match e {
            scx_surface::SurfaceError::Exhausted(x) => InsertError::Exhausted(x),
            scx_surface::SurfaceError::Stopped => InsertError::Stopped,
            _ => not_exact(),
        })?;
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
        // section (row PF6104, a boss's round run past a rod's end), and so is a planar net,
        // itself continued (row PF6205); a curved face is cut over its own box, its surface not
        // continued
        let cut = CutFace::of(body, f, fbox, &sbox, res, budget, cx.stop)?;
        let (surface, fbox) = (cut.grown.as_ref().unwrap_or_else(|| f.surface()), cut.over);
        let floor = scx_num::units::Accuracy::new(res.zone()).ok_or_else(not_exact)?;
        let acc = [
            scx_num::units::Accuracy::new(scx_num::units::Length::from_mm(gap)).unwrap_or(floor),
            f.accuracy().unwrap_or(floor),
        ];
        let traced = scx_ssi::general::intersect(
            &net,
            &rbox,
            surface,
            &fbox,
            acc,
            res,
            res.approx(),
            budget,
            cx.stop,
        )
        .map_err(|e| trace_miss(e, not_exact))?;
        // what the tracing owes, a node's arm that was read among it: which branches there are, which
        // the edge's own certificate does not say (row PF8202)
        for owed in traced.debts() {
            cx.scratch.rest_on(owed);
        }
        if traced.branches.is_empty() {
            continue;
        }
        let ev = body.edge(edge).ok_or_else(not_exact)?;
        let EdgeShape::Curve { curve, interval } = ev.shape() else {
            return Err(not_exact());
        };
        let tol = res.approx().mm();
        // the records, as the Boolean's imprint keeps a traced branch's: on the edge its
        // certificate's distance from the net's crossing with the face (no bound to the exact
        // round's crossing, which the net's gap moves by more the flatter the two cross); on
        // each use its residual, the round's widened by the gap between the net and the round.
        // Where samples chose the net (Decided) they chose this branch too: the edge and its
        // use on the round take the face's basis. The cut face's residual reads neither
        let piece = |branch: &scx_ssi::general::Branch| -> Option<Piece> {
            let cert = &branch.certificate;
            let stated = cert.curve.cert(Reads::NONE);
            let accuracy = scx_num::units::Accuracy::new(stated.bound).map(|acc| {
                Arc::new(Recorded {
                    acc,
                    basis: face.sampled.unwrap_or(Basis::Certified(stated)),
                })
            });
            let within = |k: usize| match cert.on_surface.get(k) {
                Some(scx_ssi::general::OnSurface::Within(w)) => w.mm(),
                _ => 0.0,
            };
            // inside the tolerance too: the volume and the areas close only an edge with a record
            // (row PF7143)
            let residual = |w: f64| crate::insert::use_bound(Some(w * (1.0 + f64::EPSILON)));
            let round = within(0) + gap;
            let on_round = match face.sampled {
                Some(basis) => {
                    crate::insert::sampled_bound(Some(round * (1.0 + f64::EPSILON)), basis)
                }
                None => residual(round),
            };
            let (Ok(on_round), Ok(on_face)) = (on_round, residual(within(1))) else {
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
        // a crease across the round's seam traced as two pieces, each from a rail to the net's
        // end: the first on the seam's side at `u` min; `on` reads a piece's end on the rail
        let seam_pair = |a: &End,
                         b: &End,
                         on: &OnRail<'_>,
                         budget: &mut Budget|
         -> Result<SeamPair, InsertError> {
            let low = |e: &End| {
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
            let mut two = SeamPair {
                branches: [first.0, second.0],
                rail_t: [0.0; 2],
                edge_t: [0.0; 2],
                rail_end: [false; 2],
                on_rail: [Point3::new(0.0, 0.0, 0.0); 2],
                at: Point3::new(0.0, 0.0, 0.0),
            };
            let mut seam_at = [Point3::new(0.0, 0.0, 0.0); 2];
            for (k, e) in [first, second].into_iter().enumerate() {
                let s = usize::from(e.2[1]);
                let r = 1 - s;
                let (Some(q), Some(x)) = (e.1.get(r).copied(), e.1.get(s).copied()) else {
                    return Err(not_exact());
                };
                let (rt, et) = on(q, e.0, budget)?;
                if let (Some(a), Some(b), Some(c), Some(d), Some(p)) = (
                    two.rail_t.get_mut(k),
                    two.edge_t.get_mut(k),
                    two.rail_end.get_mut(k),
                    seam_at.get_mut(k),
                    two.on_rail.get_mut(k),
                ) {
                    (*a, *b, *c, *d, *p) = (rt, et, r == 1, x, q);
                }
            }
            // the two pieces meet on the seam, and run outwards from it along the rail
            let [x0, x1] = seam_at;
            if (x0 - x1).length() > tol || two.rail_t[0] >= two.rail_t[1] {
                return Err(not_exact());
            }
            two.at = x0;
            Ok(two)
        };
        let mut rail_t = [0.0; 2];
        let mut edge_t = [0.0; 2];
        let mut far = None;
        let mut dip = None;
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
                let two = seam_pair(a, b, &on_rail_edge, budget)?;
                (rail_t, edge_t) = (two.rail_t, two.edge_t);
                let pieces = two
                    .branches
                    .map(|k| traced.branches.get(k).and_then(&piece));
                (
                    pieces.into_iter().collect(),
                    Some(Seam {
                        at: two.at,
                        rail_end: two.rail_end,
                    }),
                )
            }
            // the rib at the round's seam dipping back across the plane both rails run past
            // (row PF6104 topology iii): two arcs across the seam, one from rail 0 back to it
            // (the crease's [`Seam`] pieces) and one from rail 1 back to it ([`Dip`]), each
            // traced as two from its rail to the net's end
            [_, _, _, _] if ends.iter().all(|e| e.2[0] != e.2[1]) => {
                let sides = cut.sides.as_ref().ok_or_else(not_exact)?;
                // each piece by its end off the seam: on rail 1 within the branch's bound and
                // the rail's gap to the net, else rail 0's (checked there)
                let (mut on0, mut on1) = (Vec::with_capacity(2), Vec::with_capacity(2));
                for e in &ends {
                    let own = own_of(e.0).ok_or_else(not_exact)?;
                    let q = e.1.get(1 - usize::from(e.2[1])).copied();
                    let q = q.ok_or_else(not_exact)?;
                    let near1 = match r1.curve.invert_within(q, Some(&r1.over), budget, cx.stop) {
                        // a NaN is no incidence
                        Ok(scx_curve::Inversion::Inside(r)) => {
                            (r1.curve.point(r.at) - q).length() <= rail1_acc + own
                        }
                        Ok(_) => false,
                        Err(x) => return Err(curve_miss(x, not_exact)),
                    };
                    if near1 { on1.push(*e) } else { on0.push(*e) }
                }
                let ([a, b], [c, d]) = (on0.as_slice(), on1.as_slice()) else {
                    return Err(not_exact());
                };
                let two = seam_pair(a, b, &on_rail_edge, budget)?;
                let on_rail1_end =
                    |q: Point3, k: usize, budget: &mut Budget| -> Result<(f64, f64), InsertError> {
                        let own = own_of(k).ok_or_else(not_exact)?;
                        let (t, off) = on_rail1(q, budget)?;
                        // a NaN is no incidence
                        let on = off <= rail1_acc + own;
                        if on { Ok((t, t)) } else { Err(not_exact()) }
                    };
                let back = seam_pair(c, d, &on_rail1_end, budget)?;
                // the reach the check reads at the dip's vertices and edges (the zone, or
                // their records: the rail's gap and the branches' bounds), and the error of
                // the points they stand at (a branch's bound, the net's gap from the round)
                let mut own4 = 0.0_f64;
                for k in two.branches.into_iter().chain(back.branches) {
                    own4 = own4.max(own_of(k).ok_or_else(not_exact)?);
                }
                let allowed = res.zone().mm().max(rail1_acc + own4);
                let err = own4 + gap;
                // the two arcs meet the rib apart, past the reach of their vertices there
                // (their order along it is the write's check); nearer, the rib's piece
                // between them is no edge at the resolution: the lower transition (lean
                // 29.869446 at rb 0.49), where the arcs reconnect into [`Far`]'s two, which
                // these pieces do not make (refused)
                let apart = (two.at - back.at).length() > allowed + err;
                if !apart {
                    return Err(not_exact());
                }
                let [k0, k1] = back.branches;
                let own = own_of(k0).zip(own_of(k1)).ok_or_else(not_exact)?;
                let [q0, q1] = back.on_rail;
                let [t0, t1] = back.rail_t;
                let [e0, e1] = back.rail_end;
                let cut = far_cut(
                    body,
                    r1,
                    (surface, acc[1]),
                    &sides.plane,
                    &fbox,
                    [(q0, t0, !e0), (q1, t1, !e1)],
                    rail1_acc + own.0.max(own.1),
                    res,
                    not_exact,
                    budget,
                    cx,
                )?;
                let mut dips = Vec::with_capacity(2);
                for k in back.branches {
                    dips.push(
                        traced
                            .branches
                            .get(k)
                            .and_then(&piece)
                            .ok_or_else(not_exact)?,
                    );
                }
                // the crescent a face of its own only where its vertex on the rib and the
                // conic's on the seam stand apart past the reach; one not proved so (near the
                // upper transition, lean 30.312363 at rb 0.49) is refused
                stands_apart(
                    &dips,
                    back.at,
                    &cut,
                    allowed + err,
                    not_exact,
                    budget,
                    cx.stop,
                )?;
                dip = Some(Dip {
                    pieces: dips,
                    at: back.at,
                    rail_end: back.rail_end,
                    far: cut,
                });
                (rail_t, edge_t) = (two.rail_t, two.edge_t);
                let pieces = two
                    .branches
                    .map(|k| traced.branches.get(k).and_then(&piece));
                (
                    pieces.into_iter().collect(),
                    Some(Seam {
                        at: two.at,
                        rail_end: two.rail_end,
                    }),
                )
            }
            // two arcs, each from rail 0 on to rail 1: both rails run past the face (row
            // PF6104 below lean 29.87); the round's part past them goes whole, the net's
            // seam with it ([`Far`])
            [a, b] if a.2 == [false, false] && b.2 == [false, false] => {
                let sides = cut.sides.as_ref().ok_or_else(not_exact)?;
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
                let lead = body.edge(face.lead()).ok_or_else(not_exact)?;
                let EdgeShape::Curve { curve, interval } = lead.shape() else {
                    return Err(not_exact());
                };
                let lead_acc = lead
                    .accuracy()
                    .map_or(tol, |r| r.acc.length().mm().max(tol));
                // each side past what the surface strays from its plane and what the point is
                // known to; one in doubt is refused
                let side = |x: Point3, err: f64| sides.above(x, err).ok_or_else(not_exact);
                let joint = side(curve.point(interval.mid()), lead_acc)?;
                let kept = side(rail.curve.point(0.5 * (lo.0 + hi.0)), rail_acc)?;
                let gone = side(rail.curve.point(rail.over.min()), rail_acc)?;
                let ordered = lo.2 < hi.2 && kept == joint && gone != joint;
                if !ordered {
                    return Err(not_exact());
                }
                rail_t = [lo.0, hi.0];
                edge_t = [lo.1, hi.1];
                far = Some(far_cut(
                    body,
                    r1,
                    (surface, acc[1]),
                    &sides.plane,
                    &fbox,
                    [(lo.5, lo.2, lo.3), (hi.5, hi.2, hi.3)],
                    rail1_acc + lo.6.max(hi.6),
                    res,
                    not_exact,
                    budget,
                    cx,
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
            dip,
            grown: cut.grown,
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
    use scx_num::cert::Proofs;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::blend::Section;

    use super::*;
    use crate::Size;

    /// Row `PF3782`: a rail that crosses its face's edges more than once each way. The round of
    /// 1 at the foot of the radius 6 boss on the six-section loft (#17016) leaves the loft's
    /// top across two edges and comes back across both; the plan stops at the first crossing
    /// each way. Every crossing is given once, the ball's foot there on its edge to 1e-12 mm (the
    /// rounding of coordinates of 35 mm, 4e-15, with room for the station's solve).
    #[test]
    fn every_place_a_rail_crosses_an_edge_is_found() {
        let doc = Document::default();
        let stop = Stop::new();
        // #17016's loft with its boss (`tests/loft_boss_foot_round.rs`)
        let body = scx_record::read_text(
            include_str!("../tests/data/six_section_loft_boss.txt"),
            &doc,
            scx_record::Limits::default(),
        )
        .unwrap();
        // the foot: the closed edge between the boss (a cylinder) and the loft's top
        let at = Point3::new(6.0, 0.0, 33.0);
        let foot = body
            .edges()
            .filter(|e| e.ends()[0] == e.ends()[1])
            .min_by(|a, b| {
                let far = |e: &scx_brep::Edge<'_>| (e.start().point() - at).length();
                far(a).total_cmp(&far(b))
            })
            .unwrap()
            .id();
        let asks = [BlendAsk {
            edges: vec![foot],
            size: Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        }];
        let approx = doc.resolution().approx();
        let mut budget = Budget::unlimited();
        let plan = crate::plan::plan(&body, &asks, approx, &mut budget, &stop).unwrap();
        let t = taken(&body, &plan, &asks, approx.mm()).unwrap();
        let past = crate::plan::plan_continuing(
            &body,
            &asks,
            t.faces,
            [None, None],
            approx,
            &mut budget,
            &stop,
            Proofs::Prove.into(),
            false,
        )
        .unwrap();
        let [run] = past.chains()[0].trace().unwrap().runs() else {
            panic!("one run");
        };
        let tol = approx.mm();
        let got = rail_crossings(&body, run, tol, &mut budget, &stop).unwrap();
        // two out and two back
        assert_eq!(got.len(), 4, "{got:?}");
        let top = crate::leave::candidates_of(&body, None, t.faces[0]).unwrap();
        let mut crossed = Vec::new();
        for &at in &got {
            let seed = crate::leave::seed(run.spans(), at);
            let foot = run.blend().station_from(at, seed).unwrap().feet()[0];
            let on = top.iter().filter(|c| c.edge != run.lead()).find(|c| {
                let over = Extent1d::new(c.interval[0], c.interval[1]).unwrap();
                match c.curve.invert_within(foot, Some(&over), &mut budget, &stop) {
                    Ok(scx_curve::Inversion::Inside(f)) => {
                        (c.curve.point(f.at) - foot).length() <= 1e-12
                    }
                    _ => false,
                }
            });
            crossed.push(
                on.unwrap_or_else(|| panic!("{at}: {foot:?} on no edge"))
                    .edge,
            );
        }
        // each of the two edges is crossed out and back
        crossed.sort();
        assert!(
            crossed[0] == crossed[1] && crossed[2] == crossed[3],
            "{crossed:?}"
        );
        assert_ne!(crossed[1], crossed[2]);
        // and the plan's own leaves, the first each way, are among them
        for o in plan.overflows() {
            let Overflow::Leaves { leave, .. } = o else {
                panic!("{o:?}");
            };
            let [a, b] = leave.t();
            assert!(got.iter().any(|t| (a..=b).contains(t)), "{a} {b} {got:?}");
        }
    }

    /// Row `PF6104`'s case: cylinder `a` (radius 1, length 6, along `x`) united with `b`
    /// (radius 0.49) leaning `lean` degrees from `x` towards `z`, and the ask of a round of 0.1
    /// on their joint.
    fn case(lean: f64) -> (Brep, [BlendAsk; 1]) {
        let doc = Document::default();
        let mm = Length::from_mm;
        let fa = Frame::new(Point3::new(-3.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let a = scx_testkit::bodies::made::cylinder(&fa, mm(1.0), mm(6.0), &doc)
            .unwrap()
            .body;
        let t = lean.to_radians();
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

    /// [`creases`] on one case, run on a budget and a stop.
    type Run<'a> = dyn Fn(&mut Budget, &Stop) -> Result<Vec<Crease>, InsertError> + 'a;

    /// [`creases`] on [`case`] at `lean`, given to `f` to run on its own budget and stop. Its
    /// refusal here is [`InsertError::Crease`].
    fn with_creases(lean: f64, f: impl FnOnce(&Run<'_>)) {
        let (body, asks) = case(lean);
        let doc = Document::default();
        let tol = doc.resolution().approx();
        let fresh = Stop::new();
        let mut unlimited = Budget::unlimited();
        let plan = crate::plan::plan(&body, &asks, tol, &mut unlimited, &fresh).unwrap();
        let t = taken(&body, &plan, &asks, tol.mm()).unwrap();
        let past = crate::plan::plan_continuing(
            &body,
            &asks,
            t.faces,
            [None, None],
            tol,
            &mut unlimited,
            &fresh,
            Proofs::Prove.into(),
            false,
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
        f(&run);
    }

    /// The crease's trace keeps the op's spent budget and its stop: neither is reported as
    /// the trace's refusal (`Unrolled`, `NotExact`), which a geometric miss is.
    #[test]
    fn the_crease_trace_keeps_a_spent_budget_and_a_stop() {
        with_creases(30.5, |run| {
            // the geometry: one crease, on the disc, across the round's seam
            let found = run(&mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(found.len(), 1);
            assert!(found[0].seam.is_some());
            // a spent budget
            assert!(matches!(
                run(&mut Budget::new(0), &Stop::new()),
                Err(InsertError::Exhausted(_))
            ));
            // a stop
            let stopped = Stop::new();
            stopped.set();
            assert!(matches!(
                run(&mut Budget::unlimited(), &stopped),
                Err(InsertError::Stopped)
            ));
        });
    }

    /// At lean 30.31 the dip's crescent is no face at the resolution and the crease is refused
    /// ([`stands_apart`]): only on a budget its searches fit in. Every smaller limit tried, down
    /// from one unit short, is answered as spent, never as that refusal.
    #[test]
    fn a_budget_short_of_the_crescent_s_searches_is_spent_not_a_refusal() {
        with_creases(30.31, |run| {
            let mut whole = Budget::unlimited();
            assert!(matches!(
                run(&mut whole, &Stop::new()),
                Err(InsertError::Crease { .. })
            ));
            let used = whole.used();
            assert!(used > 100, "{used}");
            let mut fits = Budget::new(used);
            assert!(matches!(
                run(&mut fits, &Stop::new()),
                Err(InsertError::Crease { .. })
            ));
            for short in (1..=20).chain((40..=used).step_by(100)) {
                let got = run(&mut Budget::new(used - short), &Stop::new());
                assert!(
                    matches!(got, Err(InsertError::Exhausted(_))),
                    "{short} short of {used}"
                );
            }
        });
    }

    /// The net `(x, y, bow ((x - (1 - h)) / h)^2)` past `x = 1 - h`, `z = 0` before, over `x` in
    /// `[0, 1]` and `y` in `[-1, 1]`: a plane but for its last span, `bow` off it at its end.
    fn bowed(h: f64, bow: f64) -> Surface {
        let k = 1.0 - h;
        let u = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, k, 1.0, 1.0, 1.0]).unwrap();
        let v = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = [0.0, 0.5 * k, 0.5 * (k + 1.0), 1.0].map(|x| {
            [-1.0, 1.0]
                .map(|y| [x, y, if x == 1.0 { bow } else { 0.0 }])
                .to_vec()
        });
        let net = scx_nurbs_surface::Net::new(4, 2, rows.concat()).unwrap();
        Surface::Nurbs(Arc::new(
            scx_nurbs_surface::NurbsSurface::new(u, v, net, None).unwrap(),
        ))
    }

    /// The side of a cut face is read past what its surface strays from its plane, where it is cut:
    /// a net within the zone of the plane over its face reverses the sign of a point half a zone
    /// off it, and bows on past its end, `bow ((e + h) / h)^2` at `e` beyond.
    #[test]
    fn a_side_is_read_past_what_the_continued_net_strays_from_the_plane() {
        let plane = scx_surface::Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        );
        let zone = Document::default().resolution().zone().mm();
        let at = |x: f64, z: f64| Point3::new(x, 0.0, z);
        let face = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        // over the face
        let net = bowed(0.1, zone);
        let own = Sides::of_net(&net, &face, plane).unwrap();
        assert!((own.off - zone).abs() <= 1e-9 * zone, "{}", own.off);
        // above the plane and under the net
        assert_eq!(own.above(at(1.0, 0.5 * zone), 0.0), None);
        assert_eq!(own.above(at(1.0, 1.5 * zone), 0.0), Some(true));
        assert_eq!(own.above(at(1.0, -1.5 * zone), 0.0), Some(false));
        // continued by its last span again: four times as far
        let over = Extent2d::from_bounds(0.0, 0.0, 1.1, 1.0).unwrap();
        let wide = scx_surface::extend(&net, over).unwrap().surface;
        let end = wide.point(Point2::new(1.1, 0.5)).z;
        assert!((end - 4.0 * zone).abs() <= 1e-9 * zone, "{end}");
        let past = Sides::of_net(&wide, &over, plane).unwrap();
        assert!(past.off >= end, "{} {end}", past.off);
        assert_eq!(past.above(at(1.1, 3.0 * zone), 0.0), None);
        assert_eq!(past.above(at(1.1, 1.01 * past.off), 0.0), Some(true));
        // a box the net does not reach bounds nothing
        assert!(Sides::of_net(&net, &over, plane).is_none());
        // a plane as it is: the point's own allowance, a rail just inside it on either side
        let flat = Sides { plane, off: 0.0 };
        for s in [1.0, -1.0] {
            assert_eq!(flat.above(at(0.5, s * 0.99 * zone), zone), None);
            assert_eq!(flat.above(at(0.5, s * 1.01 * zone), zone), Some(s > 0.0));
        }
        assert_eq!(flat.above(at(0.5, 0.0), 0.0), None);
        assert_eq!(flat.above(at(0.5, f64::NAN), 0.0), None);
    }

    /// A wall 1 high over a closed line of straight pieces that runs out along `y = 0` to `x = 1` and
    /// back along `y = gap`, folded on itself: one parameter to each piece.
    fn folded(gap: f64) -> Surface {
        let line = [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, gap],
            [0.0, gap],
            [0.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [0.0, 0.0],
        ];
        let mut u = vec![0.0];
        u.extend((0..8).map(f64::from));
        u.push(7.0);
        let u = scx_nurbs::KnotVector::new(1, u).unwrap();
        let v = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = line.map(|[x, y]| vec![[x, y, 0.0], [x, y, 1.0]]);
        let net = scx_nurbs_surface::Net::new(8, 2, rows.concat()).unwrap();
        Surface::Nurbs(Arc::new(
            scx_nurbs_surface::NurbsSurface::new(u, v, net, None).unwrap(),
        ))
    }

    /// The wall's section half way up, from `a` to `b` along its turn, as a curve of its own.
    fn half_way(wall: &Surface, a: u32, b: u32) -> (Curve, Extent1d, Curve2) {
        let at: Vec<f64> = (a..=b).map(f64::from).collect();
        let mut knots = vec![at[0]];
        knots.extend(&at);
        knots.push(at[at.len() - 1]);
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let uv: Vec<[f64; 2]> = at.iter().map(|&u| [u, 0.5]).collect();
        let points = (at.iter())
            .map(|&u| wall.point(Point2::new(u, 0.5)).to_array())
            .collect();
        (
            Curve::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(knots.clone(), points, None).unwrap(),
            )),
            Extent1d::new(at[0], at[at.len() - 1]).unwrap(),
            Curve2::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(knots, uv, None).unwrap(),
            )),
        )
    }

    /// The straight line `(x, t, 0)` past the point at its middle, `x` from the origin. At home the one
    /// stretch is found, about the middle. At `2^35` the rounding of the coordinates is wider than the
    /// reach, so no cut tells the stretch: that is said within a few pieces, not by cutting down to the
    /// last double. The same on a NURBS line. A spent budget and a stop stay what they are.
    #[test]
    fn a_stretch_that_rounding_hides_is_said_so_at_once() {
        let reach = 1e-5;
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let near = |x: f64, net: bool, budget: &mut Budget, stop: &Stop| {
            let ends = [Point3::new(x, 0.0, 0.0), Point3::new(x, 1.0, 0.0)];
            let line = if net {
                let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let points = ends.map(Point3::to_array).to_vec();
                Curve::Nurbs(Arc::new(
                    scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
                ))
            } else {
                Curve::Line(scx_curve::Line::new(ends[0], Vec3::new(0.0, 1.0, 0.0)).unwrap())
            };
            stretches_near(&line, over, Point3::new(x, 0.5, 0.0), reach, budget, stop)
        };
        let far = 34_359_738_368.0; // 2^35
        for net in [false, true] {
            let mut budget = Budget::new(200);
            let home = near(0.0, net, &mut budget, &Stop::new()).unwrap().unwrap();
            let [one] = home.as_slice() else {
                panic!("{home:?}");
            };
            assert!(
                one.min() <= 0.5 - reach && 0.5 + reach <= one.max(),
                "{one:?}"
            );
            // its own reach, and at most a piece's length more each way
            assert!(one.length() <= 6.0 * reach, "{one:?}");
            // out of reach of home, still told
            let mut budget = Budget::new(200);
            let off = near(1e6, net, &mut budget, &Stop::new()).unwrap().unwrap();
            assert_eq!(off.len(), 1);
            let mut budget = Budget::new(10);
            let got = near(far, net, &mut budget, &Stop::new());
            assert!(matches!(got, Ok(None)), "{got:?}");
            for x in [0.0, far] {
                assert!(matches!(
                    near(x, net, &mut Budget::new(0), &Stop::new()),
                    Err(InsertError::Exhausted(_))
                ));
                let stopped = Stop::new();
                stopped.set();
                assert!(matches!(
                    near(x, net, &mut Budget::unlimited(), &stopped),
                    Err(InsertError::Stopped)
                ));
            }
        }
    }

    /// Where a piece cannot be cut the answer is `None`: a NURBS line whose ends are two doubles with none
    /// between them, after one piece, and the unit circle run round 128 times past the point, after
    /// [`PIECES`]. A budget of just those pieces is spent before the limit is seen.
    #[test]
    fn a_stretch_that_no_cut_tells_ends_at_the_last_double_or_the_limit() {
        let reach = 1e-5;
        let (a, b) = (1.0, 1.0 + f64::EPSILON);
        let knots = scx_nurbs::KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let line = Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
        ));
        let mut budget = Budget::new(10);
        let over = Extent1d::new(a, b).unwrap();
        let got = stretches_near(
            &line,
            over,
            Point3::ORIGIN,
            reach,
            &mut budget,
            &Stop::new(),
        );
        assert!(matches!(got, Ok(None)), "{got:?}");
        assert_eq!(budget.used(), 1);

        let round = Curve::Circle(
            scx_curve::Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap(),
        );
        let over = Extent1d::new(0.0, 128.0 * core::f64::consts::TAU).unwrap();
        let at = Point3::new(1.0, 0.0, 0.0);
        let limit = PIECES as u64;
        let mut budget = Budget::new(limit);
        let got = stretches_near(&round, over, at, reach, &mut budget, &Stop::new());
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
        let mut budget = Budget::new(limit + 1);
        let got = stretches_near(&round, over, at, reach, &mut budget, &Stop::new());
        assert!(matches!(got, Ok(None)), "{got:?}");
        assert_eq!(budget.used(), limit + 1);
    }

    /// The section of a wall folded on itself, at a rail's end on one of its two sheets: taken where
    /// the other sheet's is out of reach, refused where either could be the one, in both orders and on
    /// one arc that comes by twice, and where the only one near is on the other sheet.
    #[test]
    fn a_rail_s_end_is_met_by_one_arc_at_its_own_place_of_the_wall() {
        let reach = 1e-5;
        let p = Point3::new(0.4, 0.0, 0.5);
        let ask = |wall: &Surface, uv: Point2, spans: &[(u32, u32)]| {
            let made: Vec<_> = spans.iter().map(|&(a, b)| half_way(wall, a, b)).collect();
            let arcs: Vec<_> = (made.iter())
                .map(|(curve, over, on_wall)| WallArc {
                    curve: curve.clone(),
                    over: *over,
                    on_wall,
                    own: 0.0,
                })
                .collect();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let refused = || InsertError::Stopped;
            meets_rail(wall, (p, uv), &arcs, reach, refused, &mut budget, &stop).unwrap()
        };
        let near = Point2::new(0.4, 0.5);
        let is = |got: Option<(usize, f64)>, k: usize| matches!(got, Some((j, t)) if j == k && (t - 0.4).abs() <= 1e-9);
        let open = folded(1e-3);
        assert!(is(ask(&open, near, &[(0, 1), (2, 3)]), 0));
        assert!(is(ask(&open, near, &[(2, 3), (0, 1)]), 1));
        assert!(is(ask(&open, near, &[(0, 4)]), 0));
        // the sheets on each other, and one a fifth of the reach off
        for gap in [0.0, 2e-6] {
            let shut = folded(gap);
            assert_eq!(ask(&shut, near, &[(0, 1), (2, 3)]), None);
            assert_eq!(ask(&shut, near, &[(2, 3), (0, 1)]), None);
            assert_eq!(ask(&shut, near, &[(0, 4)]), None);
            // the other sheet's alone: near in space, a fold away on the wall
            assert_eq!(ask(&shut, near, &[(2, 3)]), None);
            assert!(is(ask(&shut, near, &[(0, 1)]), 0));
        }
        // none near
        assert_eq!(ask(&open, near, &[(4, 7)]), None);
    }

    /// Which arcs bound the part of a wall that goes with the round is read from how far each runs
    /// round it in all, not from where its ends lie: a part whose arcs swing out past both ends of
    /// the rail's is one too, and arcs the other way round the wall are not.
    #[test]
    fn the_arcs_bound_a_part_of_the_wall_with_the_rail_however_they_turn_back() {
        let turn = 4.0;
        // the rail runs 1 on, the arcs 1 back
        assert!(bound_a_part(1.0, -1.0, turn));
        // a rail that ends where it started round the wall, under arcs that swing out and back
        assert!(bound_a_part(0.0, 0.0, turn));
        // the same ends, the arcs round the other side
        assert!(!bound_a_part(1.0, 3.0, turn));
        assert!(!bound_a_part(-1.0, -3.0, turn));
        assert!(!bound_a_part(f64::NAN, 0.0, turn));
    }

    /// A wall's seam is the edge its loops use at both sides of its turn, on a cylinder and on its net,
    /// found within the op's budget and stop.
    #[test]
    fn the_seam_of_a_wall_is_named_by_its_two_places() {
        let doc = Document::default();
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mm = Length::from_mm;
        let exact = scx_testkit::bodies::made::cylinder(&frame, mm(0.49), mm(2.0), &doc)
            .unwrap()
            .body;
        let wall = |b: &Brep| {
            let mut all = b.faces().filter(|f| f.uses().count() == 4);
            all.next().unwrap().id()
        };
        let id = wall(&exact);
        let twin = scx_bodyq::nurbs_twin_of(&exact, &[id]).unwrap().body;
        for body in [&exact, &twin] {
            let f = body.face(wall(body)).unwrap();
            let turn = match f.surface() {
                Surface::Nurbs(n) => crate::unroll::closed_axis(n).unwrap().1,
                _ => core::f64::consts::TAU * 0.49,
            };
            let seams = seams_of(f, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let [seam] = seams.as_slice() else {
                panic!("{} seams", seams.len());
            };
            assert_eq!(f.uses().filter(|u| u.record().edge == seam.id).count(), 2);
            let mid = seam.interval.mid();
            let [a, b] = seam.uses.each_ref().map(|c| c.point(mid).x);
            assert!((b - a - turn).abs() <= 1e-12, "{a} {b}");
            assert!(matches!(
                seams_of(f, &mut Budget::new(3), &Stop::new()),
                Err(InsertError::Exhausted(_))
            ));
            let stopped = Stop::new();
            stopped.set();
            assert!(matches!(
                seams_of(f, &mut Budget::unlimited(), &stopped),
                Err(InsertError::Stopped)
            ));
        }
    }
}
