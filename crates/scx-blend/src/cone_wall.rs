// Written for solidcorex. Apache-2.0.
//! The round on a plane and a cone wall along a ruling, where the ball's rail leaves the
//! cone (row `PT17`, ruling (a) of 12-05; [`crate::RollWhy::ConeWall`] with no cause), and
//! the chamfer there (row `PF1290`): the run's face is then the chord between the rails of
//! the ball at the chamfer's offsets, and the region is written the same way.
//!
//! **The pin's method** (`fillet_executive::session::trim_at_creases`): the round's sheet,
//! traced on the supports continued past their faces, is cut at the body's faces (the
//! creases) and sewn in.
//!
//! **Here**, as [`crate::crease_trim`] does for a chamfer: one Boolean, `B \ W`, where `W` is
//! the solid between the round and the edge. The chain is traced with both supports continued
//! past their faces from the start ([`crate::plan::plan_continuing`]), and `W` is written
//! exactly, as one draft with five faces:
//!
//! - the round: the run's face ([`crate::geom::square_ended`], the certified net the insert
//!   builds for the same run), its ends cut by the edge's end faces' planes;
//! - the two strips on the supports' own surfaces (the same surfaces as the body's faces, so
//!   the Boolean meets them as coincident), each between the edge's line and its rail; every
//!   pcurve exact ([`scx_surface::pcurve_of`]: a line on the plane, a conic through the cone's chart),
//!   the rail's the trace's own on its support;
//! - the two caps on those planes, each between the edge's end point, the rib and the rails'
//!   ends, bounded by the planes' sections of the supports (a line, a conic). An end face that
//!   is no plane (a net) leaves the cap square to the edge past it ([`past_end`], row
//!   `PF6026`), and the Boolean cuts the round at the face: only where the body is proved to
//!   have nothing in `W` past the end ([`nothing_past`]). Where it has (an end bowed out, or
//!   another part of the body there), `W` is first cut back by the end face's own surface,
//!   continued and proved to cross it as one sheet ([`crate::carried_end`], row `PF7157`).
//!
//! `W` then lies between the end faces' planes as written, and is taken from the body (row
//! SD8: the caps once stood square to the edge past its ends and `W` was cut by the slab
//! between the end faces with a second Boolean; on the planes themselves that Boolean has
//! nothing to cut). The band must reach past both ends of the edge, the rails crossing both
//! planes. Where the ball's centres fold back on the edge itself the refusal stands
//! ([`crate::WallCause::Folds`]); where they fold back past an end (in the WR-609 reach the
//! trace would run past it), the band ends at the fold, so the march past that end stops
//! `MARCH_TO` of the way to it.
//!
//! **Two rounds that turn at a vertex** (row `PF9582`: the uprights where a bore tapered both
//! ways from its middle cuts a block's side). Neither ends on a face of its own there: the end
//! face is the other round's cone. Where the two regions are mirror images in the plane through
//! the vertex halving the turn ([`mitred`], decided from the plane, the two cones and the sizes
//! before anything is traced), each is capped on that plane, as [`crate::crease`] caps two
//! rounds between planes: they lie on either side of it, back to back, and each round runs up
//! to the crease the two meet along (the pin's mitred corner, its sheets trimmed at the
//! creases). Both are cut on the plane through the vertex itself, and once both are written
//! their supports are proved mirrored as far as either region reaches ([`back_to_back`]). Two
//! that are no mirror images are not built here.
//!
//! The strips and caps are exact. The round is the insert's net, certified, or sampled where
//! the caller samples: its rails then record what they owe, as the insert's do.
//! A chamfer's net, held along its faces' sections, is sampled in every mode
//! (`Owed::ChamferAlong`): the edges of its face on the body carry that record too.

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, Operand, Origin, VertexId};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::cert::{Basis, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::blend::{Blend, Section};
use scx_surface::{Closed, Cone, Plane, Surface};

use crate::carry_on::{stopped, stops};
use crate::crease_trim::{Creased, Cut, end_plane};
use crate::geom::Off;
use crate::on_edge::EndCut;
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, closed_region};
use crate::{
    Bend, BlendAsk, Chamfer, CornerKind, FaceEnd, FaceRail, GeomError, InsertError, MadeFace, Plan,
    PlanError, Planned, Rib, Size,
};

/// Where centres fold back past an end, how far the march runs on past that end, as a share
/// of the way to the fold (the trace ends short of the fold, where the band ends).
const MARCH_TO: f64 = 0.75;

/// The solid `W` of one edge ([`tool`]) and what is made of it.
struct Tool {
    body: Brep,
    /// The round's face on `body`, or its pieces where an end cuts it.
    rounds: Vec<FaceId>,
    /// Where an end is cut by the body's own end face ([`cut_back`]): how far `body`'s surfaces
    /// are from the faces the solid has, and what that distance owes.
    carried: Option<(f64, Option<Basis>)>,
    /// The edge it is made along.
    edge: EdgeId,
    /// The blend of its run.
    blend: Blend,
    /// The box about `body`.
    held: Extent3d,
    /// The ends at which it is capped on the mitre with the round it turns into there.
    turns: Vec<Mitred>,
    /// What a held chamfer's sampled rails owe, and how far they are off (row `PF1992`).
    sampled: Option<(Basis, f64)>,
}

/// The body less the rounds of `plan`'s edges (the module docs), one region `W` an edge; the
/// centres of a lone edge fold back at the edge parameter `fold` where given. `None` where a
/// round is not built here (the crease's refusal then stands): a chain of more than one edge,
/// a fold on the edge or beside other edges, a region that is not made ([`tool`]), or a
/// Boolean stage that does not read one yet. Nothing is tried again: each `None` is the one
/// answer.
///
/// `held`: every chamfer must be proved to keep the distances asked ([`keeps_distances`]), an edge
/// beside no net too. Asked where a net wall brought the request here, and wherever it has more than
/// one edge (row `PF6003`). A lone edge that a cone wall or its own curve brought here keeps the
/// pin's fixed offsets, as before that row.
///
/// **More than one edge** (row `PF6003`, two rims of a slit chamfered at once): every region is
/// made on `body` as it stands, so they are taken only where no two come within the zone of
/// each other (their boxes, more than the zone apart): what one takes away then changes
/// nothing another was made from. Two capped on one mitre ([`back_to_back`]) lie on either
/// side of its plane and share only that cap. Regions not proved one or the other are not built.
///
/// # Errors
///
/// A spent budget or a stop; [`InsertError::BreaksThrough`] where a region opens other air
/// ([`crate::room::opened`]).
pub(crate) fn cone_wall(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    fold: Option<(f64, Point3)>,
    held: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let chains = plan.chains();
    let alone = chains.len() == 1;
    let held = held || !alone;
    // several edges: no fold (whose it is is not said), and each region taken away
    if !alone && (fold.is_some() || chains.iter().any(|c| c.bend() != Bend::Convex)) {
        return Ok(None);
    }
    let mut tools: Vec<Tool> = Vec::with_capacity(chains.len());
    let (zone, tol) = (
        cx.doc.resolution().zone().mm(),
        cx.doc.resolution().approx().mm(),
    );
    for planned in chains {
        let Some(made) = tool(body, (plan, planned), asks, fold, held, budget, cx)? else {
            return Ok(None);
        };
        let apart = |t: &Tool| {
            back_to_back(t, &made, tol)
                || scx_num::certified::above(t.held.min_distance_squared(&made.held), zone * zone)
        };
        if !tools.iter().all(apart) {
            return Ok(None);
        }
        tools.push(made);
    }
    take(body, plan, &tools, budget, cx)
}

/// The body less every one of `tools`, one Boolean each in plan order, their changes composed
/// into one edit of `body` (tool `i`'s region is its operand `i + 1`).
///
/// # Errors
///
/// As [`cone_wall`].
fn take(
    body: &Brep,
    plan: &Plan,
    tools: &[Tool],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    for (step, (t, planned)) in tools.iter().zip(plan.chains()).enumerate() {
        budget.charge(1)?;
        cx.stop.check()?;
        // perf: the op is 1.7-2.7x the pin's on the cone-wall rounds and chamfers (5.2x at turn
        // 0.2 r 2), release op-only counts after row SD8's caps on the end faces' planes (7-8%
        // less than with the slab's Boolean); the rest is the certified net and this Boolean's
        // proofs (docs/13 "The cone-wall round's Boolean B \ W"; SD8, PF1231)
        let Ok(done) = boolean(&at, &t.body, BooleanOp::Subtract, cx) else {
            return Ok(None);
        };
        // held to the crease trim's checks of what a cut leaves: something, in no more pieces,
        // and no other air opened
        let left = crate::crease::solids(&done.body);
        if left == 0 || left > crate::crease::solids(&at) {
            return Ok(None);
        }
        if let Some(refused) = crate::room::opened(
            body,
            (&at, changes.as_ref()),
            (t.edge, planned.ask()),
            None,
            &done.body,
            &done.changes,
        ) {
            return Err(refused);
        }
        // what the Boolean states of the edges it made is of the surfaces it met them on
        let result = match t.carried {
            Some((carried, rests)) => {
                let Some(b) =
                    crate::carried_end::restated(done.body, &done.changes, carried, rests, *cx.doc)
                else {
                    return Ok(None);
                };
                b
            }
            None => done.body,
        };
        let k = u32::try_from(step + 1).unwrap_or(u32::MAX);
        let renumber = |o: Operand| {
            if o.raw() == 1 {
                Operand::from_raw(k)
            } else {
                o
            }
        };
        changes = Some(match changes {
            None => done.changes,
            Some(c) => c.then(done.changes, &result, renumber),
        });
        at = result;
    }
    let table: Vec<(&[FaceId], EdgeId)> = tools
        .iter()
        .map(|t| (t.rounds.as_slice(), t.edge))
        .collect();
    let (changes, rounds) = crate::crease::own_pieces(changes.unwrap_or_default(), &table);
    let mut made = Vec::with_capacity(tools.len());
    for (chain, (t, planned)) in tools.iter().zip(plan.chains()).enumerate() {
        let before = made.len();
        made.extend(
            changes
                .faces
                .created
                .iter()
                .filter(|(f, os)| rounds.contains(f) && os.contains(Origin::Edge(t.edge)))
                .map(|(f, _)| MadeFace {
                    face: *f,
                    edge: t.edge,
                    chain,
                    ask: planned.ask(),
                    blend: crate::MadeBlend::Rolled(t.blend.clone()),
                }),
        );
        let Some(new) = made.get(before..).filter(|m| !m.is_empty()) else {
            return Ok(None);
        };
        if let Some((basis, far)) = t.sampled {
            let Some(b) = crate::crease_sheet::record_sampled(&at, basis, far, new, cx)? else {
                return Ok(None);
            };
            at = b;
        }
    }
    Ok(Some((at, changes, made, Vec::new())))
}

/// The region `W` of `planned`'s one edge (the module docs), its centres folding back at the
/// edge parameter `fold` where given; `None` where it is not made: a chain of more than one
/// edge, a fold on the edge, an end past which `W` is neither proved to meet nothing
/// ([`nothing_past`]) nor cut back by the end face as one sheet ([`cut_back`]), no trace across both end faces' planes, or a piece that does not build.
///
/// # Errors
///
/// A spent budget or a stop.
fn tool(
    body: &Brep,
    (plan, planned): (&Plan, &Planned),
    asks: &[BlendAsk],
    fold: Option<(f64, Point3)>,
    held: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Tool>, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    let [link] = planned.chain().links() else {
        return Ok(None);
    };
    let edge = link.sole();
    // the edge's own ask: the trace below continues this edge's faces, no other's
    let Some(ask) = asks.get(planned.ask()) else {
        return Ok(None);
    };
    let whole = asks;
    let asks = [BlendAsk {
        edges: vec![edge],
        ..ask.clone()
    }];
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let &[fa, fb] = fins.as_slice() else {
        return Ok(None);
    };
    let [v0, v1] = e.ends();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    let (ts, te) = (interval.min(), interval.max());
    // centres that fold back on the edge itself leave part of it with no ball: refused
    if fold.is_some_and(|(t, _)| ts <= t && t <= te) {
        return Ok(None);
    }
    // centres that fold back past an end, but before their ball has left the body through
    // that end's face (the fold's centre on the edge's side of the end face's plane): the
    // body by that face has no ball, so there is no round to build; refused at once, before
    // any trace (decided from the centre in closed form, no tolerance)
    if let Some((t, centre)) = fold {
        let (v, chain_faces) = (if t < ts { v0 } else { v1 }, [fa, fb]);
        let keep = curve.point(0.5 * (ts + te));
        match end_plane(body, v, &chain_faces, keep) {
            Some(c) if (centre - c.at).dot(c.normal) < 0.0 => {}
            _ => return Ok(None),
        }
    }
    let fold = fold.map(|(t, _)| t);
    // centres that fold back past an end (in the reach the trace runs past it): the band
    // ends at the fold, so the march past that end stops short of it
    let to = [
        fold.filter(|t| *t < ts).map(|t| ts - MARCH_TO * (ts - t)),
        fold.filter(|t| *t > te).map(|t| te + MARCH_TO * (t - te)),
    ];
    let past = match crate::plan::plan_continuing(
        body,
        &asks,
        [fa, fb],
        to,
        tolerance,
        budget,
        cx.stop,
        plan.reads(cx.settings.proofs),
        cx.promotes(),
    ) {
        Ok(p) => p,
        Err(err @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
            return Err(InsertError::Plan(err));
        }
        Err(_) => return Ok(None),
    };
    let [chain] = past.chains() else {
        return Ok(None);
    };
    let Some(trace) = chain.trace() else {
        return Ok(None);
    };
    let [run] = trace.runs() else {
        return Ok(None);
    };
    let Some(spine) = run.blend().spine().single().cloned() else {
        return Ok(None);
    };
    // the band must run past both ends of the edge: where the ball's centres fold back short
    // of an end the trace ends there, and the round is not built
    let rails = run.rails();
    let [[a_lo, a_hi], [b_lo, b_hi]] = rails;
    let lo = a_lo.max(b_lo);
    let hi = a_hi.min(b_hi);
    if !(lo < ts && hi > te) {
        return Ok(None);
    }
    // the caps on the edge's end faces' planes, at its ends (row SD8), each normal along
    // the edge: the start's toward the edge, the end's away from it
    let mut chain_faces: Vec<FaceId> = fins.clone();
    chain_faces.extend(run.faces());
    let keep = curve.point(0.5 * (ts + te));
    // at an end face that is not a plane, square to the edge past it ([`past_end`])
    let mut caps = Vec::with_capacity(2);
    let mut run_on = Vec::new();
    let mut turns = Vec::new();
    for (v, t, way) in [(v0, ts, -1.0), (v1, te, 1.0)] {
        if plan.corner(v).map(crate::Corner::kind) == Some(CornerKind::Turn) {
            let Some(m) = mitred(body, plan, planned, whole, (v, tol), budget, cx.stop)? else {
                return Ok(None);
            };
            // where the edge's own line stands on the shared plane: its end is only within the
            // zone of the vertex
            let Some(on) = m.station(&spine, t, tol) else {
                return Ok(None);
            };
            caps.push((on, m.cut));
            turns.push(m);
            continue;
        }
        let cap = match end_plane(body, v, &chain_faces, keep) {
            Some(c) => Some((t, c)),
            None if planned.bend() == Bend::Convex
                && crate::crease_trim::end_face(body, v, &chain_faces).is_some() =>
            {
                let feet = run
                    .blend()
                    .supports()
                    .each_ref()
                    .map(|s| s.surface().point(s.rail().point(t)));
                let square = past_end(
                    &spine,
                    &End {
                        t,
                        way,
                        feet,
                        within: [lo, hi],
                    },
                );
                let to = if way < 0.0 { lo } else { hi };
                let sheet = net_end(
                    body,
                    v,
                    &chain_faces,
                    (curve, *interval, tol),
                    (t, to),
                    budget,
                    cx,
                )?;
                // the cap stands past what the end face holds out past the edge's end
                let cap = match (square, &sheet) {
                    (Some(c), Some(s)) if (c.0 - t).abs() <= s.reach => s.cap(&spine, way),
                    (None, Some(s)) => s.cap(&spine, way),
                    (c, _) => c,
                };
                run_on.push((t, way, sheet.map(|s| s.cut)));
                cap
            }
            None => None,
        };
        let Some(cap) = cap else {
            return Ok(None);
        };
        caps.push(cap);
    }
    let &[(t0, p0), (t1, p1)] = caps.as_slice() else {
        return Ok(None);
    };
    let stations = [t0, t1];
    // each cap's plane and each rail's crossing of it
    let mut frames = Vec::with_capacity(2);
    // the edge's own ends there
    let mut tips = Vec::with_capacity(2);
    // per station, each rail's crossing
    let mut crossings: Vec<f64> = Vec::with_capacity(4);
    for (t, dir, v) in [(t0, p0.normal, v0), (t1, -p1.normal, v1)] {
        // two mitred rounds are cut, sectioned and capped on one plane, through the vertex they
        // share
        let turn = turns.iter().find(|m| m.vertex == v);
        let Some((tip, frame)) = capped_at(&spine, t, dir, turn) else {
            return Ok(None);
        };
        let through = frame.origin();
        tips.push(tip);
        frames.push(frame);
        for (s, [r_lo, r_hi]) in run.blend().supports().iter().zip(rails) {
            let rail = |t: f64| s.surface().point(s.rail().point(t));
            // settled to rounding: the rail's end there is a vertex on the cap's plane
            let spans = run.spans().iter().map(scx_surface::blend::RailSpan::t);
            let Some(c) = crate::corner::crossing_in_spans(rail, (through, dir), t, spans, tol)
            else {
                return Ok(None);
            };
            if !(r_lo <= c && c <= r_hi) {
                return Ok(None);
            }
            crossings.push(c);
        }
    }
    let (&[f0, f1], &[tip0, tip1]) = (frames.as_slice(), tips.as_slice()) else {
        return Ok(None);
    };
    let tips = [tip0, tip1];
    let &[c00, c01, c10, c11] = crossings.as_slice() else {
        return Ok(None);
    };
    let (Some(o0), Some(o1)) = (Extent1d::new(c00, c10), Extent1d::new(c01, c11)) else {
        return Ok(None);
    };
    let Some(res) = Resolution::new(tolerance * 2.0) else {
        return Ok(None);
    };
    // where an end's own surface may cut `W` the net's distance shares the tolerance with the
    // continuations' and the crossing's move: it is asked for half
    // perf: a net of about 2^(1/4) as many spans, on a body with such an end only
    let fit = if run_on.iter().any(|(_, _, sheet)| sheet.is_some()) {
        0.5 * tol
    } else {
        tol
    };
    let [s0, _] = run.faces();
    let face = match crate::geom::square_ended(
        body,
        run,
        [(v0, s0, f0), (v1, s0, f1)],
        [o0, o1],
        fit,
        res,
        budget,
        cx.stop,
    ) {
        Ok(f) => f,
        Err(GeomError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(GeomError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let (FaceEnd::Capped { rib: rib0, .. }, FaceEnd::Capped { rib: rib1, .. }) =
        (&face.ends()[0], &face.ends()[1])
    else {
        return Ok(None);
    };
    let supports: Vec<Surface> = run
        .faces()
        .iter()
        .filter_map(|f| body.face(*f).map(|x| x.surface().clone()))
        .collect();
    // a NURBS support as the same surface over a domain holding its rail (PF1302)
    let mut continued = Vec::with_capacity(supports.len());
    // the most a support's continuation moved it: the ends' share the tolerance with it
    let mut moved: f64 = 0.0;
    for (s, r) in supports.iter().zip(face.rails()) {
        let Some((c, by)) = continued_net(s, r, tol) else {
            return Ok(None);
        };
        moved = moved.max(by);
        continued.push(c);
    }
    let (stored, supports) = (supports, continued);
    // each rail's distance from its support as `W` writes it: the continuation rounds a net's
    // points anew, so the bound the trace gave is not of this surface
    let sampling = face.sampled().is_some() && !matches!(cx.settings.proofs, Proofs::Prove);
    let mut off = [None; 2];
    for ((o, s), r) in off.iter_mut().zip(&supports).zip(face.rails()) {
        *o = r.bound;
        let (Surface::Nurbs(_), Some(b)) = (s, r.bound) else {
            continue;
        };
        *o = match crate::geom::rail_gap(s, r, sampling, tol, budget, cx.stop) {
            Ok(g) => Some(b.max(g)),
            Err(Off::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(Off::Stopped) => return Err(InsertError::Stopped),
            Err(Off::Gap(_)) => return Ok(None),
        };
    }
    let Some(along) = along_edge(&spine, stations, tips) else {
        return Ok(None);
    };
    let pieces = Pieces {
        spine: &spine,
        along: &along,
        stations,
        tips,
        frames: [f0, f1],
        stored: &stored,
        supports: &supports,
        round: face.surface(),
        rails: face.rails(),
        off,
        sampled: face.sampled(),
        ribs: [rib0, rib1],
        mid: 0.5 * (ts + te),
        res: cx.doc.resolution(),
        tol,
        doc: cx.doc,
    };
    let Some(sections) = sections(&pieces, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(on_nets) = net_pcurves(&pieces, &sections, budget, cx.stop)? else {
        return Ok(None);
    };
    if held && ask.section == Section::Chord {
        let edge_off = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
        let kept = asked_distances(&ask.size, run.faces())
            .is_some_and(|asked| keeps_distances(&pieces, edge_off, asked));
        if !kept {
            return Ok(None);
        }
    }
    let Some(written) = write(&pieces, sections, &on_nets) else {
        return Ok(None);
    };
    let Written {
        body: w,
        round,
        caps: capped,
        inside: beside,
    } = written;
    // past an end face that is no plane `W` runs on: what it meets there is proved first
    let [r0, r1] = face.rails();
    // the ends the body reaches past, each with the sheet that cuts `W` back there
    let mut end_cuts: Vec<CapCut> = Vec::new();
    for (t, way, sheet) in run_on {
        let (Some(out), Some(held)) = (spine.tangent_dir(t, Approach::Above), w.bounding_box())
        else {
            return Ok(None);
        };
        let cap = if way < 0.0 { t0 } else { t1 };
        // a point of `W` between the end and the cap: beside the edge, short of the round
        let m = 0.5 * (t + cap);
        let e = spine.point(m);
        let chord = r0.curve().point(m) + (r1.curve().point(m) - r0.curve().point(m)) * 0.5;
        let inside = e + (chord - e) * 0.2;
        let end = (spine.point(t), out.as_vec() * way);
        let near = if way < 0.0 { capped[0] } else { capped[1] };
        if cap_past(&w, near, end, budget, cx)?
            && nothing_past(body, &held, end, inside, budget, cx)?
        {
            continue;
        }
        let Some(cut) = sheet else {
            return Ok(None);
        };
        end_cuts.push((cut, (spine.point(cap), out.as_vec())));
    }
    // the rails' distances from the supports the body has: each continuation's and each rail's
    // own share the tolerance with the ends'
    let carried = moved + off.iter().flatten().copied().fold(0.0, f64::max);
    let (w, rounds, carried) = if end_cuts.is_empty() {
        (w, vec![round], None)
    } else {
        let Some(cut) = cut_back(
            body,
            &w,
            (round, capped, tol - carried),
            (&end_cuts, beside),
            budget,
            cx,
        )?
        else {
            return Ok(None);
        };
        // the rails' distances owe what the rails do: `W` states those of its uses only
        let rests = cut
            .0
            .edges()
            .filter_map(|e| e.accuracy().map(|r| r.basis))
            .chain(face.sampled())
            .filter(|b| b.owes().is_some())
            .reduce(Basis::join);
        (cut.0, cut.1, Some((carried + cut.2, rests)))
    };
    let Some(held) = w.bounding_box() else {
        return Ok(None);
    };
    let sampled = face.sampled().filter(|_| run.blend().held_along());
    let sampled = sampled.map(|basis| {
        let far = (face.rails().iter())
            .filter_map(FaceRail::bound)
            .fold(0.0, f64::max);
        (basis, far)
    });
    Ok(Some(Tool {
        body: w,
        rounds,
        carried,
        edge,
        blend: run.blend().clone(),
        held,
        turns,
        sampled,
    }))
}

/// The plane two regions are capped on where the edge of `planned` turns at `v` into another
/// asked edge, its normal toward the edge of `planned`: through the vertex, halving the turn.
/// `None` unless the crease between the two cones is convex, as the edges are, and the two
/// regions are mirror images in the plane (the module docs): both edges
/// straight, on one plane and each on a cone, the two cones proved mirrored within `tol` as far
/// from the vertex as the edges reach ([`mirror_gap`]), and both sections circles of one radius.
fn mitred(
    body: &Brep,
    plan: &Plan,
    planned: &Planned,
    asks: &[BlendAsk],
    (v, tol): (VertexId, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Mitred>, InsertError> {
    // the two edges and the crease between the two cones, no other
    let Some(([_, _], &[crease])) = plan.corner(v).map(|c| (c.blended(), c.others())) else {
        return Ok(None);
    };
    let Some(cut) = mirrored(body, plan, planned, asks, v, tol) else {
        return Ok(None);
    };
    // a crease that bends the other way from the rounds may be turned about instead (a swept
    // turn), which is not decided here
    let size = asks.get(planned.ask()).map_or(0.0, |a| a.size.scale().mm());
    let convex =
        crate::plan::convex(body, crease, size, budget, stop).map_err(InsertError::Plan)?;
    Ok(convex.then_some(cut))
}

/// Whether `corner` turns between two rounds that [`mitred`] caps on one plane, one of them off
/// its face with no trace: a turn the routes of a traced corner cannot read ([`crate::corner`]).
pub(crate) fn turns(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &crate::Corner) -> bool {
    let tol = body.resolution().approx().mm();
    let (&[first, second], &[_]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let legs = [first, second].map(|e| crate::corner::planned_of(plan, e));
    let [Some(one), Some(two)] = legs else {
        return false;
    };
    (one.trace().is_none() || two.trace().is_none())
        && mirrored(body, plan, one, asks, corner.vertex(), tol).is_some()
}

/// The edge's end at its station `t` and the frame of the cap there, square to `dir`: through
/// that end, or at a mitre (`turn`) through the vertex the two rounds share, so that both are
/// written on one plane. The parameter of a line stored far off is too coarse to put its point
/// on that plane, so the end is then taken along the edge onto it ([`Mitred::tip`]).
fn capped_at(spine: &Curve, t: f64, dir: Vec3, turn: Option<&Mitred>) -> Option<(Point3, Frame)> {
    let (tip, origin) = match turn {
        Some(m) => (m.tip(spine, t)?, m.cut.at),
        None => (spine.point(t), spine.point(t)),
    };
    // the reference axis least along the plane's normal, chosen up front
    let up = if dir.z.abs() < dir.x.abs().max(dir.y.abs()) {
        Vec3::new(0.0, 0.0, 1.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Some((tip, Frame::new(origin, dir, up)?))
}

/// An end of a region capped on the mitre with the round it turns into.
#[derive(Debug, Clone, Copy)]
struct Mitred {
    vertex: VertexId,
    /// The plane, through the vertex itself, its normal toward the region's own edge.
    cut: Cut,
    /// The two cones, the region's own first, and the normal of the plane both edges lie on.
    cones: [Cone; 2],
    square: Vec3,
}

impl Mitred {
    /// The parameter near `t` where the edge's line `spine` crosses the plane; `None` where it
    /// does not cross it, or not within `tol`.
    fn station(&self, spine: &Curve, t: f64, tol: f64) -> Option<f64> {
        let Cut { at, normal } = self.cut;
        let [along] = spine.jet::<1>(t, Approach::Above).d;
        let step = (at - spine.point(t)).dot(normal) / along.dot(normal);
        let on = t + step;
        // a step over a zero is not finite, and fails here
        ((spine.point(on) - at).dot(normal).abs() <= tol).then_some(on)
    }

    /// The point of the edge's line on the plane, from its station `on`: what the parameter's
    /// own rounding leaves is taken in space, along the line. `None` where that is not finite.
    fn tip(&self, spine: &Curve, on: f64) -> Option<Point3> {
        let Cut { at, normal } = self.cut;
        let [along] = spine.jet::<1>(on, Approach::Above).d;
        let from = spine.point(on);
        let step = (at - from).dot(normal) / along.dot(normal);
        step.is_finite().then(|| from + along * step)
    }

    /// Whether everything of the supports within `reach` of the vertex is proved within `tol`
    /// of the mirror image of the other region's.
    fn holds(&self, reach: f64, tol: f64) -> bool {
        let Cut { at, normal } = self.cut;
        let [one, two] = &self.cones;
        // a point of the flat at most `reach` from the vertex leaves it by twice its share
        let lean = self.square.map(Ivl::from).dot(normal.map(Ivl::from)).mag();
        (Ivl::from(2.0) * Ivl::from(lean) * Ivl::from(reach)).hi <= tol
            && mirror_gap(one, two, (at, normal), reach) <= tol
    }
}

/// Whether `a` and `b` are capped back to back on one mitre: on the same plane through the
/// vertex they share, from either side, and with supports that are mirror images as far from
/// the vertex as either region reaches (its caps past the edge included).
fn back_to_back(a: &Tool, b: &Tool, tol: f64) -> bool {
    a.turns.iter().any(|m| {
        b.turns.iter().any(|n| {
            let reach = [&a.held, &b.held]
                .into_iter()
                .flat_map(corners)
                .map(|q| (q - m.cut.at).length())
                .fold(0.0, f64::max);
            m.vertex == n.vertex
                && m.cut.at == n.cut.at
                && m.cut.normal == -n.cut.normal
                && m.holds(reach, tol)
                && n.holds(reach, tol)
        })
    })
}

/// [`mitred`]'s plane, whichever way the crease bends.
fn mirrored(
    body: &Brep,
    plan: &Plan,
    planned: &Planned,
    asks: &[BlendAsk],
    v: VertexId,
    tol: f64,
) -> Option<Mitred> {
    let corner = plan.corner(v)?;
    let [link] = planned.chain().links() else {
        return None;
    };
    let edge = link.sole();
    let next = plan.chains().iter().find(|c| {
        matches!(c.chain().links(), [l] if l.sole() != edge && corner.blended().contains(&l.sole()))
    })?;
    let [turned] = next.chain().links() else {
        return None;
    };
    if next.bend() != planned.bend() {
        return None;
    }
    let at = body.vertex(v)?.point();
    let one = Leg::read(body, edge, v)?;
    let two = Leg::read(body, turned.sole(), v)?;
    let (ask, other) = (asks.get(planned.ask())?, asks.get(next.ask())?);
    // one radius, both sections circles: a chamfer's corner is a facet or a mitre of its own
    let radius = |a: &BlendAsk| a.size.radius().filter(|_| a.section == Section::Circle);
    if one.flat != two.flat || radius(ask)? != radius(other)? {
        return None;
    }
    let normal = (one.along - two.along).normalized()?.as_vec();
    // each edge leaves the plane, on its own side, by more than the tolerance: which way the
    // caps face is decided
    let leaves = |l: &Leg, n: Vec3| scx_num::certified::above(l.along.dot(n) * l.length, tol);
    if !leaves(&one, normal) || !leaves(&two, -normal) {
        return None;
    }
    let Surface::Plane(p) = body.face(one.flat)?.surface() else {
        return None;
    };
    let reach = one.length.max(two.length);
    let found = Mitred {
        vertex: v,
        cut: Cut { at, normal },
        cones: [one.cone, two.cone],
        square: p.frame().z().into(),
    };
    // over the edges here; over all the regions reach once they are made ([`back_to_back`])
    found.holds(reach, tol).then_some(found)
}

/// A straight edge between a plane and a cone, seen from the vertex it turns at.
struct Leg {
    /// Its direction away from the vertex, and its length.
    along: Vec3,
    length: f64,
    flat: FaceId,
    cone: Cone,
}

/// A cone where it stands beside a point, enclosed: the point's foot on its axis seen from the
/// point, the radius there, the way along the axis it opens, and how fast.
struct Beside {
    foot: Vec3<Ivl>,
    radius: Ivl,
    opens: Vec3<Ivl>,
    slope: Ivl,
}

/// `cone` beside the point `p`, enclosed from its stored origin and axis: where they are far
/// off, what they do not decide widens the enclosures instead of being rounded away.
fn beside(cone: &Cone, p: Point3) -> Beside {
    let frame = cone.frame();
    let (z, o) = (Vec3::from(frame.z()).map(Ivl::from), frame.origin());
    let from = p.map(Ivl::from) - o.map(Ivl::from);
    // the axis is a unit vector to rounding only
    let h = from.dot(z) / z.dot(z);
    let slope = cone.slope();
    let sign = Ivl::from(if slope < 0.0 { -1.0 } else { 1.0 });
    Beside {
        foot: z * h - from,
        radius: Ivl::from(cone.radius().mm()) + h * Ivl::from(slope),
        opens: z.map(|c| c * sign),
        slope: Ivl::from(slope.abs()),
    }
}

/// The most a point of `one` within `reach` of `at` is from `two`, once mirrored in the plane
/// through `at` square to `normal`; infinite where that is not enclosed.
///
/// A point of a cone is `f + v z + (r + k v) d` from `at`, `f` the foot of `at`, `d` square to
/// the axis `z`, and `|v| <= reach`. Mirrored, it is held against the point of the other cone at
/// the same `v`, `d` turned with the axis: the two are apart by at most the feet's, the radii's
/// and `v` times the slopes' differences, and the axes' times `v` and the radius there.
fn mirror_gap(one: &Cone, two: &Cone, (at, normal): (Point3, Vec3), reach: f64) -> f64 {
    let (a, b) = (beside(one, at), beside(two, at));
    let most = |x: Ivl| Ivl::from(x.mag());
    let n = normal.map(Ivl::from);
    let apart = |x: Vec3<Ivl>, y: Vec3<Ivl>| {
        let twice = Ivl::from(2.0) * x.dot(n) / n.dot(n);
        most((x - n * twice - y).norm())
    };
    let reach = Ivl::from(reach);
    let wide = most(a.radius) + most(a.slope) * reach;
    // the sections' own axes are square and of unit length to rounding only
    let rounding = Ivl::from(8.0 * scx_num::certified::unit_error());
    let gap = apart(a.foot, b.foot)
        + most(a.radius - b.radius)
        + most(a.slope - b.slope) * reach
        + (apart(a.opens, b.opens) + rounding) * (reach + wide);
    if gap.hi.is_nan() {
        f64::INFINITY
    } else {
        gap.hi
    }
}

impl Leg {
    fn read(body: &Brep, edge: EdgeId, v: VertexId) -> Option<Self> {
        let e = body.edge(edge)?;
        let EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        } = e.shape()
        else {
            return None;
        };
        // the line's own direction: its end points are rounded where they stand
        let way = match e.ends() {
            [a, _] if a == v => line.direction(),
            [_, b] if b == v => -line.direction(),
            _ => return None,
        };
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let &[fa, fb] = faces.as_slice() else {
            return None;
        };
        let (flat, cone) = match (body.face(fa)?.surface(), body.face(fb)?.surface()) {
            (Surface::Plane(_), Surface::Cone(c)) => (fa, *c),
            (Surface::Cone(c), Surface::Plane(_)) => (fb, *c),
            _ => return None,
        };
        Some(Self {
            along: way.normalized()?.as_vec(),
            length: way.length() * interval.length(),
            flat,
            cone,
        })
    }
}

/// An end of the edge whose cap [`past_end`] places.
struct End {
    /// The edge's parameter there, and which way it leaves the edge.
    t: f64,
    way: f64,
    /// The ball's feet there.
    feet: [Point3; 2],
    /// Where the band runs from and to.
    within: [f64; 2],
}

/// The cap of `W` past an end face that is no plane (row `PF6026`): square to the edge, a
/// quarter of the section past the end (a choice, checked by [`cap_past`]), so the Boolean cuts
/// the round at the end face itself, as the pin cuts its sheet by the end face's surface
/// (`bound_open_fillet_ends`). The station and the cut, its normal towards the edge; `None`
/// where the band ends short of it. The cap alone proves nothing of what `W` meets past the
/// end: [`cap_past`] and [`nothing_past`] do, once `W` is written.
fn past_end(spine: &Curve, end: &End) -> Option<(f64, Cut)> {
    let at = spine.point(end.t);
    let [a, b] = end.feet;
    let size = (a - at).length().max((b - at).length());
    let [run] = spine.jet::<1>(end.t, Approach::Above).d;
    let t = end.t + end.way * 0.25 * size / run.length();
    if !(end.within[0] < t && t < end.within[1]) {
        return None;
    }
    let normal = spine.tangent_dir(t, Approach::Above)?.as_vec() * -end.way;
    let at = spine.point(t);
    Some((t, Cut { at, normal }))
}

/// How far along `out` the space past an edge's end at `at` begins: more than the zone past it,
/// and past the rounding of products as large as `size`.
fn past(at: Point3, out: Vec3, zone: f64, size: f64) -> f64 {
    at.to_vec().dot(out) + zone + 16.0 * f64::EPSILON * (at.to_vec().length() + size)
}

/// How many pieces [`least_along`] encloses a curve in.
const CAP_PIECES: u32 = 64;

/// A lower bound on how far along `out` the curve `c` goes over `o`.
fn least_along(c: &Curve, o: Extent1d, out: Vec3) -> f64 {
    let at = |k: u32| {
        if k == CAP_PIECES {
            o.max()
        } else {
            o.min() + o.length() * f64::from(k) / f64::from(CAP_PIECES)
        }
    };
    (0..CAP_PIECES)
        .map(|k| {
            let e = c.enclose_over(at(k), at(k + 1));
            (e.x * Ivl::from(out.x) + e.y * Ivl::from(out.y) + e.z * Ivl::from(out.z)).lo
        })
        // a piece with no reading leaves the whole with none
        .fold(f64::INFINITY, |m, x| {
            if m.is_nan() || x.is_nan() {
                f64::NAN
            } else {
                m.min(x)
            }
        })
}

/// Whether the whole cap `cap` of `W` is proved more than the zone past the edge's end `at`
/// along `out`, the way the edge leaves the body there: in the part [`nothing_past`] proves
/// empty, so nothing of the cap is left on the body. An edge that turns past its end can bring
/// a cap square to it back before the end.
///
/// The cap is plane, so it goes least far along `out` on its boundary: each edge is enclosed,
/// less what the edge, its use and its vertices record.
///
/// # Errors
///
/// A spent budget or a stop.
fn cap_past(
    w: &Brep,
    cap: FaceId,
    (at, out): (Point3, Vec3),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(f) = w.face(cap) else {
        return Ok(false);
    };
    let Some(held) = w.bounding_box() else {
        return Ok(false);
    };
    let end = past(at, out, w.resolution().zone().mm(), held.size().length());
    for u in f.uses() {
        budget.charge(1)?;
        cx.stop.check()?;
        let Some(e) = w.edge(u.record().edge) else {
            return Ok(false);
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(false);
        };
        let ends = e
            .ends()
            .into_iter()
            .filter_map(|v| w.vertex(v)?.accuracy().map(|r| r.acc.length().mm()))
            .fold(0.0, f64::max);
        let slack = e.accuracy().map_or(0.0, |r| r.acc.length().mm())
            + u.bound().map_or(0.0, |r| r.acc.length().mm())
            + ends;
        if !scx_num::certified::above(least_along(curve, *interval, out) - slack, end) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The most parts [`nothing_past`] halves one face into.
const PARTS: usize = 1024;

/// Whether it is proved that `body` has no material in the part of the box `within` more than
/// the zone past `at` along `out` (an edge's end, and the way the edge leaves the body there):
/// no face of the body, the end face and the supports among them, comes into that part, so it
/// is all material or all empty, and `inside`, a point of it, is outside the body.
///
/// Each face's box ([`scx_brep::Face::uv_cover`]) is halved until each part is enclosed before the end or clear of the
/// box; a part that stays in it is no proof, also where the face's trim leaves it out.
///
/// # Errors
///
/// A spent budget or a stop.
fn nothing_past(
    body: &Brep,
    within: &Extent3d,
    (at, out): (Point3, Vec3),
    inside: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let zone = body.resolution().zone().mm();
    if !((inside - at).dot(out) > zone && within.min_distance_to_point(inside) <= 0.0) {
        return Ok(false);
    }
    // the end along `out`, less the rounding of the products
    let end = at.to_vec().dot(out) + zone;
    let end = end - 16.0 * f64::EPSILON * (at.to_vec().length() + within.size().length());
    for f in body.faces() {
        let (s, Some(whole)) = (f.surface(), f.uv_cover()) else {
            return Ok(false);
        };
        let mut open = vec![whole];
        let mut seen = 0_usize;
        while let Some(b) = open.pop() {
            budget.charge(1)?;
            cx.stop.check()?;
            seen += 1;
            if seen > PARTS {
                return Ok(false);
            }
            if s.range_along(out, b).is_some_and(|r| r.hi <= end)
                || s.box_over(b)
                    .is_some_and(|x| x.min_distance_squared(within) > 0.0)
            {
                continue;
            }
            let (lo, hi) = (b.min(), b.max());
            let m = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
            let across = |a: Point2, b: Point2| s.point(a).distance(s.point(b));
            let along_u = across(Point2::new(lo.x, m.y), Point2::new(hi.x, m.y))
                >= across(Point2::new(m.x, lo.y), Point2::new(m.x, hi.y));
            let halves = if along_u {
                [[lo.x, lo.y, m.x, hi.y], [m.x, lo.y, hi.x, hi.y]]
            } else {
                [[lo.x, lo.y, hi.x, m.y], [lo.x, m.y, hi.x, hi.y]]
            };
            for [x0, y0, x1, y1] in halves {
                let Some(h) = Extent2d::from_bounds(x0, y0, x1, y1) else {
                    return Ok(false);
                };
                open.push(h);
            }
        }
    }
    match classify_point(body, inside, budget, cx.stop) {
        Ok(PointClass::In(r)) => Ok(body.region(r).is_some_and(|r| !r.is_solid())),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Ok(_) | Err(_) => Ok(false),
    }
}

/// The end face of the edge's end at a vertex, as the cut that can end `W` there ([`net_end`]).
struct Sheet {
    /// The end face's surface as the cut ([`crate::on_edge::end_cut`], as the end of a round
    /// rolled on an edge is cut).
    cut: EndCut,
    /// How far the end face stands out past the edge's end, along it, in its parameter.
    reach: f64,
    /// The station halfway from there to where the rails end.
    past: f64,
}

impl Sheet {
    /// The cap of `W` square to the edge at [`Sheet::past`], its normal towards the edge.
    fn cap(&self, spine: &Curve, way: f64) -> Option<(f64, Cut)> {
        let normal = spine.tangent_dir(self.past, Approach::Above)?.as_vec() * -way;
        let at = spine.point(self.past);
        Some((self.past, Cut { at, normal }))
    }
}

/// The end of the edge at `v`, parameter `t`, on an end face that is no plane (row `PF7157`),
/// the rails ending at `to`. `None` where the edge is no line, no one end face is there, its
/// surface is none the cut takes, or it reaches as far as the rails.
///
/// # Errors
///
/// A spent budget or a stop.
fn net_end(
    body: &Brep,
    v: VertexId,
    chain_faces: &[FaceId],
    (curve, interval, tol): (&Curve, Extent1d, f64),
    (t, to): (f64, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Sheet>, InsertError> {
    let Some((_, dir)) = crate::flat::line_of(curve, interval, tol) else {
        return Ok(None);
    };
    let (Some(g), Ok(line)) = (
        crate::crease_trim::end_face(body, v, chain_faces),
        Line::new(curve.point(interval.min()), dir),
    ) else {
        return Ok(None);
    };
    let at = curve.point(t);
    let cut = crate::on_edge::end_cut(body, g, at, &line, tol, cx.promotes(), budget, cx.stop)?;
    // no other surface is proved to end `W` once ([`crate::carried_end`])
    let Some(cut) = cut.filter(|c| matches!(c.by, Surface::Plane(_) | Surface::Nurbs(_))) else {
        return Ok(None);
    };
    let speed =
        (curve.point(interval.max()) - curve.point(interval.min())).length() / interval.length();
    let room = (to - t).abs();
    // only what stands out past the edge's end holds the cap off, not how far the face
    // reaches back beside it
    let Some([back, out]) = body
        .face(g)
        .and_then(|f| crate::on_edge::span_along(f, dir, at))
    else {
        return Ok(None);
    };
    let reach = if to > t { out } else { -back }.max(0.0) / speed;
    if !scx_num::certified::above(room, reach) {
        return Ok(None);
    }
    let past = 0.5 * (reach + room);
    Ok(Some(Sheet {
        cut,
        reach,
        past: t + past.copysign(to - t),
    }))
}

/// An end face's surface as the cut that ends `W`, with the cap `W` runs on to: its point and
/// normal.
type CapCut = (EndCut, (Point3, Vec3));

/// `W` run past the ends that are no planes, cut back by each end face's surface continued
/// across it as one sheet (`cuts`, each with its cap's point and normal;
/// [`crate::carried_end::end_sheet`], [`crate::on_edge::cut_ends`]), and the round's faces in it.
/// `body` is what `W` is taken from; `capped` are `W`'s caps, and `left` what the rails' distances
/// from the supports leave of the tolerance for the ends'. With them, the most an end moved.
/// `None` where a sheet is not proved, a cut does not part `W`, or the piece kept does not hold
/// `inside`, the point beside the edge.
///
/// # Errors
///
/// A spent budget or a stop.
fn cut_back(
    body: &Brep,
    w: &Brep,
    (round, capped, left): (FaceId, [FaceId; 2], f64),
    (cuts, inside): (&[CapCut], Point3),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Vec<FaceId>, f64)>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let (Some(on), Some(size), Some(body_box)) = (
        w.face(round).map(|f| f.surface().clone()),
        w.bounding_box(),
        body.bounding_box(),
    ) else {
        return Ok(None);
    };
    let mut across = Vec::with_capacity(cuts.len());
    let mut most: f64 = 0.0;
    for (c, (foot, along)) in cuts {
        // out of the body, and how far back the section beside `inside` is
        let ahead = (*foot - inside).dot(*along);
        let out = *along * ahead.signum();
        // no point of `W` is farther from the edge's line than its box's corners are
        let radius = corners(&size)
            .into_iter()
            .map(|q| (q - *foot).cross(*along).length() / along.length())
            .fold(0.0, f64::max);
        budget.charge(1)?;
        cx.stop.check()?;
        let Some((by, shift)) =
            crate::carried_end::Swath::along(*foot, out, radius, ahead.abs() / along.length())
                .and_then(|s| s.of(w, &capped, tol))
                .and_then(|s| crate::carried_end::end_sheet(c, &s, left))
        else {
            return Ok(None);
        };
        most = most.max(shift);
        across.push(EndCut { by, ..c.clone() });
    }
    // a cap the whole body lies short of may be left on the piece kept: the end's sheet runs
    // past it only where there is no body to take from (an end hollowed between its edges,
    // whose surface runs on outward beyond them)
    let caps: Vec<(Point3, Vec3)> = cuts
        .iter()
        .map(|(_, cap)| *cap)
        .filter(|(at, along)| {
            let sign = if (inside - *at).dot(*along) < 0.0 {
                1.0
            } else {
                -1.0
            };
            corners(&body_box)
                .into_iter()
                .any(|q| (q - *at).dot(*along) * sign >= -tol)
        })
        .collect();
    let Some(kept) = crate::on_edge::cut_ends(w.clone(), across.iter(), inside, &caps, budget, cx)?
    else {
        return Ok(None);
    };
    match classify_point(&kept, inside, budget, cx.stop) {
        Ok(PointClass::In(_)) => {}
        Ok(_) => return Ok(None),
        Err(e) => return crate::on_edge::refused(e.kind(), cx),
    }
    let rounds: Vec<FaceId> = kept
        .faces()
        .filter(|f| *f.surface() == on)
        .map(scx_brep::Face::id)
        .collect();
    Ok((!rounds.is_empty()).then_some((kept, rounds, most)))
}

/// The corners of `b`.
fn corners(b: &Extent3d) -> [Point3; 8] {
    let (l, h) = (b.min(), b.max());
    [
        Point3::new(l.x, l.y, l.z),
        Point3::new(h.x, l.y, l.z),
        Point3::new(l.x, h.y, l.z),
        Point3::new(h.x, h.y, l.z),
        Point3::new(l.x, l.y, h.z),
        Point3::new(h.x, l.y, h.z),
        Point3::new(l.x, h.y, h.z),
        Point3::new(h.x, h.y, h.z),
    ]
}

/// What `W` is written from ([`write`]).
struct Pieces<'a> {
    spine: &'a Curve,
    /// The edge between the stations, and its span ([`along_edge`]).
    along: &'a (Curve, Extent1d),
    /// The cap stations on the spine, start and end: the edge's ends.
    stations: [f64; 2],
    /// The edge's ends themselves, each on its cap's plane ([`capped_at`]).
    tips: [Point3; 2],
    /// The caps' planes: the end faces'.
    frames: [Frame; 2],
    /// The body's own surfaces the supports continue.
    stored: &'a [Surface],
    /// The supports' surfaces, support `j` rail `j`'s.
    supports: &'a [Surface],
    round: &'a Surface,
    rails: &'a [FaceRail; 2],
    /// How far each rail stands off its support in `supports`, at most.
    off: [Option<f64>; 2],
    /// What the rails' bounds owe where the round's net is sampled ([`BlendFace::sampled`]).
    sampled: Option<Basis>,
    ribs: [&'a Rib; 2],
    /// A spine parameter inside the edge.
    mid: f64,
    res: Resolution,
    tol: f64,
    doc: &'a scx_brep::Document,
}

/// `W` written, and its round's face.
struct Written {
    body: Brep,
    /// The round's face.
    round: FaceId,
    /// The caps' faces, at the start and the end.
    caps: [FaceId; 2],
    /// A point inside, beside the edge.
    inside: Point3,
}

/// `W` written by the region writer ([`closed_region`], the module docs); `None` where a
/// piece does not build.
#[allow(clippy::too_many_lines)]
fn write(p: &Pieces<'_>, cuts: Vec<Placed>, on_nets: &OnNets) -> Option<Written> {
    let [r0, r1] = p.rails;
    let [rib0, rib1] = p.ribs;
    let (Some(sa), Some(sb)) = (p.supports.first(), p.supports.get(1)) else {
        return None;
    };
    // the vertices: the edge's ends (0, 1), and the rails' ends (2 + 2j + k)
    let ([a0, a1], [e00, e01, e10, e11]) = spots(p);
    let caps_on = p.frames.map(|f| Surface::Plane(Plane::new(f)));
    let vertices = [a0, a1, e00, e01, e10, e11];
    let vr = |j: usize, k: usize| 2 + 2 * j + k;
    let mut edges: Vec<RegionEdge> = Vec::with_capacity(9);
    let mut add = |curve: Curve, over: Extent1d, ends: [usize; 2], accuracy| {
        edges.push(RegionEdge {
            curve,
            over,
            ends,
            accuracy,
        });
        edges.len() - 1
    };
    // the edge between the stations
    let l = add(p.along.0.clone(), p.along.1, [0, 1], None);
    // the rails
    let [er0, er1] = [
        add(r0.curve().clone(), r0.over(), [vr(0, 0), vr(0, 1)], None),
        add(r1.curve().clone(), r1.over(), [vr(1, 0), vr(1, 1)], None),
    ];
    // the ribs, each from rail 0's end to rail 1's or back: (edge, forward), start then end
    let ribs = [(rib0, e00, e10, 0), (rib1, e01, e11, 1)].map(|(rib, p0, p1, k)| {
        let o = rib.over();
        let start = rib.curve().point(o.min());
        let forward = (start - p0).length() <= (start - p1).length();
        let vs = if forward {
            [vr(0, k), vr(1, k)]
        } else {
            [vr(1, k), vr(0, k)]
        };
        (
            add(rib.curve().clone(), o, vs, rib.sampled.clone()),
            forward,
        )
    });
    // the caps' sections of each support, from the edge's point to the rail's end: (edge,
    // forward) for support 0 at the start and the end, then support 1's
    let mut sections: Vec<(usize, bool)> = Vec::with_capacity(4);
    let mut pieces = cuts.into_iter();
    for j in 0..2 {
        for k in 0..2 {
            let (curve, over, forward) = pieces.next()?;
            let vs = if forward {
                [k, vr(j, k)]
            } else {
                [vr(j, k), k]
            };
            sections.push((add(curve, over, vs, None), forward));
        }
    }
    let use_of = |edge: usize, forward: bool, pcurve: Option<Curve2>, bound| RegionUse {
        edge,
        sense: if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        },
        pcurve,
        bound,
    };
    // a section's use, run out from the edge's point (`out`) or back to it; on its support
    // (`on_support`) a traced support's use carries the fitted pcurve, on the cap the writer
    // finds the exact one
    let sec = |j: usize, k: usize, out: bool, on_support: bool| {
        let &(e, forward) = sections.get(2 * j + k)?;
        let pc = on_support
            .then(|| on_nets.get(j).and_then(|n| n.as_ref()?.get(1 + k).cloned()))
            .flatten();
        Some(use_of(e, forward == out, pc, None))
    };
    // a rib's use, run from rail 0's end (`from_rail0`) or from rail 1's
    let rib_use = |k: usize, from_rail0: bool, on: Option<Curve2>| {
        let &(e, forward) = ribs.get(k)?;
        Some(use_of(e, forward == from_rail0, on, None))
    };
    let rail_bound = |off: Option<f64>| {
        match p.sampled {
            Some(b) => crate::insert::sampled_bound(off, b),
            None => crate::insert::use_bound(off),
        }
        .ok()
    };
    let mut faces = Vec::with_capacity(5);
    // the strips: along the edge, out to the rail at the end, back along the rail, in at the
    // start
    let sides = [(sa, r0, er0), (sb, r1, er1)];
    for (j, ((s, r, e), off)) in sides.into_iter().zip(p.off).enumerate() {
        faces.push(RegionFace {
            surface: s.clone(),
            uses: vec![
                use_of(
                    l,
                    true,
                    on_nets.get(j).and_then(|n| n.as_ref()?.first().cloned()),
                    None,
                ),
                sec(j, 1, true, true)?,
                use_of(e, false, Some(r.on_support().clone()), rail_bound(off)?),
                sec(j, 0, false, true)?,
            ],
        });
    }
    // the round: along rail 0, across the end's rib, back along rail 1, across the start's
    let round_at = faces.len();
    faces.push(RegionFace {
        surface: p.round.clone(),
        uses: vec![
            use_of(er0, true, Some(r0.on_blend().clone()), None),
            rib_use(1, true, Some(rib1.on_blend().clone()))?,
            use_of(er1, false, Some(r1.on_blend().clone()), None),
            rib_use(0, false, Some(rib0.on_blend().clone()))?,
        ],
    });
    // the caps: out along support 0's section, across the rib, back along support 1's
    for (k, (cap, rib)) in caps_on.into_iter().zip([rib0, rib1]).enumerate() {
        faces.push(RegionFace {
            surface: cap,
            uses: vec![
                sec(0, k, true, false)?,
                rib_use(k, true, rib.on_face.clone())?,
                sec(1, k, false, false)?,
            ],
        });
    }
    // a point inside, beside the edge at the middle station: a fifth of the way from the
    // edge to the chord between the feet, short of the round
    let m = p.spine.point(p.mid);
    let (f0, f1) = (r0.curve().point(p.mid), r1.curve().point(p.mid));
    let chord_mid = f0 + (f1 - f0) * 0.5;
    let inside = m + (chord_mid - m) * 0.2;
    let got = closed_region(&vertices, edges, faces, inside, *p.doc);
    let (body, ids) = got.ok()?;
    let id = |k: usize| ids.get(round_at + k).copied();
    Some(Written {
        body,
        round: id(0)?,
        caps: [id(1)?, id(2)?],
        inside,
    })
}

/// `s` continued past its face as the trace continued it, as a surface whose own domain
/// holds the rail `r` on it: a NURBS surface is the same surface over a domain grown to the
/// box of the rail's pcurve at its ends and middle, grown again by that box's size in each direction so the
/// cap's sections and the edge run on it too ([`NurbsSurface::extended`]: every line of the
/// net continued as its end piece's polynomial, bit for bit on its own domain), the march's
/// continuation, a ruled direction continued as its own segments so an extruded wall stays an
/// extrusion (row PF1999, [`NurbsSurface::extended_ruled_bounded`]); with it that
/// continuation's certified bound (`0` for any other kind). `None` where that continuation's certified bound exceeds `tol` or does not
/// build. Any other kind continues as itself.
///
/// [`NurbsSurface::extended`]: scx_nurbs_surface::NurbsSurface::extended
/// [`NurbsSurface::extended_ruled_bounded`]: scx_nurbs_surface::NurbsSurface::extended_ruled_bounded
fn continued_net(s: &Surface, r: &FaceRail, tol: f64) -> Option<(Surface, f64)> {
    let Surface::Nurbs(n) = s else {
        return Some((s.clone(), 0.0));
    };
    let o = r.over();
    let mut held = n.domain();
    for t in [o.min(), o.mid(), o.max()] {
        let q = r.on_support().point(t);
        held = held.union(Extent2d::from_bounds(q.x, q.y, q.x, q.y)?);
    }
    // each direction by its own size: the two parameters need not measure alike (an arc's angle
    // beside a length), and an arc run on by the other's size passes where its weights vanish
    let size = Vec2::new(held.x_interval().length(), held.y_interval().length());
    let held = held.expanded_vec(size)?;
    let (grown, bound) = n.extended_ruled_bounded(held).ok()?;
    let within = grown.moved_by(bound)?;
    (within <= tol).then(|| (Surface::Nurbs(std::sync::Arc::new(grown)), within))
}

/// The edge between the cap stations `[s0, s1]` on the spine, and the span of it that is
/// that piece: on a line the line through its ends `tips` over `[0, 1]`; on a NURBS
/// edge (row PF1986) the spine itself continued past its ends to the stations, each end piece
/// as its own polynomial ([`scx_nurbs::NurbsCurve::extended`]), as the trace and the
/// supports ([`continued_net`]) continue it, so it lies on both continued supports. `None`
/// for any other kind, or where it does not build.
fn along_edge(
    spine: &Curve,
    [s0, s1]: [f64; 2],
    [from, to]: [Point3; 2],
) -> Option<(Curve, Extent1d)> {
    match spine {
        Curve::Line(_) => Some((
            Curve::Line(Line::through(from, to).ok()?),
            Extent1d::new(0.0, 1.0)?,
        )),
        Curve::Nurbs(n) => {
            let over = Extent1d::new(s0, s1)?;
            let grown = n.extended(over).ok()?;
            Some((Curve::Nurbs(std::sync::Arc::new(grown)), over))
        }
        _ => None,
    }
}

/// Per support, on a NURBS one (`None` on any other, whose pcurves are the exact writer's):
/// the pcurves of the edge's line between the stations, then of its sections by the caps at
/// the start and the end, each by its edge's parameter.
type OnNets = Vec<Option<[Curve2; 3]>>;

/// The pcurves [`OnNets`] holds: on a NURBS support, where no closed form gives them, each
/// fitted and certified within the tolerance (`scx_surface::fit_pcurve`, exact where
/// [`scx_surface::pcurve_of`] has one), so the use needs no record of its own; `None` where
/// one does not fit (PF1302).
///
/// # Errors
///
/// A spent budget or a stop.
fn net_pcurves(
    p: &Pieces<'_>,
    cuts: &[Placed],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OnNets>, InsertError> {
    let (line, unit) = (&p.along.0, p.along.1);
    let aim = scx_surface::PcurveAim::within(p.tol);
    let mut out = Vec::with_capacity(2);
    for (j, s) in p.supports.iter().enumerate() {
        if !matches!(s, Surface::Nurbs(_)) {
            out.push(None);
            continue;
        }
        let mut three = Vec::with_capacity(3);
        let mut asks = vec![(line, unit)];
        for k in 0..2 {
            let Some((c, over, _)) = cuts.get(2 * j + k) else {
                return Ok(None);
            };
            asks.push((c, *over));
        }
        for (c, over) in asks {
            match scx_surface::fit_pcurve(c, s, over, aim, p.res, budget, stop) {
                Ok(f) => three.push(f.curve()),
                Err(scx_surface::PcurveFitError::Exhausted(x)) => {
                    return Err(InsertError::from(x));
                }
                Err(scx_surface::PcurveFitError::Stopped) => {
                    return Err(InsertError::from(Stopped));
                }
                Err(_) => return Ok(None),
            }
        }
        let Ok(three) = <[Curve2; 3]>::try_from(three) else {
            return Ok(None);
        };
        out.push(Some(three));
    }
    Ok(Some(out))
}

/// The distances the chamfer asks along the two `faces`, in their order; `None` for a size that
/// is not asked as distances (an angle, offsets).
fn asked_distances(size: &Size, faces: [FaceId; 2]) -> Option<[f64; 2]> {
    match size {
        Size::Chamfer(Chamfer::Equal(d)) => Some([d.mm(); 2]),
        Size::Chamfer(Chamfer::Distances {
            first,
            second,
            along,
        }) => {
            let k = faces.iter().position(|f| f == along)?;
            let (first, second) = (first.mm(), second.mm());
            Some(if k == 0 {
                [first, second]
            } else {
                [second, first]
            })
        }
        _ => None,
    }
}

/// Whether a chamfer traced at fixed offsets, read at the edge's middle, is proved to keep the
/// distances `asked` along both its faces within the tolerance (ruling D59). Where a wall bends
/// across the edge those offsets' feet stand off them, which only a chamfer held from the edge
/// keeps (rows `PF5465`, `PF7463`); it is not built here.
///
/// The feet built are read, not the offsets they were made from, each on its own wall
/// ([`keeps_distance`]). A line is read as it is stored, between the stations; a NURBS edge as
/// `W` continues it.
fn keeps_distances(p: &Pieces<'_>, edge_off: f64, asked: [f64; 2]) -> bool {
    let [s0, s1] = p.stations;
    let edge = match p.spine {
        Curve::Line(_) => Extent1d::new(s0.min(s1), s0.max(s1)).map(|over| (p.spine, over)),
        _ => Some((&p.along.0, p.along.1)),
    };
    let walls = p.stored.iter().zip(p.supports).zip(p.rails).zip(p.off);
    edge.is_some_and(|edge| {
        walls.zip(asked).all(|((((own, s), r), on), d)| {
            let rail = (r.curve(), r.over(), on);
            let kept = |w| keeps_distance(w, edge, rail, edge_off, d, p.tol) == Some(true);
            // a net is rounded anew where it is continued, which its heights bound and its lean
            // does not: read as the body holds it too
            kept(s) && (!matches!(own, Surface::Nurbs(_)) || kept(own))
        })
    })
}

/// Whether the distance along `wall` from `edge` to `rail`, in the plane square to the edge, is
/// proved within `tol` of `d` at every station. Not proved for a wall or a curve of a kind not
/// read here (`None`), nor for a wall that bends by more than the tolerance leaves.
///
/// Everything is read in one frame, orthonormal and enclosed: `u` near the edge, `m` across it in
/// the wall, `n` off the wall.
/// - The edge and the rail are enclosed along `m` over their whole length. No path between them is
///   shorter than the gap, so its least is the distance's.
/// - The section leaves the edge square to its tangent `(1, a, b)` and runs in the wall, square
///   to the wall's normal. Where that normal leans from `n` by at most `x` toward `m` and `y`
///   toward `u`, a step 1 along `m` goes at most `h = (x + a y) / (1 - b y)` along `n` and
///   `a + b h` along `u`. The leans are bounded over the whole wall ([`lean`]), its continuation
///   included, so the section goes one way along `m` and is no longer than the gap times
///   `sqrt(1 + h^2 + (a + b h)^2)`. A thin slab about the wall would not do: a wall can go up and
///   down inside one any number of times.
/// - The rail is on the wall within the tolerance: by its record `on` where it has one, measured
///   on this wall, else by its height off it here, which reads the heights of the whole wall. The
///   wall's point nearest it is off the rail's place along `m` by at most that height times `x`,
///   and so is the edge's.
/// - The edge's record `edge_off` widens the distance.
fn keeps_distance(
    wall: &Surface,
    (edge, over): (&Curve, Extent1d),
    (rail, rail_over, on): (&Curve, Extent1d, Option<f64>),
    edge_off: f64,
    d: f64,
    tol: f64,
) -> Option<bool> {
    let (at, end) = (edge.point(over.min()), edge.point(over.max()));
    let toward = match wall {
        Surface::Plane(q) => q.frame().z().into(),
        Surface::Nurbs(net) => {
            let o = net.domain();
            let mid = Point2::new(o.x_interval().mid(), o.y_interval().mid());
            wall.normal(mid, [Approach::Above; 2])?.into()
        }
        _ => return None,
    };
    let u = lift(end - at).unit()?;
    let m = lift(toward).cross(u).unit()?;
    let frame = [u, m, u.cross(m)];

    let edge = course(edge, over, at, &frame)?;
    let foot = course(rail, rail_over, at, &frame)?;
    let ([x, y], [off, edge_above]) = lean(wall, [foot.place, edge.place], at, &frame)?;
    let [a, b] = edge.turn;
    let one = Ivl::from(1.0);
    let room = one - b * y;
    if !room.is_positive() {
        return Some(false);
    }
    let h = (x + a * y) / room;
    let longer = (one + h.square() + (a + b * h).square()).sqrt();

    let gap = foot.place.y - edge.place.y;
    // the wall's side of the edge: either way along `m`
    let (lo, hi) = if gap.lo > 0.0 {
        (gap.lo, gap.hi)
    } else {
        (-gap.hi, -gap.lo)
    };
    let off = Ivl::from(off.mag());
    let above = off + Ivl::from(edge_above.mag());
    let (slack, d) = (Ivl::from(edge_off) + above * x, Ivl::from(d));
    Some(
        [
            ((Ivl::from(hi) + slack) * longer - d).hi,
            (d + slack - Ivl::from(lo)).hi,
        ]
        .into_iter()
        .all(|e| scx_num::certified::above(tol, e))
            && (off.hi < tol || on.is_some_and(|g| g <= tol)),
    )
}

/// Three vectors enclosed.
type Axes = [Vec3<Ivl>; 3];

fn lift(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// `p - o`, enclosed.
fn from(o: Point3, p: Point3) -> Vec3<Ivl> {
    lift(p.to_vec()) - lift(o.to_vec())
}

/// The least number above `|a| / |b|` for every `a` and `b` of the two, as a point interval:
/// infinite where `b` may vanish.
fn ratio(a: Ivl, b: Ivl) -> Ivl {
    Ivl::from(if b.mig() > 0.0 {
        (Ivl::from(a.mag()) / Ivl::from(b.mig())).hi
    } else {
        f64::INFINITY
    })
}

/// A curve in a frame.
struct Course {
    /// Where it runs along each axis.
    place: Vec3<Ivl>,
    /// The most its tangent goes along the second and the third axis for a step 1 along the
    /// first: infinite where it may turn back.
    turn: [Ivl; 2],
}

/// `c` over `over`, from `at` in `frame`: a line from its stored origin and direction, a NURBS
/// curve from its control points ([`stretches`]). `None` for another kind.
fn course(c: &Curve, over: Extent1d, at: Point3, frame: &Axes) -> Option<Course> {
    match c {
        Curve::Line(l) => {
            let v = lift(l.direction());
            let q = from(at, l.origin()) + v * Ivl::new(over.min(), over.max());
            let v = seen(v, frame);
            Some(Course {
                place: seen(q, frame),
                turn: [ratio(v.y, v.x), ratio(v.z, v.x)],
            })
        }
        Curve::Nurbs(n) => {
            let whole = n.domain();
            if over.min() < whole.min() || over.max() > whole.max() {
                return None;
            }
            let h = homogeneous(n.points(), n.weighted_points().zip(n.weights()), at, frame)?;
            // a net one point wide
            let got = stretches(&h, [(n.knots(), n.degree()), (&[0.0, 1.0], 0)])?;
            let (place, rate) = got
                .iter()
                .map(|s| (s.place, s.rates[0]))
                .reduce(|(p, r), (q, s)| (p.hull(q), r.hull(s)))?;
            Some(Course {
                place,
                turn: [ratio(rate.y, rate.x), ratio(rate.z, rate.x)],
            })
        }
        _ => None,
    }
}

/// The most the normal of `wall` leans from the frame's third axis toward the second and toward
/// the first, over the whole surface (infinite where it may stand square to that axis or turn
/// over), and how far along the third axis a point at each of `feet` stands from the wall. `None` for a
/// kind other than a plane and a net.
///
/// A net's normal is `A x B`, for `A` and `B` its two derivatives times its weight, each enclosed
/// on every knot rectangle.
fn lean(
    wall: &Surface,
    feet: [Vec3<Ivl>; 2],
    at: Point3,
    frame: &Axes,
) -> Option<([Ivl; 2], [Ivl; 2])> {
    match wall {
        Surface::Plane(q) => {
            let f = q.frame();
            let [x, y] = [f.x(), f.y()].map(|e| lift(e.into()));
            let normal = x.cross(y);
            let lean = seen(normal, frame);
            if lean.z.mig() <= 0.0 {
                return None;
            }
            // the plane's height where a foot stands: `foot . normal = o . normal`
            let o = from(at, f.origin()).dot(normal);
            Some((
                [ratio(lean.y, lean.z), ratio(lean.x, lean.z)],
                feet.map(|q| q.z - (o - q.x * lean.x - q.y * lean.y) / lean.z),
            ))
        }
        Surface::Nurbs(n) => {
            let weighted = n.weighted_points().zip(n.weights());
            let h = homogeneous(
                n.points().points(),
                weighted.map(|(p, w)| (p.points(), w.points())),
                at,
                frame,
            )?;
            let axes = [ParamAxis::U, ParamAxis::V].map(|a| (n.knots(a), n.degree(a)));
            let got = stretches(&h, axes)?;
            let ([x, y], up, height) = got
                .iter()
                .map(|s| {
                    let [a, b] = s.rates;
                    let normal = a.cross(b);
                    let leans = [ratio(normal.y, normal.z), ratio(normal.x, normal.z)];
                    (leans, normal.z, s.place.z)
                })
                .reduce(|([x, y], up, h), ([x1, y1], up1, h1)| {
                    ([x.hull(x1), y.hull(y1)], up.hull(up1), h.hull(h1))
                })?;
            // one side up everywhere, or the wall folds
            if up.mig() <= 0.0 {
                return None;
            }
            Some(([x.hi, y.hi].map(Ivl::from), feet.map(|q| q.z - height)))
        }
        _ => None,
    }
}

/// `v` along each axis of `frame`.
fn seen(v: Vec3<Ivl>, frame: &Axes) -> Vec3<Ivl> {
    Vec3::from_array(frame.map(|e| v.dot(e)))
}

/// A control point times its weight, and the weight.
type Weighted = (Vec3<Ivl>, Ivl);

/// `points` from `at` in `frame`, each times its weight. A rational net's are read from the
/// products and weights it is evaluated by (`rational`), not from its points, which are those
/// rounded. `None` where a weight is not positive.
fn homogeneous(
    points: &[[f64; 3]],
    rational: Option<(&[[f64; 3]], &[f64])>,
    at: Point3,
    frame: &Axes,
) -> Option<Vec<Weighted>> {
    let in_frame = |v: Vec3<Ivl>, w: f64| (seen(v, frame), Ivl::from(w));
    match rational {
        None => Some(
            points
                .iter()
                .map(|q| in_frame(from(at, Point3::from(*q)), 1.0))
                .collect(),
        ),
        Some((products, weights)) => products
            .iter()
            .zip(weights)
            .map(|(q, w)| {
                let v = lift(Vec3::from(*q)) - lift(at.to_vec()) * Ivl::from(*w);
                (*w > 0.0).then(|| in_frame(v, *w))
            })
            .collect(),
    }
}

/// A net over one knot rectangle.
struct Stretch {
    /// Where it runs along each axis.
    place: Vec3<Ivl>,
    /// Its derivative in each parameter times its weight there; zero along one of degree 0.
    rates: [Vec3<Ivl>; 2],
}

/// The net of control points `h` (rows along the first of `axes`, each its knots and its degree)
/// over each of its knot rectangles, by convex hulls: the points acting there hold the surface
/// `S`, and their differences over the knots hold the derivatives `A'` and `w'` of the products
/// and the weight, so `w S' = A' - S w'` (read from a point of the piece, which keeps a rational
/// one tight). `None` where the counts do not fit.
fn stretches(h: &[Weighted], axes: [(&[f64], usize); 2]) -> Option<Vec<Stretch>> {
    let [(us, p), (vs, q)] = axes;
    let spans = |t: &[f64], p: usize| -> Vec<usize> {
        let last = t.len().saturating_sub(p + 1);
        (p..last)
            .filter(|k| matches!((t.get(*k), t.get(k + 1)), (Some(a), Some(b)) if a < b))
            .collect()
    };
    let cols = vs.len().checked_sub(q + 1)?;
    let mut out = Vec::new();
    for i in spans(us, p) {
        for j in spans(vs, q) {
            let &(first, w) = h.get((i - p) * cols + j - q)?;
            let o = first.map(|x| Ivl::from((x / w).mid()));
            let point = |a: usize, b: usize| -> Option<Weighted> {
                let &(c, w) = h.get(a * cols + b)?;
                Some((c - o * w, w))
            };
            // the step from the point `k` to the next, over its knots
            let step = |(t, p): (&[f64], usize), k: usize, a: Weighted, b: Weighted| {
                #[allow(clippy::cast_precision_loss)] // a degree
                let p1 = Ivl::from(p as f64);
                let by = p1 / (Ivl::from(*t.get(k + p + 1)?) - Ivl::from(*t.get(k + 1)?));
                Some(((b.0 - a.0) * by, (b.1 - a.1) * by))
            };
            let join = |s: Option<Weighted>, d: Weighted| {
                Some(s.map_or(d, |s| (s.0.hull(d.0), s.1.hull(d.1))))
            };
            let mut place: Option<Vec3<Ivl>> = None;
            let mut steps: [Option<Weighted>; 2] = [None; 2];
            for a in i - p..=i {
                for b in j - q..=j {
                    let c = point(a, b)?;
                    let at = c.0 / c.1;
                    place = Some(place.map_or(at, |s| s.hull(at)));
                    if a < i {
                        steps[0] = join(steps[0], step((us, p), a, c, point(a + 1, b)?)?);
                    }
                    if b < j {
                        steps[1] = join(steps[1], step((vs, q), b, c, point(a, b + 1)?)?);
                    }
                }
            }
            let place = place?;
            let still = (Vec3::ZERO.map(Ivl::from), Ivl::from(0.0));
            out.push(Stretch {
                place: place + o,
                rates: steps.map(|s| {
                    let (d, w) = s.unwrap_or(still);
                    d - place * w
                }),
            });
        }
    }
    Some(out)
}

/// The diagonal of the box about `n`'s control points: how far any section of its spans
/// can reach from a point of it.
fn net_size(n: &scx_nurbs_surface::NurbsSurface<3>) -> f64 {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in n.points().points() {
        for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(*x);
            *h = h.max(*x);
        }
    }
    Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).length()
}

/// A section's curve, the span of it that is the cut, and whether it runs from the edge's point
/// to the rail's end.
type Placed = (Curve, Extent1d, bool);

/// The edge's ends, and the rails' ends (rail 0's start and end, then
/// rail 1's).
fn spots(p: &Pieces<'_>) -> ([Point3; 2], [Point3; 4]) {
    let [r0, r1] = p.rails;
    let rail_end = |r: &FaceRail, k: usize| {
        let o = r.over();
        r.curve().point(if k == 0 { o.min() } else { o.max() })
    };
    (
        p.tips,
        [
            rail_end(r0, 0),
            rail_end(r0, 1),
            rail_end(r1, 0),
            rail_end(r1, 1),
        ],
    )
}

/// The caps' sections of each support, from the edge's point to the rail's end, support 0's
/// at the start and the end of the edge, then support 1's ([`section`]); `None` where one is
/// not found.
///
/// # Errors
///
/// A spent budget or a stop (PF1489): the inversions that place the section's ends are metered
/// and cancelled by the caller's.
fn sections(
    p: &Pieces<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Placed>>, InsertError> {
    let (Some(sa), Some(sb)) = (p.supports.first(), p.supports.get(1)) else {
        return Ok(None);
    };
    let ([a0, a1], [e00, e01, e10, e11]) = spots(p);
    let caps_on = p.frames.map(|f| Surface::Plane(Plane::new(f)));
    let mut cuts = Vec::with_capacity(4);
    for (s, ends_j) in [(sa, [e00, e01]), (sb, [e10, e11])] {
        for (cap, (from, to)) in caps_on.iter().zip([a0, a1].into_iter().zip(ends_j)) {
            let Some(cut) = section(s, cap, (from, to), p.res, budget, stop)? else {
                return Ok(None);
            };
            cuts.push(cut);
        }
    }
    Ok(Some(cuts))
}

/// The section of the support `s` by the cap's plane `cap`, from `from` (the edge's point)
/// to `to` (the rail's end): a line on a plane, else the closed form's curve whose span holds
/// both, over the piece between them, and whether the curve runs from `from` to `to`.
fn section(
    s: &Surface,
    cap: &Surface,
    (from, to): (Point3, Point3),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, InsertError> {
    if let Surface::Plane(_) = s {
        let plane = (|| {
            Some((
                Curve::Line(Line::through(from, to).ok()?),
                Extent1d::new(0.0, 1.0)?,
                true,
            ))
        })();
        return Ok(plane);
    }
    let tol = res.approx().mm();
    // The foot's uv; a spent budget or a set stop ends the build, an undecided foot is none
    // and any other failure is the build's refusal (row `PF1555`).
    let mut uv = |surface: &Surface, q: Point3| -> Result<Option<Point2>, InsertError> {
        let inverted = surface.invert(q, None, None, budget, stop);
        Ok(crate::foot::on_surface(inverted)?.map(|i| i.foot().at))
    };
    let mut around = |surface: &Surface| -> Result<Option<Extent2d>, InsertError> {
        let (Some(a), Some(b)) = (uv(surface, from)?, uv(surface, to)?) else {
            return Ok(None);
        };
        let pad = 0.5 * ((a.x - b.x).abs().max((a.y - b.y).abs())) + tol;
        Ok(Extent2d::from_bounds(
            a.x.min(b.x) - pad,
            a.y.min(b.y) - pad,
            a.x.max(b.x) + pad,
            a.y.max(b.y) + pad,
        ))
    };
    // a NURBS support is its net over its own domain only: the box about the two ends,
    // padded, is cut to it, as the closed form answers only inside that domain (row PF1986,
    // w 1 h 1.5 r 3: the caps stand far past the edge's ends, and the pad reached past the
    // continued wall's edge)
    let se = match s {
        Surface::Nurbs(n) => around(s)?.and_then(|e| e.intersect(n.domain())),
        _ => around(s)?,
    };
    // a NURBS support's section by the cap (an extrusion's carried generator) is answered only
    // for whole spans, so the cap's box is grown by the net's size to hold them (PF1302)
    let ce = match s {
        Surface::Nurbs(n) => around(cap)?.and_then(|e| e.expanded(net_size(n))),
        _ => around(cap)?,
    };
    let boxes = (se, ce);
    let (Some(se), Some(ce)) = boxes else {
        return Ok(None);
    };
    let got = analytic::intersect(s, &se, cap, &ce, [Accuracy::ZERO; 2], res);
    let Closed::Solved(Intersection::Pieces { curves, .. }) = got else {
        return Ok(None);
    };
    // Each end's place on a piece: certified for a NURBS piece (a carried generator), under the
    // caller's budget and stop; a spent budget or a stop ends the build.
    let mut at = |curve: &Curve, span: &Extent1d, q: Point3| -> Result<Option<f64>, InsertError> {
        match curve.invert_within(q, Some(span), budget, stop) {
            Ok(f) => {
                let f = f.foot();
                Ok((f.distance <= tol).then_some(f.at))
            }
            Err(scx_curve::CurveError::Exhausted(x)) => Err(InsertError::from(x)),
            Err(scx_curve::CurveError::Stopped) => Err(InsertError::from(Stopped)),
            Err(_) => Ok(None),
        }
    };
    for piece in curves {
        let (Some(t0), Some(t1)) = (
            at(&piece.curve, &piece.span, from)?,
            at(&piece.curve, &piece.span, to)?,
        ) else {
            continue;
        };
        let Some(over) = Extent1d::new(t0.min(t1), t0.max(t1)) else {
            continue;
        };
        return Ok(Some((piece.curve, over, t0 <= t1)));
    }
    Ok(None)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The plane `z = 0` as one bilinear NURBS patch over `[-50, 50]^2`: a support whose foot
    /// is a certified search, charged to a budget and polled against a stop.
    fn net_plane() -> Surface {
        let knots = || KnotVector::new(1, vec![-50.0, -50.0, 50.0, 50.0]).unwrap();
        let points = vec![
            [-50.0, -50.0, 0.0],
            [-50.0, 50.0, 0.0],
            [50.0, -50.0, 0.0],
            [50.0, 50.0, 0.0],
        ];
        let net = Net::new(2, 2, points).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    /// Row `PF6026`: the space past an edge's end at `y = 10`, a box from `y = 9` to 13, holds
    /// nothing of a block that ends there, and something of one 1 longer; the point read is
    /// outside both.
    #[test]
    fn a_body_that_reaches_past_the_end_is_not_proved_clear_of_it() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let doc = scx_brep::Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let within =
            Extent3d::from_corners(Point3::new(0.0, 9.0, 0.0), Point3::new(5.0, 13.0, 5.0))
                .unwrap();
        for (long, clear) in [(10.0, true), (11.0, false)] {
            let size = [10.0, long, 10.0].map(scx_num::units::Length::from_mm);
            let body = scx_testkit::bodies::made::block(&Frame::WORLD, size, &doc)
                .unwrap()
                .body;
            let end = (Point3::new(0.0, 10.0, 5.0), Vec3::Y);
            let inside = Point3::new(1.0, 12.0, 1.0);
            let got = nothing_past(&body, &within, end, inside, &mut Budget::unlimited(), &cx);
            assert_eq!(got.unwrap(), clear, "{long} long");
        }
    }

    /// Row `PF6026`: past an end where the edge leaves along x and then turns, `(t, t^2 / 4)`,
    /// the plane square to it at `t = 1` comes back to `x = -0.375` at `y = 3`, though its point
    /// on the edge stands 1 ahead; one square to a straight edge stays 1 ahead.
    #[test]
    fn a_cap_past_a_turning_edge_can_come_back_before_the_end() {
        let least = |to: Point3| {
            let foot = Point3::new(1.0, if to.x < 0.0 { 0.25 } else { 0.0 }, 0.0);
            let side = Curve::Line(Line::through(foot, to).unwrap());
            least_along(&side, Extent1d::new(0.0, 1.0).unwrap(), Vec3::X)
        };
        let end = past(Point3::ORIGIN, Vec3::X, 1e-8, 10.0);
        let back = least(Point3::new(-0.375, 3.0, 0.0));
        assert!((back + 0.375).abs() < 1e-9 && back < end, "{back}");
        assert!(least(Point3::new(1.0, 3.0, 0.0)) > end);
    }

    /// PF1489: the inversions that place a section's ends on a curved support are metered by
    /// the caller's budget and cancelled by its stop, not an unlimited one of their own.
    #[test]
    fn a_sections_ends_are_placed_under_the_callers_budget_and_stop() {
        let support = net_plane();
        let cap = Surface::Plane(Plane::new(Frame::WORLD));
        let ends = (Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        let res = scx_brep::Document::default().resolution();
        let ok = section(
            &support,
            &cap,
            ends,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(ok.is_ok(), "{ok:?}");
        let spent = section(&support, &cap, ends, res, &mut Budget::new(0), &Stop::new());
        assert!(matches!(spent, Err(InsertError::Exhausted(_))), "{spent:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = section(&support, &cap, ends, res, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }

    /// A wall along `x` from `x0`, 10 long, its section in `(y, z)` straight between flats:
    /// `ramps` cubic pieces `wide` wide from `y = 1/2 - ramps wide / 2`, each easing `high` up or
    /// back down, from `y = 0` to 3.
    fn ramped(x0: f64, ramps: u32, wide: f64, high: f64) -> Surface {
        let start = 0.5 - 0.5 * f64::from(ramps) * wide;
        let mut ys = vec![0.0];
        ys.extend((0..=ramps).map(|k| start + f64::from(k) * wide));
        ys.push(3.0);
        let mut section = vec![[0.0, 0.0]];
        let mut z = 0.0;
        for (k, w) in ys.windows(2).enumerate() {
            let (a, b) = (w[0], w[1]);
            let to = if k == 0 || k + 2 == ys.len() {
                z
            } else {
                high - z
            };
            let third = (b - a) / 3.0;
            section.extend([[a + third, z], [b - third, to], [b, to]]);
            z = to;
        }
        let mut knots = vec![ys[0]];
        for y in &ys {
            knots.extend([*y; 3]);
        }
        knots.push(3.0);
        let points: Vec<[f64; 3]> = [x0, x0 + 10.0]
            .into_iter()
            .flat_map(|x| section.iter().map(move |[y, z]| [x, *y, *z]))
            .collect();
        let net = Net::new(2, section.len(), points).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap();
        let across = KnotVector::new(3, knots).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, net, None).unwrap(),
        ))
    }

    /// Whether 3 along `wall` is proved between `edge` and the line `y = 3`, both from `x0`.
    fn three(wall: &Surface, edge: &Curve, over: Extent1d, x0: f64) -> bool {
        let rail = Curve::Line(Line::new(Point3::new(x0, 3.0, 0.0), Vec3::X).unwrap());
        let ten = Extent1d::new(0.0, 10.0).unwrap();
        keeps_distance(wall, (edge, over), (&rail, ten, None), 0.0, 3.0, 5e-6) == Some(true)
    }

    fn straight(x0: f64) -> (Curve, Extent1d) {
        let line = Line::new(Point3::new(x0, 0.0, 0.0), Vec3::X).unwrap();
        (Curve::Line(line), Extent1d::new(0.0, 10.0).unwrap())
    }

    /// 134 km out, where a coordinate's rounding is 3e-8.
    const FAR: f64 = 134_217_728.0;
    /// `2^-20`.
    const HIGH: f64 = 1.0 / 1_048_576.0;

    /// Row `PF6003`: 128 ramps of `2^-20` over `1e-5` stand in a slab thinner than the rounding of
    /// the coordinates that far out, and make the section at least `128 (hypot(1e-5, 2^-20) -
    /// 1e-5) = 5.8e-6` longer than 3, more than the tolerance.
    #[test]
    fn a_wall_of_ramps_inside_the_allowance_is_not_flat() {
        for x0 in [0.0, FAR] {
            let (edge, over) = straight(x0);
            let wall = ramped(x0, 128, 1e-5, HIGH);
            assert!(!three(&wall, &edge, over, x0), "from {x0}");
            assert!(
                three(&ramped(x0, 128, 1e-5, 0.0), &edge, over, x0),
                "flat from {x0}"
            );
        }
    }

    /// Row `PF6003`: one ramp of `2^-20` over 1/2, its slope at most 3e-6, makes the section 1e-11
    /// longer: the 3 is kept, near the origin and far from it.
    #[test]
    fn a_near_plane_wall_moved_far_off_reads_as_it_does_at_home() {
        for x0 in [0.0, FAR] {
            let (edge, over) = straight(x0);
            let wall = ramped(x0, 1, 0.5, HIGH);
            assert!(three(&wall, &edge, over, x0), "from {x0}");
        }
    }

    /// Row `PF6003`: an edge within `1e-6` of straight whose tangent turns by a tenth: square to
    /// it the rail stands `3 hypot(1, 1/10)` away, 0.015 more than 3, on a wall exactly flat.
    #[test]
    fn an_edge_that_turns_inside_a_thin_slab_does_not_keep_the_distance() {
        let wall = ramped(0.0, 1, 0.5, 0.0);
        let edge = |high: f64| {
            let points = vec![
                [0.0; 3],
                [5.0, 0.0, 0.0],
                [5.00001, high, 0.0],
                [10.0, high, 0.0],
            ];
            let knots = KnotVector::new(1, vec![0.0, 0.0, 5.0, 5.00001, 10.0, 10.0]).unwrap();
            let c = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            Curve::Nurbs(std::sync::Arc::new(c))
        };
        let over = Extent1d::new(0.0, 10.0).unwrap();
        assert!(three(&wall, &edge(0.0), over, 0.0));
        assert!(!three(&wall, &edge(1e-6), over, 0.0));
    }

    /// Row `PF6003`: a rational net of the plane `z = 0`, its weights in no product of a
    /// row's and a column's, is read as the plane.
    #[test]
    fn a_flat_wall_with_unequal_weights_is_flat() {
        let knots = |to: f64| KnotVector::new(1, vec![0.0, 0.0, to, to]).unwrap();
        let points = vec![
            [0.0; 3],
            [0.0, 4.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 4.0, 0.0],
        ];
        let net = Net::new(2, 2, points).unwrap();
        let weights = Net::new(2, 2, vec![1.0, 1.0, 1.0, 1.25]).unwrap();
        let wall = NurbsSurface::new(knots(10.0), knots(4.0), net, Some(weights)).unwrap();
        let (edge, over) = straight(0.0);
        let wall = Surface::Nurbs(std::sync::Arc::new(wall));
        assert!(three(&wall, &edge, over, 0.0));
    }

    /// A cone about `+-z` (`up` its axis's sign), its frame's origin `h` along the axis from
    /// the point `z = 0`, of stored radius `r` there and half-angle `a`.
    fn cone(up: f64, h: f64, r: f64, a: f64) -> Cone {
        let axis = Vec3::new(0.0, 0.0, up);
        let origin = Point3::new(0.0, 0.0, up * h);
        let frame = Frame::new(origin, axis, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let radius = scx_num::units::Length::from_mm(r);
        Cone::new(frame, radius, a, Sense::Forward).unwrap()
    }

    /// Two cones stored far off whose radii at the waist are 7.49999445 and 7.50000666 by the
    /// exact arithmetic of their numbers, though both read 7.5 when each product is rounded
    /// first (review 1315N): they are no mirror images. The same pair stored at the waist is
    /// one, and is not one from the first radius that differs by more than the tolerance.
    #[test]
    fn cones_stored_far_off_are_mirror_images_only_where_their_numbers_decide_it() {
        let a = 0.099_668_652_491_162_04;
        let at = Point3::new(7.5, 0.0, 0.0);
        let plane = (at, Vec3::new(0.0, 0.0, 1.0));
        let tol = Resolution::DEFAULT.approx().mm();
        let gap = |one: &Cone, two: &Cone| mirror_gap(one, two, plane, 12.0);
        let far = [
            cone(1.0, 1e12, 100_000_000_007.5, a),
            cone(-1.0, 1_000_000_000_002.0, 100_000_000_007.700_01, a),
        ];
        assert!(gap(&far[0], &far[1]) > 1.2e-5);
        // nor is the first with its own image, which its numbers do not place there
        let image = cone(-1.0, 1e12, 100_000_000_007.5, a);
        assert!(gap(&far[0], &image) > tol);
        for h in [0.0, 12.0, 1e3] {
            let r = 7.5 + h * scx_num::fmath::tan(a);
            let one = cone(1.0, h, r, a);
            let near = gap(&one, &cone(-1.0, h, r, a));
            assert!(near < 1e-11, "{h}: {near}");
            let off = gap(&one, &cone(-1.0, h, r + 1.5 * tol, a));
            assert!(off > tol && off < 2.0 * tol, "{h}: {off}");
        }
    }

    /// Two edges cut 7e-6 short of the vertex they share, on either side of it: each is taken
    /// to the one plane through the vertex, not to a plane of its own.
    #[test]
    fn both_ends_at_a_mitre_are_taken_to_the_vertex_s_plane() {
        let wall = cone(1.0, 0.0, 7.5, 0.1);
        let at = Point3::new(7.5, 0.0, 0.0);
        for side in [1.0, -1.0] {
            let along = Vec3::new(0.1, 0.0, side);
            let m = Mitred {
                vertex: VertexId::from_raw(0),
                cut: Cut {
                    at,
                    normal: Vec3::new(0.0, 0.0, side),
                },
                cones: [wall, wall],
                square: Vec3::new(0.0, 1.0, 0.0),
            };
            let spine = Curve::Line(Line::new(at, along).unwrap());
            let on = m.station(&spine, 7e-6, 1e-6).unwrap();
            assert!((spine.point(on) - at).length() < 1e-15, "{on}");
            // an edge along the plane crosses it nowhere
            let flat = Curve::Line(Line::new(at, Vec3::new(1.0, 0.0, 0.0)).unwrap());
            assert!(m.station(&flat, 1.0, 1e-6).is_none());
        }
    }

    /// Two edges stored `2^35` away from the vertex they share, whose parameters there are a
    /// step of `2^-17` apart: neither has a station on the shared plane, one stopping 3.8e-6
    /// short on either side. Both caps are the one plane through the vertex all the same, and
    /// both edges end on it.
    #[test]
    fn caps_at_a_mitre_are_one_plane_where_no_parameter_reaches_it() {
        let (h, u) = (34_359_738_368.0, 1.0 / 131_072.0);
        let wall = cone(1.0, 0.0, 7.5, 0.1);
        let at = Point3::new(7.5, 0.0, 0.5 * u);
        let ends = [(1.0, -h), (-1.0, h + u)].map(|(side, z)| {
            let m = Mitred {
                vertex: VertexId::from_raw(0),
                cut: Cut {
                    at,
                    normal: Vec3::new(0.0, 0.0, side),
                },
                cones: [wall, wall],
                square: Vec3::new(0.0, 1.0, 0.0),
            };
            let from = Point3::new(7.5 - h / 8.0, 0.0, z);
            let spine = Curve::Line(Line::new(from, Vec3::new(0.125, 0.0, side)).unwrap());
            let on = m.station(&spine, h, 5e-6).unwrap();
            assert_eq!((spine.point(on).z - at.z).abs(), 0.5 * u);
            // the start of the one edge and the end of the other: both frames face up
            capped_at(&spine, on, Vec3::new(0.0, 0.0, 1.0), Some(&m)).unwrap()
        });
        for (tip, frame) in ends {
            assert_eq!(frame.origin(), at);
            assert_eq!(tip.z, at.z);
            assert!((tip - at).length() < 1e-6, "{tip:?}");
        }
        assert_eq!(ends[0], ends[1]);
    }
}
