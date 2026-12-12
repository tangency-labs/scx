// Written for solidcorex. Apache-2.0.

//! The roll-on past a smooth seam (row `BL47b`): where a run's rail crosses a G1 seam of
//! its support onto an earlier round and the ball rolls on across it (a certified smooth
//! leave, [`crate::Leave::smooth`]), the round between the crossing and the chain's join is
//! a second piece on the next link's supports, the shared face and the round.
//!
//! The pin's order of work (`ProcessRollOver`, `Recovery::segments`): split the run at the
//! crossing, keep the piece before it, swap the support across the seam for the face beyond
//! and retrace from the crossing. Here the piece is traced as its own run, on the run's own
//! spine (its stations are the run's), its first station solved at the crossing from the
//! run's feet there and marched to the join, where it must reach the next link's section
//! with both rails on their faces. Nothing is extended or guessed: a piece whose first ball
//! is not the run's ball at the crossing, or whose march leaves a face or runs out before the
//! join, is not built, and the plan refuses the call by name ([`TraceError::RollOn`]).
//!
//! The same march takes a piece to the run's own end where the chain ends past the seam
//! (row `PF1002`, [`Toward::End`]): the pin's rollover before an End at a smooth vertex
//! (`end_awaits_rollover`). The plan decides it from the body alone (the seam is at the end's
//! vertex, between two surfaces, short of the End's plane) and traces the piece once; the
//! piece runs to the edge's end, the End's plane, and the End's cap cuts it there.

use std::sync::Arc;

use super::neighbour::side_across;
use super::{FOCAL, Run, TraceEnd, Tracer, curvature_toward, placeholder};
use scx_brep::{Brep, EdgeId, FaceId, UvSide, VertexId};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, RailSpan, Side, Size, Spine, Support, rail_curve};

use crate::TraceError;
use crate::chain::curve_of;

/// Where a run rolls on: the crossing's spine parameter `t`, the run's `end` (0 or 1) it
/// rolls on toward, the edge's `vertex` there, and the round `onto` past the seam.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Crossing {
    pub(crate) t: f64,
    pub(crate) end: usize,
    pub(crate) vertex: VertexId,
    pub(crate) onto: FaceId,
    /// The rail that crosses: its support is the one swapped for the round's.
    pub(crate) rail: usize,
    /// What the piece past the crossing runs to.
    pub(crate) to: Toward,
    /// Row `PF2075`: where the crossing is over a slight crease, the ball's certified swing
    /// there (its size times the faces' turn, within the body's zone, ruled 12-08): the
    /// piece's first ball is the run's turned over the crease ([`over_crease`]), matched
    /// within the tolerance alone. 0 across a smooth seam.
    pub(crate) swing: f64,
}

/// What a roll-on's piece runs to past its crossing, the one place its target is named.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Toward {
    /// The chain's join at the crossing's vertex (row `BL47b`): the piece is marched to the
    /// run's own end there, both rails on their faces, where the next link's section takes it on
    /// (at a turned joint the section of the run's spine that holds the next link's ball, row
    /// `PF1001`).
    Join,
    /// The run's own end past the crossing's vertex, where the chain ends (row `PF1002`: an
    /// End at a smooth vertex; a free end): the piece is marched to the edge's end there, the
    /// station square to the edge at the vertex (the End's plane), both rails on their faces,
    /// where the end's cap cuts it (the pin's rollover ends both rails on the plane again).
    End,
}

/// The piece of `run` past its smooth crossing `at`, on the supports of `next` (the chain's
/// link across `at.vertex`): its rail on the face the two runs share continues `run`'s
/// there, and its other rail runs on `at.onto` from the seam. `None` where the piece is not
/// the roll-on: the runs share no face, `next` is not on `at.onto`, the first ball is not
/// `run`'s at the crossing, a foot starts off its face, or the march does not reach the join
/// with both rails on their faces.
///
/// # Errors
///
/// The march's own ([`TraceError::Station`], [`TraceError::Rail`], [`TraceError::Folds`],
/// [`TraceError::Stalled`], [`TraceError::TooTight`]), the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub(crate) fn piece(
    body: &Brep,
    run: &Run,
    next: &Run,
    at: Crossing,
    tol: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    // the shared face keeps its slot; the other slot's support is the round's, as `next`
    // holds it
    let Some(n) = next.faces().iter().position(|f| *f == at.onto) else {
        return Ok(None);
    };
    let keep = match (0..2).find(|&j| next.faces().contains(pick(&run.faces(), j))) {
        Some(keep) => keep,
        // row PF1495 (the pin's #15767 case 2): `next` rolled over whole onto `at.onto`
        // (`crate::tangent_roll`), so the runs share no face; the leaving rail's slot is
        // swapped, and the kept face runs on smoothly into `next`'s other face across an edge
        // at the join, where the two balls are one
        None if rolled_onto(body, next, at.onto)
            && smooth_at(
                body,
                *pick(&run.faces(), 1 - at.rail),
                *pick(&next.faces(), 1 - n),
                at.vertex,
                scale,
                budget,
                stop,
            )? =>
        {
            1 - at.rail
        }
        None => return Ok(None),
    };
    let swap = 1 - keep;
    let kept = *pick(&run.faces(), keep);
    if *pick(&run.faces(), swap) == at.onto
        || (*pick(&next.faces(), 1 - n) != kept && next.faces().contains(&kept))
    {
        return Ok(None);
    }
    let round = pick(next.blend().supports(), n);
    // equal setbacks held at every station (80 "BL54c as built") are held on the piece too: a
    // run between planes keeps them by its offsets, which the round's wedge does not
    let size = match next.blend().size() {
        held @ Size::Setbacks(_) => held,
        _ => run.blend().size(),
    };
    let side = round.side();
    match march_piece(
        body, run, size, at, swap, side, tol, scale, false, budget, stop,
    )? {
        Some(p) if p.whole => Ok(Some(p.run)),
        _ => Ok(None),
    }
}

/// Row `PF2010`: whether the whole `piece` of a roll-on across both seams joins `next` at
/// `at.vertex` though its kept face (slot `kept`) is not `next`'s: `next`'s edge ends at the
/// vertex, its faces are the piece's with the kept one replaced by the face across a smooth
/// edge of it there, and the piece's ball at the join is `next`'s ball at its end there
/// (centre and both feet within the tolerance and the two stations' bounds). The kept foot is
/// then on both faces, on their seam: the kept rail reaches its seam at the join itself, so
/// no second piece is left to roll on across it. A seam crossed before the join is the
/// march's exit (the two-piece route); a foot short of the seam at the join is not one ball
/// with `next`'s.
///
/// # Errors
///
/// As [`smooth_at`], and the budget's.
#[allow(clippy::too_many_arguments)]
fn joins_across_kept_seam(
    body: &Brep,
    piece: &Run,
    next: &Run,
    kept: usize,
    at: Crossing,
    tol: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (pf, nf) = (piece.faces(), next.faces());
    let other = 1 - kept;
    let (kf, g) = (*pick(&pf, kept), *pick(&nf, kept));
    if kf == g || pick(&pf, other) != pick(&nf, other) {
        return Ok(false);
    }
    let Some(j) = body
        .edge(next.edge())
        .and_then(|x| x.ends().iter().position(|v| *v == at.vertex))
    else {
        return Ok(false);
    };
    if !smooth_at(body, kf, g, at.vertex, scale, budget, stop)? {
        return Ok(false);
    }
    let ball = |run: &Run, t: f64| {
        let [s0, s1] = run.blend().supports();
        run.blend()
            .station_from(t, [s0.rail().point(t), s1.rail().point(t)])
            .ok()
    };
    let (Some(&tp), Some(&tn)) = (piece.lims.get(at.end), next.lims.get(j)) else {
        return Ok(false);
    };
    budget.charge(2)?;
    let (Some(a), Some(b)) = (ball(piece, tp), ball(next, tn)) else {
        return Ok(false);
    };
    let near = tol + a.bound() + b.bound();
    Ok((a.centre() - b.centre()).length() <= near
        && a.feet()
            .iter()
            .zip(b.feet())
            .all(|(p, q)| (*p - q).length() <= near))
}

/// Whether `next` runs on `face` though its edge is not on it: it rolled over whole onto that
/// face ([`crate::tangent_roll`], row `PF1495`).
fn rolled_onto(body: &Brep, next: &Run, face: FaceId) -> bool {
    body.edge(next.edge())
        .is_some_and(|x| !x.fins().any(|fin| fin.face == face))
}

/// Whether faces `a` and `b` meet at `v` across an edge that is smooth (row `PF1495`).
///
/// # Errors
///
/// The budget's and the stop's, and a refused read of the edge's sides.
fn smooth_at(
    body: &Brep,
    a: FaceId,
    b: FaceId,
    v: VertexId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(false);
    };
    for x in vertex.edges() {
        let faces: Vec<FaceId> = x.fins().map(|f| f.face).collect();
        if !(faces.contains(&a) && faces.contains(&b)) {
            continue;
        }
        return match crate::plan::character(body, x.id(), size, budget, stop) {
            Ok(c) => Ok(c == crate::plan::Character::Smooth),
            Err(crate::PlanError::Exhausted(e)) => Err(TraceError::Exhausted(e)),
            Err(crate::PlanError::Stopped) => Err(TraceError::Stopped),
            Err(crate::PlanError::Read { cause, .. }) => Err(cause),
            // `character` refuses with no other cause
            Err(_) => Err(TraceError::NoEdge { edge: x.id() }),
        };
    }
    Ok(false)
}

/// Row `PF2075` (ruled 12-08): the ball `before` of a run whose rail `swap` reaches a
/// slight crease, turned onto the face past it (`onto`, its foot's parameters `uv` there,
/// the crease's point the run's foot): its centre and feet, the prediction the piece's first
/// ball must match within the tolerance and the two stations' bounds.
///
/// The ball stays in its section (square to the spine's tangent `spine`) and on the kept
/// face's offset: its centre moves along the line both hold, `w`, by the `λ` that puts it the
/// run's offset off the new face's tangent plane at the crease's point, the ball's certified
/// swing over the crease (`r` times the faces' turn there across a convex crease, within the
/// body's zone by the plan's test). The kept foot moves with the centre; the new foot is the
/// centre's along the new face's normal. Linear in the faces' tangent planes, the piece's own
/// station then solved on the faces themselves.
///
/// `None` where the new face's normal is not read there or the kept face's offset runs
/// parallel to the new face's tangent plane in the section (no turned ball).
fn over_crease(
    before: &scx_surface::blend::Station,
    onto: &scx_surface::Surface,
    uv: scx_num::vector2d::Point2,
    swap: usize,
    spine: scx_num::vector3d::Vec3,
) -> Option<(scx_num::vector3d::Point3, [scx_num::vector3d::Point3; 2])> {
    let keep = 1 - swap;
    let c = before.centre();
    let feet = before.feet();
    let (kept_foot, x) = (*pick(&feet, keep), *pick(&feet, swap));
    let r = *pick(&before.offsets(), swap);
    let to_kept = c - kept_foot;
    let n_kept = to_kept / to_kept.length();
    let w = n_kept.cross(spine);
    let w = w / w.length();
    let n = onto.normal(uv, [Approach::Above; 2])?.as_vec();
    // the new face's normal toward the ball, as the run's on the face it leaves
    let n = if n.dot(c - x) < 0.0 { -n } else { n };
    let along = w.dot(n);
    if !(along.abs() > f64::EPSILON) {
        return None;
    }
    let lambda = (r - (c - x).dot(n)) / along;
    let centre = c + w * lambda;
    let moved = [kept_foot + w * lambda, centre - n * r];
    let turned = if keep == 0 {
        moved
    } else {
        [moved[1], moved[0]]
    };
    Some((centre, turned))
}

/// A piece of a roll-on as marched: whole where both rails reach the join on their faces,
/// else one rail leaves its face first (at a [`TraceEnd::Boundary`]), the other reaching the
/// join: the rolled-on rail, or (row `PF1929`, where the march lets it) the kept one.
pub(crate) struct Marched {
    pub(crate) run: Run,
    pub(crate) whole: bool,
    /// The rail that left its face before the join, where one did (not at a free end).
    pub(crate) left: Option<usize>,
}

/// The piece of `run` past `at` with slot `swap`'s support swapped for the face `at.onto`'s
/// surface on `side`, marched to the join (the module docs). `None` where it is not a
/// roll-on piece: `run`'s kept rail does not run on to the join, the first ball is not the
/// run's, a foot starts off its face, or the march leaves the faces otherwise than by the
/// rolled-on rail alone.
///
/// With `kept_may_leave` (row `PF1929`, a roll-on across both seams at a join, [`chained`]),
/// the kept rail may leave its face before the join instead, across the seam of its own side
/// that `run`'s kept rail crossed too: the piece runs from `at` to the join all the same (its
/// kept face's surface continued past that seam), and is not whole; the rail's own crossing
/// on the piece is read after ([`crate::leave::leaves_in`]).
#[allow(clippy::too_many_arguments)]
fn march_piece(
    body: &Brep,
    run: &Run,
    size: Size,
    at: Crossing,
    swap: usize,
    side: Side,
    tol: f64,
    scale: f64,
    kept_may_leave: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Marched>, TraceError> {
    let e = run.edge();
    let keep = 1 - swap;
    let kept = *pick(&run.faces(), keep);
    if kept == at.onto {
        return Ok(None);
    }
    let faces = if keep == 0 {
        [kept, at.onto]
    } else {
        [at.onto, kept]
    };
    let (edge_curve, edge_t) = curve_of(body, e)?;
    let kept_end = pick(&run.ends(), keep).get(at.end).copied();
    let limit = match at.to {
        // the run's rail on the shared face runs on to the join: the ball crosses there whole,
        // and the piece runs to the run's end, the join's section (row PF1001: at a turned joint
        // not the edge's end, but the section holding the next link's ball)
        Toward::Join if kept_end == Some(TraceEnd::Join { vertex: at.vertex }) => {
            run.lims.get(at.end).copied()
        }
        // row PF1929: the run's kept rail left its face too before the join (across its own
        // side's seam there), so the piece still runs to the join's section
        Toward::Join if kept_may_leave && matches!(kept_end, Some(TraceEnd::Boundary { .. })) => {
            run.lims.get(at.end).copied()
        }
        // row PF1602: the run's march stalled past the crossing, the ball on the support the
        // rail left meeting a limit point of the sections ([`Run::stall`]): the kept rail's
        // way to the join is the piece's, run to the join's section
        Toward::Join
            if matches!(kept_end, Some(TraceEnd::RunsOut { .. }))
                && run.stall(at.end).is_some() =>
        {
            run.lims.get(at.end).copied()
        }
        // the run's rail on the kept face ran on past the vertex: the piece runs to the
        // End's plane, square to the edge at its end, where the cap cuts both
        Toward::End if matches!(kept_end, Some(TraceEnd::RunsOut { .. })) => {
            edge_t.get(at.end).copied()
        }
        // a free end (row PF953): the run's rail on the kept face left it; the piece runs on
        // to the run's own limit there, until both rails leave their faces as the run's did,
        // for the end faces round the vertex to cut
        Toward::End if matches!(kept_end, Some(TraceEnd::Boundary { .. })) => {
            run.lims.get(at.end).copied()
        }
        _ => None,
    };
    let free = at.to == Toward::End && matches!(kept_end, Some(TraceEnd::Boundary { .. }));
    let Some(limit) = limit else {
        return Ok(None);
    };
    let join = (at.to == Toward::Join).then_some(at.vertex);
    let dir = if at.end == 1 { 1.0 } else { -1.0 };
    if !((limit - at.t) * dir > 0.0) {
        return Ok(None);
    }

    // the run's ball at the crossing, from its own rails' points there
    let own = run.blend();
    let [r0, r1] = own.supports();
    budget.charge(1)?;
    let Ok(before) = own.station_from(at.t, [r0.rail().point(at.t), r1.rail().point(at.t)]) else {
        return Ok(None);
    };
    // the seeds: the shared face's foot as it is, the seam foot found on the round
    let round = body.face(at.onto).ok_or(TraceError::NoFoot {
        edge: e,
        face: at.onto,
    })?;
    if !round.is_region_proved() {
        return Err(TraceError::RegionUnproved { face: at.onto });
    }
    budget.charge(1)?;
    let seam_foot = *pick(&before.feet(), swap);
    let Ok(inv) = round.surface().invert(seam_foot, None, None, budget, stop) else {
        return Ok(None);
    };
    let kept_uv = *pick(&before.uv(), keep);
    let seeds = if keep == 0 {
        [kept_uv, inv.foot().at]
    } else {
        [inv.foot().at, kept_uv]
    };
    let kept_s = pick(own.supports(), keep);
    // row PF2730: the round rolled onto is often an earlier round, whose points are exactly
    // its net at the same `uv`: the station's proof reads the net, as the trace's own rolled
    // supports do ([`crate::geom::exact_net`]), and the piece on it is the pin's sampled
    // trace as theirs is (`Owed::TraceOnRound`, row `PF80`: a rail on the net crosses a knot
    // line at each of its stations). Read as the procedural face, its enclosures over a box
    // are the net's pieces evaluated in intervals and joined (`NurbsSurface::point_over`),
    // past the section's end and across the net's knot lines many times the net's own
    // variation: SolidCraft's sliver rim's piece on edge 51 rolls onto an r 10 round at its
    // section's end (v = 0), where the box test found no enclosure and the march stalled
    // with no step (`TraceError::Stalled`)
    let net = crate::geom::exact_net(round.surface());
    let on_round = net.is_some();
    let round_surface = net.map_or_else(|| round.surface().clone(), |(net, _)| net);
    let round_s = Support::new(
        Arc::new(round_surface),
        side,
        placeholder(*pick(&seeds, swap))?,
    );
    let kept_s = Support::new(
        kept_s.shared().clone(),
        kept_s.side(),
        placeholder(kept_uv)?,
    );
    let pair = if keep == 0 {
        [kept_s, round_s]
    } else {
        [round_s, kept_s]
    };
    // row `PF1568`: a piece to the End's plane off a run on a centre spine (not the edge's own
    // curve: the run's supports' centre curve, rows `PF1087`, `PF1144`) runs on its own
    // supports' centre curve, from the run's station plane at the crossing to the End's plane,
    // the edge's at its end: the pin retraces the new pair's intersection after the rollover
    // (`ProcessRollOver`). The run's centre curve past the crossing is the ball's on the
    // support it has left, and its planes fold about the rolled ball's centre (the rollover
    // ends of `end_rail_rollover`, r 1.75). The run's own spine where the run is on the edge's.
    let spine = if at.to == Toward::End && !free && own.spine().single() != Some(edge_curve) {
        let side = if dir > 0.0 {
            Approach::Above
        } else {
            Approach::Below
        };
        let from = own.spine().jet::<1>(at.t, side);
        let plane = Some((from.point, from.d[0]));
        let (span, planes) = if dir > 0.0 {
            ([at.t, limit], [plane, None])
        } else {
            ([limit, at.t], [None, plane])
        };
        match super::open_centre_spine(
            edge_curve,
            span,
            &pair,
            seeds,
            before.offsets(),
            None,
            planes,
            tol,
            budget,
            stop,
        ) {
            Some(centres) => Spine::from(centres.spine),
            None => return Ok(None),
        }
    } else {
        own.spine().clone()
    };
    let blend = Blend::new(pair, spine, size, own.section())
        .map_err(|cause| TraceError::Blend { cause })?;
    let tracer = Tracer {
        body,
        edge: e,
        faces,
        blend,
        edge_t,
        tol,
        scale,
        vanish: [None, None],
        zeros: [None, None],
        runs_out: [false; 2],
        settles: false,
        unrolled: [None, None],
        swapped: [None, None],
        sampled: run
            .sampled()
            .or_else(|| on_round.then_some(Owed::TraceOnRound)),
        entry: None,
        past: [false, false],
    };

    // the first station: the same ball as the run's (the round is tangent to the face it
    // leaves along the seam, so the ball touching both there is one ball), within the
    // tolerance and the two stations' bounds
    budget.charge(1)?;
    let Ok(first) = tracer.blend.station_from(at.t, seeds) else {
        return Ok(None);
    };
    // over a slight crease (row PF2075) the ball is the run's turned onto the new face
    // ([`over_crease`]); across a smooth seam it is the run's own
    let expected = if at.swing > 0.0 {
        let spine = own.spine().jet::<1>(at.t, Approach::Above).d[0];
        let Some(turned) = over_crease(&before, round.surface(), inv.foot().at, swap, spine) else {
            return Ok(None);
        };
        turned
    } else {
        (before.centre(), before.feet())
    };
    let near = tol + before.bound() + first.bound();
    let same = (first.centre() - expected.0).length() <= near
        && first
            .feet()
            .iter()
            .zip(expected.1)
            .all(|(p, q)| (*p - q).length() <= near);
    if !same {
        return Ok(None);
    }
    for (k, face) in faces.iter().enumerate() {
        let surface = tracer.face(k)?.surface();
        let uv = *pick(&first.uv(), k);
        let offset = *pick(&first.offsets(), k);
        let kk = curvature_toward(surface, uv, first.centre() - *pick(&first.feet(), k));
        if 1.0 - offset * kk < -FOCAL {
            return Err(TraceError::TooTight {
                edge: e,
                face: *face,
                offset,
                fits: 1.0 / kk,
                sampled: Some(Owed::BallNotEnclosed),
            });
        }
        // the rolled-on foot is the run's at its certified crossing, on the seam: it may read
        // just off the round there, and the march decides whether it runs on onto it
        if k != swap && tracer.point_side(k, uv)? == UvSide::Outside {
            return Ok(None);
        }
    }
    budget.charge(1)?;
    let k0 = tracer
        .blend
        .rail_knot(&first, Approach::Above)
        .map_err(|cause| TraceError::Rail { edge: e, cause })?;
    // row PF2639: the piece is a trace from its first knot, so the trace's own route up front
    // holds for it too: a certified march its box test holds far under the rails' own steps
    // is the pin's sampled trace from that knot (row `BB1b`, [`Tracer::contracted`]).
    // SolidCraft's sliver rim rolls onto a procedural blend net at its section's end (v = 1):
    // the net's interval jet over the knot's probe box encloses no normal there, so the box
    // test gives no step and the certified march would ask an empty first span
    let (tracer, k0) = if tracer.contracted(&k0) {
        let sampled = Tracer {
            sampled: Some(Owed::TraceContraction),
            ..tracer
        };
        budget.charge(1)?;
        let k0 = sampled
            .rail_knot(&first, Approach::Above)
            .map_err(|cause| TraceError::Rail { edge: e, cause })?;
        (sampled, k0)
    } else {
        (tracer, k0)
    };
    let leg = tracer.march(&k0, dir, limit, join, false, budget, stop)?;
    // the kept rail reaches the join (or the End's plane) on its face; the rolled-on rail
    // does too (a whole piece), or leaves its face first (a piece that rolls on again, row
    // BL16u)
    // at a free end both rails leave their faces before the limit instead
    let left = leg.exits.iter().all(Option::is_some);
    // row PF1929: with `kept_may_leave` one rail of the two may leave, the kept one too
    let kept_on = pick(&leg.exits, keep).is_none() || (kept_may_leave && !left);
    let reached = leg.reached == limit && kept_on;
    if leg.out || (if free { !left } else { !reached }) {
        return Ok(None);
    }
    let exit = *pick(&leg.exits, swap);
    let gone = if free {
        None
    } else if exit.is_some() {
        Some(swap)
    } else if pick(&leg.exits, keep).is_some() {
        Some(keep)
    } else {
        None
    };
    let mut spans: Vec<RailSpan> = leg.spans;
    let mut joints = leg.joints;
    if dir < 0.0 {
        spans.reverse();
        joints.reverse();
    }
    let lo_hi = |stop_at: f64| {
        if dir > 0.0 {
            [at.t, stop_at]
        } else {
            [stop_at, at.t]
        }
    };
    let mut rails = [lo_hi(limit); 2];
    let mut ends = [[TraceEnd::RunsOut { t: at.t }; 2]; 2];
    for (j, end) in ends.iter_mut().enumerate() {
        if let Some(slot) = end.get_mut(at.end) {
            *slot = match (leg.exits.get(j).copied().flatten(), at.to) {
                (Some(bracket), _) if j == swap || free || gone == Some(j) => {
                    TraceEnd::Boundary { bracket }
                }
                (_, Toward::Join) => TraceEnd::Join { vertex: at.vertex },
                (_, Toward::End) => TraceEnd::RunsOut { t: limit },
            };
        }
    }
    for (j, r) in rails.iter_mut().enumerate() {
        if let Some(bracket) = leg.exits.get(j).copied().flatten()
            && (j == swap || free || gone == Some(j))
        {
            *r = lo_hi(bracket[1]);
        }
    }
    let mut curves = Vec::with_capacity(2);
    for (j, seed) in seeds.iter().enumerate() {
        curves.push(match rail_curve(&spans, j) {
            Some(c) => c,
            None => placeholder(*seed)?,
        });
    }
    let [c0, c1] =
        <[Curve2; 2]>::try_from(curves).map_err(|_| TraceError::NotTwoFaces { edge: e })?;
    // the piece's sections are on the spine it was marched on: its own centre curve past a
    // rollover to an End (row PF1568), else the run's
    let [p0, p1] = tracer.blend.supports();
    let blend = Blend::new(
        [p0.with_rail(c0), p1.with_rail(c1)],
        tracer.blend.spine().clone(),
        size,
        own.section(),
    )
    .map_err(|cause| TraceError::Blend { cause })?;
    let exact = blend.exact();
    Ok(Some(Marched {
        run: Run {
            edge: e,
            faces,
            blend,
            spans,
            joints,
            rails,
            ends,
            exact,
            closed: None,
            closes: [None, None],
            past: [false; 2],
            sampled: tracer.sampled,
            // a roll-on piece runs from its seam to its target: nothing past either
            lims: lo_hi(limit),
            tol,
            swapped: [None; 2],
            stalls: [None; 2],
            // a roll-on piece is the roll-on's own (its rails the march past the rollover)
            rolls_on: [true; 2],
            retried: run.retried(),
            join_cuts: [None; 2],
            cones: [None; 2],
            radial: [false; 2],
            stations: Vec::new(),
            folds: None,
        },
        whole: free || gone.is_none(),
        left: gone,
    }))
}

/// The most pieces one roll-on is chained through (row `BL16u`): each crosses one more
/// smooth seam before the join. The corpus chains two; a chain past this is refused.
const MOST_PIECES: usize = 8;

/// A chained roll-on (row `BL16u`): the pieces past run `k`'s smooth crossing `at` (over the
/// seam `boundary`), each but the last rolling on again across the next smooth seam of its
/// face before the join, with the crossing and seam each starts at; and the run of the
/// chain's other link at the join the last piece's section is on. `None` where it is not
/// such a roll-on: a piece is not built ([`march_piece`]), leaves its face otherwise than
/// across a smooth seam, or the last piece's faces are not a link's at the join.
///
/// `across` (row `PF1929`, the pin's #26014): the join is where both of `run`'s faces end at
/// smooth seams, so the next link shares neither, and each of `run`'s rails crosses its seam
/// before the join. The rail that crosses first rolls on at `at`; on that piece the kept rail
/// crosses its own seam ([`march_piece`]'s `kept_may_leave`) and rolls on there in turn, so
/// the last piece runs on both faces of the next link. A piece whose rolled-on rail leaves
/// again (the `BL16u` chain) is not this roll-on. Where the kept rail reaches its own seam
/// exactly at the join (row `PF2010`, [`joins_across_kept_seam`]), the piece is the last one
/// and the link at the join runs on the rolled-on face and the face across that seam.
///
/// # Errors
///
/// The march's own, the crossing's ([`crate::leaves`]), the budget's and the stop's.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub(crate) fn chained(
    body: &Brep,
    runs: &[Run],
    k: usize,
    at: Crossing,
    boundary: EdgeId,
    across: bool,
    round_closed: bool,
    tol: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec<(Crossing, EdgeId, Run)>, usize)>, TraceError> {
    let Some(first) = runs.get(k) else {
        return Ok(None);
    };
    let mut pieces: Vec<(Crossing, EdgeId, Run)> = Vec::new();
    let (mut at, mut boundary) = (at, boundary);
    for _ in 0..MOST_PIECES {
        let cur = pieces.last().map_or(first, |p| &p.2);
        let swap = at.rail;
        let from = *pick(&cur.faces(), swap);
        let Some(own) = cur.blend().supports().get(swap).map(Support::side) else {
            return Ok(None);
        };
        let Some(side) = side_across(body, boundary, from, at.onto, own, budget, stop)? else {
            return Ok(None);
        };
        let Some(m) = march_piece(
            body,
            cur,
            cur.blend().size(),
            at,
            swap,
            side,
            tol,
            scale,
            across,
            budget,
            stop,
        )?
        else {
            return Ok(None);
        };
        if m.whole {
            let faces = m.run.faces();
            let next = runs.iter().enumerate().position(|(i, r)| {
                i != k
                    && r.edge() != first.edge()
                    && r.faces() == faces
                    && body
                        .edge(r.edge())
                        .is_some_and(|x| x.ends().contains(&at.vertex))
            });
            // row PF2010: across both seams, the kept rail may reach its own seam exactly at
            // the join (an inner corner round whose tangent seam ends at the join's vertex):
            // the piece then joins the link on the rolled-on face and the face across that
            // seam, where the two balls are one
            let next = match next {
                Some(n) => Some(n),
                None if across => {
                    let mut found = None;
                    for (i, r) in runs.iter().enumerate() {
                        if i != k
                            && r.edge() != first.edge()
                            && joins_across_kept_seam(
                                body,
                                &m.run,
                                r,
                                1 - swap,
                                at,
                                tol,
                                scale,
                                budget,
                                stop,
                            )?
                        {
                            found = Some(i);
                            break;
                        }
                    }
                    found
                }
                // row PF2075: round a closed chain of one edge the piece's link at the join
                // is the run itself, past the edge's seam vertex; row PF2381: on the faces
                // it rolled onto (the run's own where it rolled back), the piece from the
                // run's other end meeting it there
                None if round_closed
                    && body
                        .edge(first.edge())
                        .is_some_and(|x| x.ends().contains(&at.vertex)) =>
                {
                    Some(k)
                }
                None => None,
            };
            pieces.push((at, boundary, m.run));
            return Ok(next.map(|n| (pieces, n)));
        }
        // the rolled-on rail leaves its face before the join: across a smooth seam, it
        // rolls on again from there; `across`, the kept rail does, onto its side's face
        let rail = if across { 1 - swap } else { swap };
        if m.left != Some(rail) {
            return Ok(None);
        }
        let leaves = match crate::leave::leaves_in(body, &m.run, true, [false; 2], budget, stop) {
            Ok(ls) => ls,
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            Err(_) => return Ok(None),
        };
        let mut found = None;
        for l in &leaves {
            if l.rail() != rail || l.end() != at.end {
                continue;
            }
            // row PF2075: round a closed chain the rail rolls over a slight crease too
            if l.smooth() {
                found = Some((*l, 0.0));
                break;
            }
            if round_closed
                && let Some(swing) =
                    crate::plan::rolls_over_crease(body, &m.run, l, scale, budget, stop)?
            {
                found = Some((*l, swing));
                break;
            }
        }
        let Some((l, swing)) = found else {
            return Ok(None);
        };
        let [a, b] = l.t();
        let next_at = Crossing {
            t: 0.5 * (a + b),
            end: at.end,
            vertex: at.vertex,
            onto: l.onto(),
            rail,
            to: at.to,
            swing,
        };
        pieces.push((at, boundary, m.run));
        (at, boundary) = (next_at, l.edge());
    }
    Ok(None)
}

/// The piece of `run` past its smooth crossing `at` (over the seam `boundary`) toward its own
/// end ([`Toward::End`], row `PF1002`): its rail on the face it keeps continues `run`'s, and
/// the crossing rail runs on `at.onto` from the seam on the support across it, both marched
/// as far as `run`'s kept rail ran on there. `None` where it is not such a piece
/// ([`march_piece`]) or a rail leaves its face before then.
///
/// # Errors
///
/// As [`piece`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn to_end(
    body: &Brep,
    run: &Run,
    at: Crossing,
    boundary: EdgeId,
    tol: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    if at.to != Toward::End {
        return Ok(None);
    }
    let swap = at.rail;
    let from = *pick(&run.faces(), swap);
    let Some(own) = run.blend().supports().get(swap).map(Support::side) else {
        return Ok(None);
    };
    let Some(side) = side_across(body, boundary, from, at.onto, own, budget, stop)? else {
        return Ok(None);
    };
    let size = run.blend().size();
    match march_piece(
        body, run, size, at, swap, side, tol, scale, false, budget, stop,
    )? {
        Some(p) if p.whole => Ok(Some(p.run)),
        _ => Ok(None),
    }
}

/// The run of the chain's other link at `at.vertex` that lies on `at.onto`, the one
/// `runs[k]`'s piece past `at` rolls on to ([`piece`]); `None` where there is none. No
/// marching: the piece itself is traced only when the chain's own faces are built.
pub(crate) fn next_of(body: &Brep, runs: &[Run], k: usize, at: Crossing) -> Option<usize> {
    next_on(body, runs, k, at.onto, at.vertex)
}

/// [`next_of`] for a crossing onto `onto` toward `vertex`: the run of the chain's other link
/// at `vertex` that lies on `onto`.
pub(crate) fn next_on(
    body: &Brep,
    runs: &[Run],
    k: usize,
    onto: FaceId,
    vertex: VertexId,
) -> Option<usize> {
    let run = runs.get(k)?;
    runs.iter().enumerate().position(|(i, r)| {
        i != k
            && r.edge() != run.edge()
            && r.faces().contains(&onto)
            && body
                .edge(r.edge())
                .is_some_and(|x| x.ends().contains(&vertex))
    })
}

/// Whether the roll-on of `runs[k]` past `at` has no piece (row `PF1029`, ruling 12-05):
/// `runs[next]`, the link it rolls on to, already joins at the crossing itself, its rails'
/// feet at the join `at.vertex` within `tol` of `runs[k]`'s at the crossing (the ball there
/// touching both runs' faces). The ground the piece would roll over is that link's own.
pub(crate) fn joins_at_crossing(
    runs: &[Run],
    k: usize,
    next: usize,
    at: Crossing,
    tol: f64,
) -> bool {
    let (Some(run), Some(nx)) = (runs.get(k), runs.get(next)) else {
        return false;
    };
    let join = TraceEnd::Join { vertex: at.vertex };
    let Some(e) = (0..2).find(|&e| nx.ends().iter().all(|r| r.get(e) == Some(&join))) else {
        return false;
    };
    let foot = |s: &Support, t: f64| s.shared().point(s.rail().point(t));
    let [r0, r1] = run.blend().supports();
    let here = [foot(r0, at.t), foot(r1, at.t)];
    let [n0, n1] = nx.blend().supports();
    let [[a0, a1], [b0, b1]] = nx.rails();
    let (ta, tb) = if e == 0 { (a0, b0) } else { (a1, b1) };
    let there = [foot(n0, ta), foot(n1, tb)];
    let near = |i: usize, j: usize| matches!((here.get(i), there.get(j)), (Some(p), Some(q)) if (*p - *q).length() <= tol);
    (near(0, 0) && near(1, 1)) || (near(0, 1) && near(1, 0))
}

/// Slot `j` of a pair: the first for 0, else the second.
fn pick<T>(pair: &[T; 2], j: usize) -> &T {
    let [a, b] = pair;
    if j == 0 { a } else { b }
}
