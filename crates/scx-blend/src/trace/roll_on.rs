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
use super::next_runs::NextRuns;
use super::{AfterExit, FOCAL, Run, TraceEnd, Tracer, Valley, curvature_toward, placeholder};
use scx_brep::{Brep, EdgeId, FaceId, UvSide, VertexId};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, RailSpan, Side, Size, Spine, Support, rail_curve};

use crate::TraceError;
use crate::chain::curve_of;
use crate::leave::iso::edge_iso_or_still;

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
    /// Row `PF4360`: where the piece to a free end stands on two planes with plane end faces,
    /// how far it runs along its centre line (the unit direction forward toward the end), from
    /// the run's ball at the crossing, for its ball to stand past every end face (the pin
    /// builds its last piece on past the end face, `p5/planned`): the piece is marched on that
    /// line, not the run's spine past its end. `None` elsewhere.
    pub(crate) beyond: Option<(f64, Vec3)>,
    /// Row `PF8645`: the piece runs to an End at a smooth vertex, which the End's cap cuts on
    /// its own plane ([`crate::closed::Rims::rolls_to_end`]).
    pub(crate) capped: bool,
    /// Row `PF4949`: the end face that alone cuts the round at the end the piece runs to
    /// (`crate::plan`'s `end_cut`): the piece runs on past the vertex as far as the run's kept
    /// rail did, its rolled-on rail leaving across that face. `None` elsewhere.
    pub(crate) cut: Option<FaceId>,
    /// The proof the crossing owes on a chamfer held along its sections, which the vertices
    /// made at it record ([`Leave::owed_along`], row `PF6732`); `None` else.
    pub(crate) owed: Option<Owed>,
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
    // run between planes keeps them by its offsets, which the round's wedge does not. A run
    // itself held (by setbacks, or from the edge: row PF5145) keeps its own law on its piece,
    // whose first station is the run's at the crossing: a straight next link may keep its
    // setbacks' closed forms where the run is held from the edge (one law per run)
    let size = match (run.blend().size(), next.blend().size()) {
        (own @ (Size::Setbacks(_) | Size::Chords(_) | Size::Angled { .. }), _) => own,
        (_, held @ (Size::Setbacks(_) | Size::Chords(_) | Size::Angled { .. })) => held,
        (own, _) => own,
    };
    let side = round.side();
    // row PF4438: the kept rail leaves its face before the join across a side edge of the
    // chain's end corner past `next` (the pin's `make_nx1_corner_topology`: the tangent
    // chain's rail ends where it meets that side edge, wherever along the chain): the piece
    // still runs to the join's section, its kept rail ending at that edge as the run's does
    let kept_end = pick(&run.ends(), keep).get(at.end).copied();
    let side_end = matches!(kept_end, Some(TraceEnd::Boundary { .. }))
        && kept_leaves_at_end_side(body, run, next, keep, at, budget, stop)?;
    let leave = if side_end {
        KeptLeave::EndSide
    } else {
        KeptLeave::Stays
    };
    // row PF5769: the join's section, the one holding the next link's ball: `next`'s
    // station at its end at the join
    let section = joined_section(next, at.vertex);
    match march_piece(
        body, run, run, size, at, swap, side, tol, scale, leave, false, section, budget, stop,
    )? {
        Some(p) if p.whole => Ok(Some(p.run)),
        Some(p) if side_end && p.left == Some(keep) => Ok(Some(p.run)),
        _ => Ok(None),
    }
}

/// Row `PF6113`: the seam between the face rolled off, `off`, and the face rolled onto,
/// `onto`, that a held chamfer's foot crosses at `foot` (row `PF5145`, D59: the foot's length
/// runs over `off` to this seam and on over `onto`). Their one shared edge; where the faces
/// share several (a hole through their seam cuts it, as `hole_rim_over_round`'s hole cuts the
/// round's tangent line on the top when its rim crosses it), the one whose span holds the
/// crossing's foot within `tol` and the edge's accuracy, the seam the foot is on. `None` where
/// the faces share no edge. Where they share several and no one of them is found to hold the
/// foot (none does, two do, or an inversion gives no answer, which rules no edge out) the
/// lead the crossing needs is not known: refused for traced edge `edge`
/// ([`TraceError::Undecided`], t2 1221zzNF).
#[allow(clippy::too_many_arguments)]
fn seam_at(
    body: &Brep,
    edge: EdgeId,
    off: FaceId,
    onto: FaceId,
    foot: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, TraceError> {
    let Some(face) = body.face(off) else {
        return Ok(None);
    };
    let mut shared: Vec<EdgeId> = Vec::new();
    for lp in face.loops() {
        for u in lp.uses() {
            let edge = u.edge();
            if !shared.contains(&edge.id()) && edge.fins().any(|fin| fin.face == onto) {
                shared.push(edge.id());
            }
        }
    }
    let (first, many) = match shared.as_slice() {
        [] => return Ok(None),
        [one] => return Ok(Some(*one)),
        [first, ..] => (*first, shared.clone()),
    };
    let unknown = TraceError::Undecided {
        edge,
        boundary: first,
    };
    let mut found = None;
    for id in many {
        let x = body.edge(id).ok_or(TraceError::NoEdge { edge: id })?;
        let scx_brep::EdgeShape::Curve { curve, interval } = x.shape() else {
            return Err(unknown);
        };
        budget.charge(1)?;
        let on = match curve.invert_within(foot, Some(interval), budget, stop) {
            Ok(scx_curve::Inversion::Inside(f)) => {
                f.distance <= tol + crate::chain::accuracy(body, x)
            }
            // off the edge's span: not the seam the foot is on
            Ok(scx_curve::Inversion::Outside(_)) => false,
            Err(scx_curve::CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(scx_curve::CurveError::Stopped) => return Err(TraceError::Stopped),
            // no answer rules no edge out
            Err(_) => return Err(unknown),
        };
        if on {
            if found.is_some() {
                return Err(unknown);
            }
            found = Some(id);
        }
    }
    found.map(Some).ok_or(unknown)
}

/// Row `PF8771`: the line `(axis, value)` of face `onto`'s own parameters that its edge with face
/// `off` lies on, where the two are one closed surface cut open along that edge: `off` holds the
/// edge at one end of the domain, the end `at` (a point of `off` on the edge) is nearer, and
/// `onto` at the other. `None` where they meet across no such cut.
fn cut_between(body: &Brep, off: FaceId, onto: FaceId, at: Point2) -> Option<(usize, f64)> {
    let (from, to) = (body.face(off)?, body.face(onto)?);
    if from.surface() != to.surface() {
        return None;
    }
    let line = |f: scx_brep::Face<'_>, x: EdgeId| edge_iso_or_still(body, f.id(), x);
    from.uses()
        .map(scx_brep::Use::edge)
        .filter(|x| x.fins().any(|fin| fin.face == onto))
        .find_map(|x| {
            let (axis, here) = line(from, x.id())?;
            let (across, there) = line(to, x.id())?;
            let apart = (there - here).abs();
            let foot = if axis == 0 { at.x } else { at.y };
            (axis == across && apart > 0.0 && (foot - here).abs() < 0.5 * apart)
                .then_some((across, there))
        })
}

/// Row `PF5769`: `next`'s station plane at its end at the join `vertex` (the point and the
/// normal, read on its side of that end): where a roll-on's piece toward the join meets
/// `next`'s ball, both on `next`'s supports. `None` where `next` does not end at `vertex`.
/// Both of `next`'s rails end at a join on its one section there, so the label is read on
/// each rail that has it, and every such rail must give the same spine parameter at the same
/// end: labels that name two sections (a link joined to the same vertex at both its ends, or
/// rails cut apart) do not say which one the piece meets, and give `None` (the run's own
/// station plane, as where `next` has no label there).
fn joined_section(next: &Run, vertex: VertexId) -> Option<(Point3, Vec3)> {
    let ends = next.ends();
    let rails = next.rails();
    let mut found = None;
    for (j, k) in (0..2).flat_map(|j| (0..2).map(move |k| (j, k))) {
        if pick(&ends, j).get(k).copied() != Some(TraceEnd::Join { vertex }) {
            continue;
        }
        let t = pick(&rails, j).get(k).copied()?;
        match found {
            None => found = Some((k, t)),
            Some(held) if held == (k, t) => {}
            Some(_) => return None,
        }
    }
    let (k, t) = found?;
    let side = if k == 0 {
        Approach::Above
    } else {
        Approach::Below
    };
    let at = next.blend().spine().jet::<1>(t, side);
    Some((at.point, at.d[0]))
}

/// Row `PF5771`: the route of a candidate piece toward a join off a centred run
/// ([`edge_route`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum EdgeRoute {
    /// On the edge's own curve, its first station at this edge parameter.
    Edge(f64),
    /// The established routes (PF5769's refold, with its own start and joined section).
    Refold,
    /// No piece: the edge's section through the ball was not found.
    Refused,
}

/// Row `PF5771` (t2 1218zzIU): where a piece toward a join off a centred run, from the run's
/// crossing at `from` (on the run's spine) to its end at `limit`, runs. Not at an ordinary
/// join (the run's end not the join `vertex` on the edge's `curve`), the refold. Else the
/// edge's section through the crossing ball's `centre` is found once, short of the join
/// ([`crate::closed::still::through`]; none, no piece), and the edge carries the piece only
/// where it has no kink from that parameter, the one the piece marches from, to `limit`
/// ([`edge_carries`]): a kinked span is the refold's. The march's own foot jump check
/// ([`Tracer::joined`]) still holds on the edge route; this is the route's choice only.
///
/// [`Tracer::joined`]: super::Tracer
fn edge_route(
    curve: &scx_curve::Curve,
    centre: Point3,
    [from, limit]: [f64; 2],
    vertex: Point3,
    offsets: [f64; 2],
    tol: f64,
) -> EdgeRoute {
    if (curve.point(limit) - vertex).length() > tol {
        return EdgeRoute::Refold;
    }
    let dir = if limit > from { 1.0 } else { -1.0 };
    let toward = |t: f64| (limit - t) * dir > 0.0;
    let Some(t) = crate::closed::still::through(&Spine::from(curve.clone()), centre, from, toward)
    else {
        return EdgeRoute::Refused;
    };
    if edge_carries(curve, [t, limit], vertex, offsets, tol) {
        EdgeRoute::Edge(t)
    } else {
        EdgeRoute::Refold
    }
}

/// Row `PF5771`: whether the edge's `curve` carries a roll-on piece toward a join from its
/// crossing at `from` to the run's end at `limit`, a ball of `offsets`: the run ends at the
/// edge's own end, the join `vertex` (the ordinary join, not one moved on the run's spine to
/// hold the next link's ball, row PF1001), and at every break of the curve between the two
/// the tangent turns by less than the feet may jump across a spine kink there, `tol` over
/// the ball's reach (the march refuses a larger jump, [`RailError::SpineKink`]). Either way
/// round along the curve; an analytic curve has no breaks.
///
/// [`RailError::SpineKink`]: scx_surface::blend::RailError::SpineKink
fn edge_carries(
    curve: &scx_curve::Curve,
    [from, limit]: [f64; 2],
    vertex: Point3,
    offsets: [f64; 2],
    tol: f64,
) -> bool {
    if (curve.point(limit) - vertex).length() > tol {
        return false;
    }
    let reach = offsets[0].abs().max(offsets[1].abs());
    let spine = Spine::from(curve.clone());
    let (lo, hi) = (from.min(limit), from.max(limit));
    spine.breaks(lo, hi).into_iter().all(|t| {
        match (
            spine.tangent_dir(t, Approach::Below),
            spine.tangent_dir(t, Approach::Above),
        ) {
            (Some(a), Some(b)) => reach * (a.as_vec() - b.as_vec()).length() <= tol,
            _ => false,
        }
    })
}

/// Row `PF4438`: whether rail `keep` of `run` leaves its face at `at.end` across an edge `x`
/// that is a side edge of the corner at `next`'s far vertex `w` (the chain's end there): `x`
/// bounds the kept face, ends at `w`, and is neither link's edge. The pin's
/// `make_nx1_corner_topology` ends a tangent chain's rail where it meets the side edge use
/// beside the filleted one at the end corner, wherever along the chain that is (one solver
/// per chain); the plan reads the run's leave there as the End's (`plan::at_end_corner_side`).
fn kept_leaves_at_end_side(
    body: &Brep,
    run: &Run,
    next: &Run,
    keep: usize,
    at: Crossing,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let kept = *pick(&run.faces(), keep);
    let Some(w) = next
        .pieces()
        .ends(body)
        .and_then(|x| x.into_iter().find(|v| *v != at.vertex))
    else {
        return Ok(false);
    };
    // the kept rail's crossing alone is read: the other rail's (over the seam) may have none
    let ls = match crate::leave::leaves_read(body, run, false, [false; 2], budget, stop) {
        Ok(got) => got.read,
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
        Err(_) => return Ok(false),
    };
    Ok(ls.iter().any(|l| {
        l.rail() == keep
            && l.end() == at.end
            && !run.covers(l.edge())
            && !next.covers(l.edge())
            && body
                .edge(l.edge())
                .is_some_and(|x| x.ends().contains(&w) && x.fins().any(|f| f.face == kept))
    }))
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
    let Some(j) = next
        .pieces()
        .ends(body)
        .and_then(|x| x.iter().position(|v| *v == at.vertex))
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
    let mut own = next.pieces().faces(body).peekable();
    own.peek().is_some() && !own.any(|f| f == face)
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
    uv: Point2,
    swap: usize,
    spine: Vec3,
) -> Option<(Point3, [Point3; 2])> {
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

/// Row `PF5535`: whether a piece's feet at its end `end`, at the join `vertex`, are link
/// `r`'s at its end there, face by face within `tol`: the link may hold the two faces in the
/// other slots. False where `r`'s edge does not end at `vertex`.
fn feet_meet(body: &Brep, piece: &Run, end: usize, r: &Run, vertex: VertexId, tol: f64) -> bool {
    let (Some(ends), Some(p)) = (r.pieces().ends(body), piece.feet_at(end)) else {
        return false;
    };
    ends.iter()
        .enumerate()
        .filter(|&(_, v)| *v == vertex)
        .filter_map(|(far, _)| r.feet_at(far))
        .any(|q| {
            piece.faces().iter().zip(p).all(|(f, pf)| {
                r.faces()
                    .iter()
                    .zip(q)
                    .any(|(g, qg)| g == f && (pf - qg).length() <= tol)
            })
        })
}

/// Whether a roll-on piece's kept rail may leave its face before the join ([`march_piece`]),
/// and why.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum KeptLeave {
    /// It runs on its face to the join.
    Stays,
    /// Row `PF4438`: across a side edge of the chain's end corner past the next link.
    EndSide,
    /// Row `PF1929`: across its own side's seam, on a roll-on across both seams at a join.
    AcrossBoth,
    /// Row `PF12016`: it runs on its face, and the rolled-on rail leaves the face rolled onto
    /// before the chain's end ([`Toward::End`]): the piece ends there, and nothing past it is
    /// read, where the ball on that face's surface carried on may be off both faces.
    Returns,
}

/// The piece of `run` past `at` with slot `swap`'s support swapped for the face `at.onto`'s
/// surface on `side`, marched to the join (the module docs). `None` where it is not a
/// roll-on piece: `run`'s kept rail does not run on to the join, the first ball is not the
/// run's, a foot starts off its face, or the march leaves the faces otherwise than by the
/// rolled-on rail alone.
///
/// Where `leave` lets it (a roll-on across both seams at a join, row `PF1929`, [`chained`], or
/// across a side edge of the chain's end corner, row `PF4438`), the kept rail may leave its
/// face before the join instead, across the seam of its own side that `run`'s kept rail
/// crossed too: the piece runs from `at` to the join all the same (its kept face's surface
/// continued past that seam), and is not whole; the rail's own crossing on the piece is read
/// after ([`crate::leave::leaves_in`]).
///
/// `ending` is the run whose end past the crossing the piece runs to, its kept rail's end and its
/// reach there: `run` itself, but for a piece that follows others toward the chain's end (row
/// `PF12016`), whose run was cut at its own crossing.
///
/// `round_closed`: the piece is one of a roll-on that goes on round a closed chain ([`chained`]), so it
/// ends where its rolled-on rail leaves its face, as round a closed edge ([`Tracer::ring_rail`]). The
/// join may be far on: a seam's vertex on the other side of the face, where no ball touches the
/// surface it rolled onto any more.
#[allow(clippy::too_many_arguments)]
#[expect(
    clippy::too_many_lines,
    reason = "one piece of a rail: its start, its march and its two ends read each other"
)]
fn march_piece(
    body: &Brep,
    run: &Run,
    ending: &Run,
    size: &Size,
    at: Crossing,
    swap: usize,
    side: Side,
    tol: f64,
    scale: f64,
    leave: KeptLeave,
    round_closed: bool,
    section: Option<(Point3, Vec3)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Marched>, TraceError> {
    // row PF1992: the piece of a chamfer held from the edge is held at the run's own distances,
    // whatever its caller read off the runs. A run between straight sections keeps constant
    // offsets, the same chamfer there; on the bending face it rolls onto those offsets are
    // another one (on the groove block's round 0.154 off the asked feet at the round's far
    // seam, and 0.030 on the wall)
    let held = run.held_at().map(|h| h.law.size());
    let size = held.as_ref().unwrap_or(size);
    let kept_may_leave = !matches!(leave, KeptLeave::Stays | KeptLeave::Returns);
    let e = run.along(body)?;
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
    let (edge_curve, edge_t) = e.curve(body)?;
    // row PF8645: at an End at a smooth vertex the cap cuts the kept rail where it meets the
    // End's plane, though the run's march past the vertex took it off its face further on (the
    // bar beside a boss: 2.9 mm past the plane the side ends at the boss). The pin's rollover
    // ends both rails on that plane, whatever the rest of the trace did
    // (`Recovery::end_vertex`). A rail that leaves short of the plane is a free end's, below.
    let past_cap = match (pick(&ending.ends(), keep).get(at.end), edge_t.get(at.end)) {
        (Some(&TraceEnd::Boundary { bracket }), Some(&t_v))
            if at.capped && at.to == Toward::End =>
        {
            let dir = if at.end == 1 { 1.0 } else { -1.0 };
            let span = [t_v, bracket[0]];
            if (bracket[0] - t_v) * dir > 0.0
                && let Some(EndPlane::At(t)) =
                    kept_to_end_plane(body, ending, keep, at.vertex, span, tol)
            {
                Some(t)
            } else {
                None
            }
        }
        _ => None,
    };
    let kept_end = pick(&ending.ends(), keep).get(at.end).copied();
    // row PF5695: a run whose march ended where its led rail left its face (row PF5212: a
    // chamfer held from the edge, run on a smooth neighbour and measured over the edge's face,
    // has no section past that exit) cut its kept rail there too: that rail's own end was never
    // read. The piece carries it on, as a chained piece cut at its led exit carries its kept
    // rail on to the next ([`chained`]); read as the rail's end it was a cap at the cut
    // ([`Run::led_cut`]).
    let cut = ending.led_cut(swap, at.end);
    let on_planes = !cut
        && at.cut.is_some()
        && at.beyond.is_some()
        && matches!(kept_end, Some(TraceEnd::RunsOut { .. }));
    let limit = match at.to {
        Toward::End if past_cap.is_some() => past_cap,
        // the run's rail on the shared face runs on to the join: the ball crosses there whole,
        // and the piece runs to the run's end, the join's section (row PF1001: at a turned joint
        // not the edge's end, but the section holding the next link's ball)
        Toward::Join if kept_end == Some(TraceEnd::Join { vertex: at.vertex }) => {
            ending.lims.get(at.end).copied()
        }
        // row PF1929: the run's kept rail left its face too before the join (across its own
        // side's seam there), so the piece still runs to the join's section
        Toward::Join if kept_may_leave && matches!(kept_end, Some(TraceEnd::Boundary { .. })) => {
            ending.lims.get(at.end).copied()
        }
        // row PF1602: the run's march stalled past the crossing, the ball on the support the
        // rail left meeting a limit point of the sections ([`Run::stall`]): the kept rail's
        // way to the join is the piece's, run to the join's section
        Toward::Join
            if matches!(kept_end, Some(TraceEnd::RunsOut { .. }))
                && ending.stall(at.end).is_some() =>
        {
            ending.lims.get(at.end).copied()
        }
        // row PF14411: on two planes the piece reads its own way to the end faces. Past the
        // crossing the run's ball stands on the surface it left carried on, and may turn back
        // there before its kept rail comes to the side edge (a round's ball inside a round
        // hardly larger): where that rail stopped says nothing of the piece
        Toward::End if on_planes && let Some((length, _)) = at.beyond => {
            Some(at.t + if at.end == 1 { length } else { -length })
        }
        // an end one end face cuts (row PF4949): on past the vertex to where the run's kept
        // rail stopped, for the end face to cut both rails
        Toward::End
            if at.cut.is_some()
                && let Some(TraceEnd::RunsOut { t: reach }) = kept_end =>
        {
            Some(reach)
        }
        // the run's rail on the kept face ran on past the vertex: the piece runs to the
        // End's plane through the vertex, where the cap cuts both: the edge's end, or past
        // it as far as the run's kept rail first crosses that plane where the round's
        // sections lean from it (row PF5308, [`kept_to_end_plane`]). A rail read short of
        // the plane all the way to its reach stops short: the piece runs to the edge's end.
        // A plane or rail not read builds no piece (row PF5347): the edge's end is not a
        // fallback for a cap that was never read.
        Toward::End if !cut && matches!(kept_end, Some(TraceEnd::RunsOut { .. })) => {
            let edge_end = edge_t.get(at.end).copied();
            match (kept_end, edge_end) {
                (Some(TraceEnd::RunsOut { t: reach }), Some(t_v)) => {
                    match kept_to_end_plane(body, ending, keep, at.vertex, [t_v, reach], tol) {
                        Some(EndPlane::At(t)) => Some(t),
                        Some(EndPlane::Short) => Some(t_v),
                        None => return Ok(None),
                    }
                }
                _ => edge_end,
            }
        }
        // a free end (row PF953): the run's rail on the kept face left it; the piece runs on
        // to the run's own limit there, until both rails leave their faces as the run's did,
        // for the end faces round the vertex to cut. Row PF5695: from a run cut at its led
        // exit too, whose kept rail is the piece's to read: the piece is whole only where both
        // rails leave their faces, as from a run whose kept rail left (a kept rail that stays
        // on is not yet read to the End's plane: no piece, as before)
        Toward::End if cut || matches!(kept_end, Some(TraceEnd::Boundary { .. })) => {
            let dir = if at.end == 1 { 1.0 } else { -1.0 };
            match at.beyond {
                Some((length, _)) => Some(at.t + dir * length),
                None => ending.lims.get(at.end).copied(),
            }
        }
        _ => None,
    };
    let free = at.to == Toward::End
        && leave != KeptLeave::Returns
        && (cut || on_planes || matches!(kept_end, Some(TraceEnd::Boundary { .. })));
    let Some(limit) = limit else {
        return Ok(None);
    };
    // a kept rail the End's cap cuts ends there, not where it left its face (row PF8645)
    let free = free && past_cap.is_none();
    let join = (at.to == Toward::Join).then_some(at.vertex);
    let dir = if at.end == 1 { 1.0 } else { -1.0 };
    // row PF2076: a crossing at the run's own end, its seam ball (`Run::seam_cross`): the run
    // ends there, and the piece is marched on its own spine from the ball's station plane to
    // the End's plane at the edge's end, parametrized over the edge's last stretch as long as
    // the seam's foot lies short of that plane (a parametrization only: the spine is the new
    // pair's centre curve between those planes)
    let seam = run
        .seam_cross(at.end)
        .filter(|c| at.to == Toward::End && c.rail == swap && c.onto == at.onto);
    let seam_end = seam.is_some();
    let start = match seam {
        Some(c) => {
            let jet = edge_curve.jet::<1>(limit, Approach::Below);
            let Some(along) = jet.d[0].normalized() else {
                return Ok(None);
            };
            limit - dir * (c.foot - jet.point).dot(along.as_vec()).abs()
        }
        None => at.t,
    };
    if !((limit - start) * dir > 0.0) {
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
    let round = body.face(at.onto).ok_or_else(|| TraceError::NoFoot {
        edge: e.named(),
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
    // row PF8771: on a net the seam cuts across its closing the foot is at both its ends, and
    // the inversion may give the one the face across does not reach
    let off_uv = *pick(&before.uv(), swap);
    let round_uv = match cut_between(body, *pick(&run.faces(), swap), at.onto, off_uv) {
        Some(line) => {
            let homing = crate::unroll::Homing::of(round.surface(), budget, stop)?;
            crate::unroll::beside(&homing, inv.foot().at, line)
        }
        None => inv.foot().at,
    };
    let kept_uv = *pick(&before.uv(), keep);
    let seeds = if keep == 0 {
        [kept_uv, round_uv]
    } else {
        [round_uv, kept_uv]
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
    // row PF5145 (ruling D59): a chamfer held from the edge measures its foot on the face
    // rolled onto along the section from the spine's point, over the face it rolled off to
    // their seam and on. Row PF5212: only where the spine's point lies on the face rolled off
    // (one of the edge's own faces); a piece rolled back onto the edge's own face (the second
    // of a roll-on off and back, row PF4306) has its section on that face alone, from the
    // spine's point to the foot, as the run before the first crossing
    // Row PF1992: a piece rolled off a face that is not the edge's onto another that is not
    // either (a roll-on piece that rolls on again, row BL16u) is led over the face it rolled
    // off and that face's own lead in turn: read on the face rolled onto alone, its station at
    // the crossing was not the run's (seam_neighbour's groove, 0.0023 apart)
    let own_faces = e.faces(body);
    let rolled_back = !own_faces.contains(pick(&run.faces(), swap)) && own_faces.contains(&at.onto);
    // the lead's seam edge, kept for the End's vertex (row PF5629, t2 1218zzB5)
    let mut seam_edge = None;
    let round_s = match (size, pick(&run.faces(), swap)) {
        (Size::Chords(_) | Size::Angled { .. }, _) if rolled_back => round_s,
        (Size::Chords(_) | Size::Angled { .. }, &off) => {
            match seam_at(body, e.named(), off, at.onto, seam_foot, tol, budget, stop)? {
                Some(seam) => {
                    seam_edge = Some(seam);
                    let (curve, span) = curve_of(body, seam)?;
                    let off_s = pick(own.supports(), swap);
                    let lead = scx_surface::blend::RolledOff {
                        surface: super::room::led_from(off_s.shared()),
                        seam: curve.clone(),
                        span,
                        fin: crate::chain::fin_sense(body, seam, off)?,
                        seed: *pick(&before.uv(), swap),
                        on: [None; 2],
                        vertex: None,
                        before: None,
                    };
                    round_s.led_over(off_s, lead)
                }
                None => round_s,
            }
        }
        _ => round_s,
    };
    // the kept support as the run held it, its lead too (t2 1218zzBX: across both seams the
    // kept support is the one an earlier crossing led, rebuilt bare it lost that lead)
    let kept_s = kept_s.with_rail(placeholder(kept_uv)?);
    let pair = if keep == 0 {
        [kept_s, round_s]
    } else {
        [round_s, kept_s]
    };
    // row `PF5535`: a piece toward a join across both seams (row PF1929, not the end corner's
    // side edge of row PF4438) runs on its own supports' centre curve, from the run's station plane at the crossing to
    // the run's station plane at the join, the one holding the next link's ball (row PF1001):
    // the pin retraces the new pair's intersection after a rollover (`Recovery::segments` ->
    // `re_calc_fillet_geom`, from the start point in the original rail's direction). There the
    // run's edge is the seam between the two faces that both end at the join, and the ball
    // rolls off it onto the next link's faces, one seam after the other: the seam's station
    // planes need not cross that ball's path once each. At hex_nut's corner the seam between
    // two r 1 rounds runs almost along the ball's path past its crossing onto the cylinder, and
    // those planes fold about it within 3e-4 of the crossing (the foot on the cylinder runs
    // back off it). The centre curve is at the run's offsets at the crossing, so only a size
    // whose offsets hold along it takes it: a ball of one radius or a chamfer of fixed
    // offsets. A chord width, a law or held setbacks change their offsets with the wedge or
    // along the spine, and a chamfer held from the edge has no such offsets: those keep the
    // run's spine
    // Row `PF5769`: so does a piece toward a join off a run on a centre spine (the edge's
    // supports' centre curve, rows `PF1087`, `PF1144`, `PF5581`), whatever the kept rail
    // does: the run's centre curve past the crossing is the ball's on the support it has left,
    // and its planes fold about the rolled ball's centre as they do toward an End (row
    // `PF1568` below). The pin retraces every rollover's piece the same way. A twisted notch
    // wall's rim chain (user `case_33`) rolls onto an r 3 round near its join with the next
    // link, and the run's centre planes fold 0.016 short of the join.
    // What the test admits: every run whose spine is not the edge's own curve alone, its
    // planes not the edge's. That is a centre spine, and also a joined spine (the edge's curve
    // with pieces run on past a join, `Spine::single` none), a trimmed `own_piece`, and a
    // straight NURBS edge whose spine is its line. On each the run's planes past the crossing
    // are not the edge's, so the piece is traced again on its own pair, as the pin's
    // `Recovery::segments` recalculates a piece on the current support pair
    // (`recovery.rs` 1433-1490); on the edge's own curve the run's planes are the edge's and
    // the piece keeps them unless both seams are crossed (row PF5535)
    // Row `PF5548`: a chamfer held from the edge runs on the curve the edge's faces meet in
    // ([`super::rim`]): its planes are the edge's.
    // Row PF8828: so does every other piece of one: it has no ball, its lengths are measured from
    // its spine's point, and the spine is the edge's curve with what was run on past its ends.
    let held_from_spine = own.size().from_edge();
    let centred_run = own.spine().single() != Some(edge_curve) && !held_from_spine;
    // a piece of a run whose ball was grown is that ball rolled on ([`Run::grown`])
    let mut grown = run.grown();
    // Row `PF5771`: a ball of one radius off a centred run toward the join the run ends at
    // the edge's own end (the ordinary join, not moved to hold the next link's ball: its
    // `limit` the edge's parameter at the join vertex) runs on the edge's own curve instead,
    // from the edge's section through the run's ball at the crossing to the edge's end. That
    // is the one Join section the next link meets the piece on (`join::rolled_sides`, square
    // to the edge at its end), the same ball's centre the planes of PF5769's refold hold, on
    // the same new support pair; on the edge's curve the piece leads the group of faces it
    // shares one net with ([`crate::geom`]'s groups), the next link read onto it by its ball.
    // The parametrization is chosen here from the geometry, before the march: the edge's
    // section through the crossing's centre ([`crate::closed::still::through`]), carried to
    // the plan's seam end ([`Run::seam_station`]); where there is none, the piece is not built.
    // A moved join (row PF1001's turned joint) ends on a section that is not the edge's at its
    // end, a chamfer's or fixed unequal offsets' piece has no common ball to move the section
    // through, and a piece across both seams (row `PF5535`) refolds as before: those keep the
    // routes below, and so does an edge whose curve turns at a knot inside the piece by more
    // than its feet may jump there ([`edge_carries`]): the run is centred to pass that kink.
    // The twisted notch's cap (user `case_33` H) ran on the run's centre planes to a section
    // tilted 3.7 degrees from the edge's, its ball 1.8e-3 off the next link's; the notch
    // wall's rim (PF5769) kinks 7e-4 inside its piece and keeps its refold
    // the edge's section through the crossing's ball is found once, before the route is
    // chosen, and the edge is checked over the span the piece would march from it
    let candidate = at.to == Toward::Join
        && centred_run
        && leave != KeptLeave::AcrossBoth
        && at.beyond.is_none()
        && matches!(size, Size::Constant(_));
    let route = match body.vertex(at.vertex) {
        Some(v) if candidate => edge_route(
            edge_curve,
            before.centre(),
            [at.t, limit],
            v.point(),
            before.offsets(),
            tol,
        ),
        _ => EdgeRoute::Refold,
    };
    let seam_station = match route {
        EdgeRoute::Edge(t) => Some(t),
        EdgeRoute::Refold => None,
        EdgeRoute::Refused => return Ok(None),
    };
    let to_edge = seam_station.is_some();
    let refold = at.to == Toward::Join
        && !to_edge
        && (leave == KeptLeave::AcrossBoth || centred_run)
        && at.beyond.is_none()
        && matches!(size, Size::Constant(_) | Size::Offsets(_));
    let start = seam_station.unwrap_or(start);
    // row `PF1568`: a piece to the End's plane off a run on a centre spine (not the edge's own
    // curve: the run's supports' centre curve, rows `PF1087`, `PF1144`) runs on its own
    // supports' centre curve, from the run's station plane at the crossing to the End's plane,
    // the edge's at its end: the pin retraces the new pair's intersection after the rollover
    // (`ProcessRollOver`). The run's centre curve past the crossing is the ball's on the
    // support it has left, and its planes fold about the rolled ball's centre (the rollover
    // ends of `end_rail_rollover`, r 1.75). The run's own spine where the run is on the edge's.
    let spine = if let (Some((_, ahead)), true) = (at.beyond, free) {
        // row PF4360: the piece on two planes runs on their offsets' intersection, the line
        // through the run's ball at the crossing, at unit speed from `at.t` toward the end
        let forward = ahead * dir;
        let Ok(line) = scx_curve::Line::new(before.centre() - forward * at.t, forward) else {
            return Ok(None);
        };
        Spine::from(scx_curve::Curve::Line(line))
    } else if to_edge {
        Spine::from(edge_curve.clone())
    } else if refold || (at.to == Toward::End && !free && centred_run) {
        // read on the run's side of the crossing where it is the run's own end (row PF2076)
        let side = if (dir > 0.0) == seam_end {
            Approach::Below
        } else {
            Approach::Above
        };
        let from = own.spine().jet::<1>(at.t, side);
        let plane = Some((from.point, from.d[0]));
        // toward the join, the join's section: the next link's station there where the
        // caller has it (row PF5769: off a centred run the run's station plane at its end is
        // its own spine's, which holds the old ball, not the next link's), else the run's
        // station plane at its end there, read on the run's side
        // (its normal turned to run the run's way: the next link's spine may run either way
        // into the join)
        let far = refold.then(|| {
            let end_side = if dir > 0.0 {
                Approach::Below
            } else {
                Approach::Above
            };
            let to = own.spine().jet::<1>(limit, end_side);
            match section {
                Some((p, n)) if n.dot(to.d[0]) < 0.0 => (p, -n),
                Some(held) => held,
                None => (to.point, to.d[0]),
            }
        });
        let (span, planes) = if dir > 0.0 {
            ([start, limit], [plane, far])
        } else {
            ([limit, start], [far, plane])
        };
        match super::open_centre_spine(
            edge_curve,
            span,
            &pair,
            seeds,
            before.offsets(),
            None,
            planes,
            false,
            tol,
            budget,
            stop,
        ) {
            Ok(centres) => {
                grown |= centres.grown;
                Spine::from(centres.spine)
            }
            // which ball an end's plane holds is not decided (row PF7410); a spent budget or a
            // stop is not that
            Err(no) => {
                if stop.is_set() {
                    return Err(TraceError::Stopped);
                }
                budget.charge(1)?;
                return no.undecided(e.named()).map_or(Ok(None), Err);
            }
        }
    } else {
        own.spine().clone()
    };
    // row PF5629: a held piece to the End whose seam ends at the End's vertex: its station there
    // passes through the seam's end, where nothing of its section lies on the face rolled off
    let pair = match (at.to, edge_t.get(at.end)) {
        (Toward::End, Some(&t_v)) => match seam_edge {
            Some(seam) => at_seam_vertex(body, pair, swap, seam, at.vertex, &spine, t_v, tol),
            None => pair,
        },
        _ => pair,
    };
    // row PF11737: past an open end the spine may cross the seam as well. From there on it is the
    // curve the face rolled onto meets the kept one in, and no section starts on the face rolled off
    // Its sections are measured from there: that it stands on both walls is read at every span. A
    // crossing past the end of a net of the run's is none of its walls' curve, and is passed over
    // ([`super::past_seam`]); any other that is not followed refuses the piece
    let mut followed_past = [false; 2];
    let (pair, spine) = match (at.to, edge_t.get(at.end), pick(&pair, swap).leads().last()) {
        (Toward::End, Some(&t_v), Some(lead))
            if held_from_spine
                && at.beyond.is_none()
                && seam_edge.is_some()
                && !splits_one(body, *pick(&run.faces(), swap), at.onto, budget, stop)? =>
        {
            let supports = [pick(&pair, swap), pick(&pair, keep)];
            let feet = [*pick(&seeds, swap), *pick(&seeds, keep)];
            let past = (at.end, t_v, limit);
            let faces = run.faces();
            let crossed = super::past_seam::over(
                body, &e, &spine, past, lead, faces, supports, feet, tol, budget, stop,
            )?;
            match crossed {
                Some((spine, cross)) => {
                    followed_past = [at.end == 0, at.end == 1];
                    (led_until(pair, swap, at.end, cross), spine)
                }
                None => (pair, spine),
            }
        }
        _ => (pair, spine),
    };
    let blend = Blend::new(pair, spine, size.clone(), own.section())
        .map_err(|cause| TraceError::Blend { cause })?
        .narrowing_as(own);
    let ring = round_closed || e.is_closed(body)?;
    let tracer = Tracer {
        held: Arc::default(),
        sides: super::Sides {
            followed: followed_past,
            ..super::Sides::default()
        },
        inward: [scx_num::vector2d::Vec2::default(); 2],
        body,
        edge: e,
        faces,
        blend,
        edge_t,
        tol,
        scale,
        vanish: [None, None],
        zeros: [None, None],
        // row PF4949: past the end face the rolled-on ball may meet a limit point of its
        // sections (its contact at the far side of the round it rolled onto) before the
        // run's own reach: the piece runs out there, its rail already off across that face
        runs_out: [0, 1].map(|x| at.cut.is_some() && x == at.end),
        extension: [scx_surface::blend::SURFACE_EXTENSION; 2],
        proved: [None, None],
        carries: None,
        settles: false,
        passes_side: [false; 2],
        unrolled: [None, None],
        swapped: [None, None],
        // the kept support is the run's; the round's is not a face's own surface ruled past it
        ruled: {
            let mut r = [false; 2];
            if let (Some(slot), Some(&was)) = (r.get_mut(keep), run.ruled.get(keep)) {
                *slot = was;
            }
            r
        },
        continued: {
            let mut r = [false; 2];
            if let (Some(slot), Some(&was)) = (r.get_mut(keep), run.continued.get(keep)) {
                *slot = was;
            }
            r
        },
        // the run's own mark: a held chamfer's piece owes its own sections' lengths, read
        // from its own blend
        sampled: run
            .sampled
            .or_else(|| on_round.then_some(Owed::TraceOnRound)),
        exits: run.exits(),
        exit_past_end: None,
        to_crossing: [super::Past::default(); 2],
        fold: None,
        rim: run.rim(),
        on_meeting: run.on_meeting,
        proofs: run.proofs(),
        stops: run.stops(),
        cut: run.cut(),
        entry: None,
        past: [false, false],
        grown: None,
        stretch: if leave == KeptLeave::Returns {
            super::Stretch::OffAndBack
        } else {
            super::Stretch::Edge
        },
        flat_past: [[None; 2]; 2],
        ring_rail: (ring || leave == KeptLeave::Returns).then_some(swap),
        planned: None,
        far_edge: [None; 2],
        after_exit: if free {
            AfterExit::Marches
        } else {
            AfterExit::RollsOn
        },
        creased: None,
        scanned: None,
    };

    // the first station: the same ball as the run's (the round is tangent to the face it
    // leaves along the seam, so the ball touching both there is one ball), within the
    // tolerance and the two stations' bounds
    budget.charge(1)?;
    let Ok(first) = tracer.blend.station_from(start, seeds) else {
        return Ok(None);
    };
    // over a slight crease (row PF2075) the ball is the run's turned onto the new face
    // ([`over_crease`]); across a smooth seam it is the run's own
    // A chamfer held from the edge (row PF5145) has no ball: its offset point is the spine's
    // point and each foot is measured from it along its face's section, over the crease as
    // over the face it leaves, so its first station is the run's own at the crossing too
    // row PF12016: a seam is smooth within its faces' fits, and a fitted net's normal leans from
    // the other face's by that much (6.5e-6 at the round of a boss's foot on a post), which moves
    // the foot of a ball of 2 by 1.3e-5 at the same centre: so the ball is turned there too
    let turned = if size.from_edge() {
        None
    } else {
        let spine = own.spine().jet::<1>(at.t, Approach::Above).d[0];
        over_crease(&before, round.surface(), round_uv, swap, spine)
    };
    let expected = match turned {
        Some(turned) => turned,
        None if at.swing > 0.0 && !size.from_edge() => return Ok(None),
        None => (before.centre(), before.feet()),
    };
    let near = tol + before.bound() + first.bound();
    // row PF1992: a held piece's station is its feet; its centre is the spine's point, while a
    // run between straight sections keeps constant offsets (`sections_straight`, the same
    // chamfer) whose centre is the offsets' meeting point, not a point the piece shares
    // (creased_island's run off two planes onto the island's round: feet equal to 1e-15,
    // centres 0.42 apart). Where both are held the centres are the same spine point.
    let held_piece = size.from_edge();
    let same = (held_piece || (first.centre() - expected.0).length() <= near)
        && first
            .feet()
            .iter()
            .zip(expected.1)
            .all(|(p, q)| (*p - q).length() <= near);
    if !same {
        return Ok(None);
    }
    // a chamfer held from the edge has no ball: its offset point is the spine's point and its
    // offsets the feet's distances from it (row PF5145), so no face can be too tight for it
    let held_from_edge = tracer.blend.size().from_edge();
    for (k, face) in faces.iter().enumerate() {
        if held_from_edge {
            break;
        }
        let surface = tracer.face(k)?.surface();
        let uv = *pick(&first.uv(), k);
        let offset = *pick(&first.offsets(), k);
        let kk = curvature_toward(surface, uv, first.centre() - *pick(&first.feet(), k));
        if 1.0 - offset * kk < -FOCAL {
            return Err(TraceError::TooTight {
                edge: e.named(),
                face: *face,
                offset,
                fits: 1.0 / kk,
                below: None,
                sampled: Some(Owed::BallNotEnclosed),
                bend: None,
            });
        }
        // the rolled-on foot is the run's at its certified crossing, on the seam: it may read
        // just off the round there, and the march decides whether it runs on onto it
        if k != swap && tracer.point_side(k, uv)? == UvSide::Outside {
            return Ok(None);
        }
    }
    // row PF8645: the rolled-on ball's own rail may stand short of the End's plane where the
    // kept rail meets it (its foot leans back from the section on the foot's torus): the piece
    // runs on until both rails are on the plane, as the pin's rollover ends them
    // perf: eight sections (`CAP_LEAD`) more for every piece rolled on to such an End, and a
    // section a step where its rail stands short
    let limit = if at.capped && at.to == Toward::End && !free {
        let Some(t) = both_on_end_plane(
            body,
            run,
            &tracer.blend,
            at,
            swap,
            first.uv(),
            [start, limit, dir],
            tol,
            budget,
        )?
        else {
            return Ok(None);
        };
        t
    } else {
        limit
    };
    budget.charge(1)?;
    let k0 = if tracer.blend.held_along() {
        tracer.first_knot(&first, dir)
    } else {
        tracer.blend.rail_knot(&first, Approach::Above)
    }
    .map_err(|cause| TraceError::Rail {
        edge: e.named(),
        cause,
    })?;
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
            .first_knot(&first, dir)
            .map_err(|cause| TraceError::Rail {
                edge: e.named(),
                cause,
            })?;
        (sampled, k0)
    } else {
        (tracer, k0)
    };
    tracer.held_before(&run.spans, &k0, dir, budget)?;
    let leg = tracer.march(&k0, dir, limit, join, false, budget, stop)?;
    // the kept rail reaches the join (or the End's plane) on its face; the rolled-on rail
    // does too (a whole piece), or leaves its face first (a piece that rolls on again, row
    // BL16u)
    // at a free end both rails leave their faces before the limit instead
    let left = leg.exits.iter().all(Option::is_some);
    // row PF1929: with `kept_may_leave` one rail of the two may leave, the kept one too
    // row PF8645: at a cap the kept rail may leave past the End's plane, which cuts it before
    let capped_before = past_cap.is_some_and(|t| {
        pick(&leg.exits, keep).is_some_and(|bracket| (bracket[0] - t) * dir >= 0.0)
    });
    let kept_on = pick(&leg.exits, keep).is_none() || (kept_may_leave && !left) || capped_before;
    // row PF5212: a rolled-on rail measured over the face it rolled off ends the leg at its
    // exit ([`super::Tracer::led_off`]): the piece is the part before it, and the roll-on
    // past that exit carries the kept rail on to the join. So does a rail rolled on round a
    // closed edge (row PF8638, [`super::Tracer::ends_off`])
    let led_out = !free && pick(&leg.exits, swap).is_some() && tracer.ends_off(swap);
    // row PF5642: a rolled-on rail that left its face and met its support's extended domain's
    // boundary hands the leg over ([`super::Leg::handed`]): as above, the roll-on past its exit
    // carries the kept rail on to the join
    let handed = pick(&leg.exits, swap).is_some() && leg.handed;
    // row PF4949: a stall once the rolled-on rail is off its face. Whether it left across the
    // end face, and whether the kept rail reached that face, is judged once the piece's leaves
    // are read (`crate::plan`'s `cut_short`), as for any piece ended on that exit
    let ran_out = at.cut.is_some() && leg.out && pick(&leg.exits, swap).is_some();
    let reached = (leg.reached == limit || led_out || handed || ran_out) && kept_on;
    if (leg.out && !ran_out) || (if free { !left } else { !reached }) {
        return Ok(None);
    }
    let exit = *pick(&leg.exits, swap);
    let gone = if free {
        None
    } else if exit.is_some() {
        Some(swap)
    } else if pick(&leg.exits, keep).is_some() && !capped_before {
        Some(keep)
    } else {
        None
    };
    let exits_at = [0, 1].map(|j| {
        let bracket = leg.exits.get(j).copied().flatten()?;
        Some(leg.rail_end(j, bracket))
    });
    let mut spans: Vec<RailSpan> = leg.spans;
    let mut joints = leg.joints;
    let mut valleys: Vec<Valley> = leg.valleys.iter().map(|v| v.1).collect();
    if dir < 0.0 {
        spans.reverse();
        joints.reverse();
        valleys.reverse();
    }
    let lo_hi = |stop_at: f64| {
        if dir > 0.0 {
            [start, stop_at]
        } else {
            [stop_at, start]
        }
    };
    let last = if ran_out { leg.reached } else { limit };
    let mut rails = [lo_hi(if led_out || handed { leg.reached } else { last }); 2];
    let mut ends = [[TraceEnd::RunsOut { t: start }; 2]; 2];
    for (j, end) in ends.iter_mut().enumerate() {
        if let Some(slot) = end.get_mut(at.end) {
            *slot = match (leg.exits.get(j).copied().flatten(), at.to) {
                (Some(bracket), _) if j == swap || free || gone == Some(j) => {
                    TraceEnd::Boundary { bracket }
                }
                (_, Toward::Join) => TraceEnd::Join { vertex: at.vertex },
                (_, Toward::End) => TraceEnd::RunsOut { t: last },
            };
        }
    }
    for (j, r) in rails.iter_mut().enumerate() {
        if let Some(at) = exits_at.get(j).copied().flatten()
            && (j == swap || free || gone == Some(j))
        {
            *r = lo_hi(at);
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
        <[Curve2; 2]>::try_from(curves).map_err(|_| TraceError::NotTwoFaces { edge: e.named() })?;
    // the piece's sections are on the spine it was marched on: its own centre curve past a
    // rollover to an End (row PF1568), else the run's
    let [p0, p1] = tracer.blend.supports();
    let blend = Blend::new(
        [p0.with_rail(c0), p1.with_rail(c1)],
        tracer.blend.spine().clone(),
        size.clone(),
        own.section(),
    )
    .map_err(|cause| TraceError::Blend { cause })?
    .narrowing_as(own);
    // the leg before the seam is on the face the run's rail left ([`RolledOff`])
    let left = *pick(&run.faces(), swap);
    let rolled = [0, 1].map(|k| (k == swap).then_some(left));
    super::chord_clear(
        &blend,
        (faces, rolled),
        &spans,
        (rails, [leg.clear; 2]),
        &tracer,
        budget,
        stop,
    )?;
    let exact = blend.exact();
    let wedge_unkept = run.wedge_unkept || tracer.sides.unkept(&spans);
    Ok(Some(Marched {
        run: Run {
            pieces: e.into(),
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
            held: tracer.held_feet(&run.held),
            exits: tracer.exits,
            exit_past_end: None,
            joined: run.joined,
            wedge_unkept,
            met_along: [None; 2],
            fold: None,
            rim: tracer.rim,
            on_meeting: tracer.on_meeting,
            // the kept support is the run's, on its copies where that is (row PF12844)
            unrolled: {
                let mut on = [None; 2];
                if let (Some(slot), Some(&was)) = (on.get_mut(keep), run.unrolled.get(keep)) {
                    *slot = was;
                }
                on
            },
            proofs: tracer.proofs,
            stops: tracer.stops,
            cut: tracer.cut.clone(),
            // a roll-on piece runs from its seam to its target: nothing past either
            lims: lo_hi(last),
            // the run on past an open end goes to the piece's own limit, its supports not
            // grown (the piece's reach is not the edge's): the net kept to its planned end
            // ([`super::room`]; a declared limitation, as a centre curve's run keeps its lims)
            room: Some(super::room::Room {
                caps: lo_hi(last),
                grown: [[[f64::NEG_INFINITY, f64::INFINITY]; 2]; 2],
                periods: [[None; 2]; 2],
            }),
            held_at: run.held_at,
            tol,
            swapped: [None; 2],
            ruled: tracer.ruled,
            continued: tracer.continued,
            stalls: [None; 2],
            walls_end: [None; 2],
            turn_end: [None; 2],
            handed: [false; 2],
            // a roll-on piece is the roll-on's own (its rails the march past the rollover)
            rolls_on: [true; 2],
            // the piece toward a join runs on into the next link there
            chain_on: [0, 1].map(|x| join.is_some() && x == at.end),
            retried: run.retried(),
            grown,
            join_cuts: [None; 2],
            feet: [None; 2],
            cones: [None; 2],
            radial: [false; 2],
            stations: Vec::new(),
            contacts: Vec::new(),
            folds: None,
            seam_crosses: [None; 2],
            valleys,
            seam_station,
            sheet_exits: [[None, None], [None, None]],
            creased: run.creased(),
        },
        whole: free || gone.is_none() || (at.cut.is_some() && gone == Some(swap)),
        left: gone,
    }))
}

/// Whether neither foot of the piece `run` moves by more than `zone` from the seam it starts at
/// to the one its rail `rail` leaves over: the two rails cross their seams at one station, and
/// no edge that short stands in a body, so the ball does not roll on across one seam and then the
/// other (row `PF6126`: a round between two equal rounds, symmetric, its two crossings `1e-14`
/// of its parameter apart). It only declines the piece: the chords between its ends do not bound
/// how far its rails run between them. Which crossing came first, and whether the foot on the face
/// kept read outside it by `4e-15`, was rounding; read as inside, the piece had no gap in that
/// face's loop.
fn no_width(run: &Run, rail: usize, zone: f64) -> bool {
    let [a, b] = *pick(&run.rails, rail);
    run.blend().supports().iter().all(|s| {
        let at = |t: f64| s.surface().point(s.rail().point(t));
        at(a).distance(at(b)) <= zone
    })
}

/// The most pieces one roll-on is chained through (row `BL16u`): each crosses one more
/// smooth seam before the join. The corpus chains two; a chain past this is refused.
const MOST_PIECES: usize = 8;

/// A chained roll-on (row `BL16u`): the pieces past run `k`'s smooth crossing `at` (over the
/// seam `boundary`), each but the last rolling on again across the next smooth seam of its
/// face before the join, with the crossing and seam each starts at; and the run of the
/// chain's other link at the join the last piece's section is on. `None` where it is not
/// such a roll-on: a piece is not built ([`march_piece`]), leaves its face otherwise than
/// across a smooth seam or where it entered it ([`no_width`]), or the last piece's faces are not
/// a link's at the join.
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
    next_runs: &mut NextRuns<'_>,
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
        let section = join_link_section(next_runs, k, first.lead(), cur, swap, at, budget, stop)?;
        // row PF12016: toward the chain's end a piece off the run's own faces comes back before it,
        // and one on them again ends as the run would have
        let returns = at.to == Toward::End && !first.faces().contains(&at.onto);
        let Some(m) = march_piece(
            body,
            cur,
            if at.to == Toward::End { first } else { cur },
            cur.blend().size(),
            at,
            swap,
            side,
            tol,
            scale,
            if across {
                KeptLeave::AcrossBoth
            } else if returns {
                KeptLeave::Returns
            } else {
                KeptLeave::Stays
            },
            round_closed && at.to == Toward::Join,
            section,
            budget,
            stop,
        )?
        else {
            return Ok(None);
        };
        if returns && m.whole {
            return Ok(None);
        }
        // row PF12016: toward the chain's end no link goes on, the last piece is the run's own.
        // A piece to a free end is whole where both its rails left their faces, the rolled-on
        // one across a smooth seam part way too: then it rolls on again from there
        let again = m.whole
            && at.to == Toward::End
            && matches!(
                pick(&m.run.ends(), swap).get(at.end),
                Some(TraceEnd::Boundary { .. })
            );
        if m.whole && at.to == Toward::End && !again {
            pieces.push((at, boundary, m.run));
            return Ok(Some((pieces, k)));
        }
        if m.whole && !again {
            let faces = m.run.faces();
            let [f0, f1] = faces;
            let next = if across {
                // row PF5535: across both seams, either slot order, as the two links' edges
                // may run either way into the join (the piece keeps the run's slots, the link
                // has its own), the piece's feet there the link's face by face; elsewhere the
                // order is the link's, as the plan reads it (`plan`'s `meets` compares the
                // faces in order)
                let own = next_runs.sharing(k, budget, stop)?;
                let mut found = None;
                for (i, r) in runs.iter().enumerate() {
                    stop.check()?;
                    budget.charge(1)?;
                    if (r.faces() == faces || r.faces() == [f1, f0])
                        && !own.contains(&i)
                        && feet_meet(body, &m.run, at.end, r, at.vertex, tol)
                    {
                        found = Some(i);
                        break;
                    }
                }
                found
            } else {
                let on_both = |r: &Run, _| r.faces() == faces;
                next_runs.apart(k, f0, at.vertex, on_both, budget, stop)?
            };
            // row PF2010: across both seams, the kept rail may reach its own seam exactly at
            // the join (an inner corner round whose tangent seam ends at the join's vertex):
            // the piece then joins the link on the rolled-on face and the face across that
            // seam, where the two balls are one
            let next = match next {
                Some(n) => Some(n),
                None if across => {
                    let own = next_runs.sharing(k, budget, stop)?;
                    let mut found = None;
                    for (i, r) in runs.iter().enumerate() {
                        stop.check()?;
                        budget.charge(1)?;
                        if !own.contains(&i)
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
                    // row PF8642: or that link's other rail rolls onto this run's kept face
                    // before the join, as this one's onto the link's: the two pieces, on the
                    // same two faces, meet there
                    if found.is_none() {
                        let kept = *pick(&faces, 1 - swap);
                        let crosswise = |r: &Run, end: usize| {
                            !r.faces().contains(&kept)
                                && leaves_before_join(r, end, at.onto, at.vertex)
                        };
                        found = next_runs.apart(k, at.onto, at.vertex, crosswise, budget, stop)?;
                    }
                    found
                }
                // row PF2075: round a closed chain of one edge the piece's link at the join
                // is the run itself, past the edge's seam vertex; row PF2381: on the faces
                // it rolled onto (the run's own where it rolled back), the piece from the
                // run's other end meeting it there
                None if round_closed
                    && (next_runs.ends(k, budget, stop)?)
                        .is_some_and(|x| x.contains(&at.vertex)) =>
                {
                    Some(k)
                }
                // row PF4478: the link at the join leaves its own face toward it too, onto the
                // same round, its kept rail running on to the join: the two pieces meet there
                // ([`meets_at`]), as the pin's one fillet geometry per tangent chain runs on
                // from one link to the next across the join (`create_smooth_edge_sequence`)
                None if !round_closed => {
                    meets_at(next_runs, k, first.lead(), &m.run, at, budget, stop)?
                }
                None => None,
            };
            pieces.push((at, boundary, m.run));
            return Ok(next.map(|n| (pieces, n)));
        }
        // the rolled-on rail leaves its face before the join: across a smooth seam, it
        // rolls on again from there; `across`, the kept rail does, onto its side's face
        let rail = if across { 1 - swap } else { swap };
        if m.left != Some(rail) && !again {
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
            // the end's own faces cut it
            if again && !leaves.is_empty() {
                pieces.push((at, boundary, m.run));
                return Ok(Some((pieces, k)));
            }
            return Ok(None);
        };
        // a seam at the end's own vertex is the End's to take, not a crossing before it
        if at.to == Toward::End
            && (body.edge(l.edge())).is_none_or(|g| g.ends().contains(&at.vertex))
        {
            return Ok(None);
        }
        let [a, b] = l.t();
        let next_at = Crossing {
            t: 0.5 * (a + b),
            end: at.end,
            vertex: at.vertex,
            onto: l.onto(),
            rail,
            to: at.to,
            swing,
            beyond: None,
            capped: false,
            cut: None,
            owed: l.owed_along(),
        };
        if no_width(&m.run, rail, body.resolution().zone().mm()) {
            return Ok(None);
        }
        pieces.push((at, boundary, m.run));
        (at, boundary) = (next_at, l.edge());
    }
    Ok(None)
}

/// Row `PF6150`: the join's section for a piece of [`chained`] marched from `cur` toward the
/// join, where the piece's faces (`cur`'s kept face and `at.onto`, in either slot order) are a
/// link's that ends at the join: that link's station plane there ([`joined_section`], row
/// `PF5769`), the one Join section the piece and the link both reach, as [`piece`] reads it.
/// The run's own station plane at its moved end (row PF1001) holds its crossing's ball on the
/// run's supports, not on the piece's: `hex_nut`'s corner piece rolled across both seams read the
/// join's ball 1.3e-5 from the link's there once the r 1 rounds' ribs were C1 cubics.
/// `None` where the march is not toward a join, no such link is found, or two such links name
/// different sections (the piece then ends on the run's station plane, as before).
///
/// # Errors
///
/// The budget's and the stop's ([`NextRuns::agreed`]).
#[allow(clippy::too_many_arguments)]
fn join_link_section(
    next: &mut NextRuns<'_>,
    k: usize,
    first: EdgeId,
    cur: &Run,
    swap: usize,
    at: Crossing,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3)>, TraceError> {
    if at.to != Toward::Join {
        return Ok(None);
    }
    let faces = [at.onto, *pick(&cur.faces(), 1 - swap)];
    let section = |r: &Run| joined_section(r, at.vertex);
    Ok(next.agreed(k, first, faces, at.vertex, section, budget, stop)?)
}

/// Row `PF4478`: the run of the chain's other link at the join `at.vertex` that a whole
/// roll-on `piece` toward it meets on its own piece: that run lies on the face the piece kept
/// (in either slot) but not on `at.onto`, its rail on the kept face runs on to the join, and its
/// other rail leaves its face before the join ([`TraceEnd::Boundary`]), which the plan reads as
/// that run's own roll-on toward the join. Both links' rails then roll over onto the same round
/// before their join, and the two pieces, on the same supports, meet at the join's section
/// (checked once both are traced, `plan::unmet_pieces`). The pin builds one fillet geometry
/// per smooth edge sequence and splits its faces only where a rail crosses an edge of its
/// support (`create_smooth_edge_sequence`, `split_fillet_geom`), so the two pieces are one
/// face of the round there (715ef369 at 0.3: solidcore-blend `fillet_executive/p1.rs`).
///
/// # Errors
///
/// The budget's and the stop's ([`NextRuns::off`]).
pub(crate) fn meets_at(
    next: &mut NextRuns<'_>,
    k: usize,
    edge: EdgeId,
    piece: &Run,
    at: Crossing,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, TraceError> {
    let swap = at.rail;
    let kept = *pick(&piece.faces(), 1 - swap);
    let takes = |r: &Run, end: usize| {
        !r.faces().contains(&at.onto) && leaves_before_join(r, end, kept, at.vertex)
    };
    Ok(next.off(k, edge, kept, at.vertex, takes, budget, stop)?)
}

/// Row `PF4478`: whether `run`'s rail on `kept` runs on to the join at `vertex`, its end `end`,
/// while its other rail ends short of it on the boundary of its face ([`TraceEnd::Boundary`]).
fn leaves_before_join(run: &Run, end: usize, kept: FaceId, vertex: VertexId) -> bool {
    let Some(j) = run.faces().iter().position(|f| *f == kept) else {
        return false;
    };
    let ends = run.ends();
    let at = |rail: usize| ends.get(rail).and_then(|r| r.get(end)).copied();
    at(j) == Some(TraceEnd::Join { vertex }) && matches!(at(1 - j), Some(TraceEnd::Boundary { .. }))
}

/// Row `PF8642`: whether the link `next` at the join of `at` rolls over toward it crosswise to
/// the whole roll-on `piece`: its rail on `at.onto` runs on to the join, and its other rail
/// leaves its face before the join, that face not the one the piece kept. The chain turns
/// there by a slight kink, and each link's ball has rolled onto the other's face before the
/// join (the drafted tray's chamfer: the straight rim's round is over the corner's chamfer
/// there, the corner's over the straight wall), so the two pieces are on the same two faces and
/// meet on the join's section, as [`meets_at`]'s two do (checked by `plan::unmet_pieces`).
///
/// Row `PF7802` (the pin's #36947): so do a small round's links along a chamfer that runs on into a
/// leaning rounded end: the seams there cross the edge at a slant, one rail meets its seam before
/// the join and the other past it. The pin takes one section across both blends there, short of
/// either's end row, each net held to it within the join's tolerance (`examine_n_fix_fillet_geoms`,
/// solidcore-blend `fillet_geom/p1.rs`). Here the ball on the two faces between is traced.
pub(crate) fn meets_across(body: &Brep, next: &Run, piece: &Run, at: Crossing) -> bool {
    let kept = *pick(&piece.faces(), 1 - at.rail);
    !next.faces().contains(&kept)
        && (next.pieces().ends(body))
            .and_then(|x| x.iter().position(|v| *v == at.vertex))
            .is_some_and(|end| leaves_before_join(next, end, at.onto, at.vertex))
}

/// Row `PF4478`: whether the roll-on pieces `a` and `b` of two links meet at the join
/// `vertex` ([`meets_at`]): each ends there with both rails at the join, on the same two
/// faces, their feet on each face within `tol`.
pub(crate) fn pieces_meet(a: &Run, b: &Run, vertex: VertexId, tol: f64) -> bool {
    let join = TraceEnd::Join { vertex };
    let end_of = |r: &Run| (0..2).find(|&e| r.ends().iter().all(|x| x.get(e) == Some(&join)));
    let (Some(ea), Some(eb)) = (end_of(a), end_of(b)) else {
        return false;
    };
    let feet = |r: &Run, e: usize| {
        let [s0, s1] = r.blend().supports();
        let [[a0, a1], [b0, b1]] = r.rails();
        let (t0, t1) = if e == 0 { (a0, b0) } else { (a1, b1) };
        [
            s0.shared().point(s0.rail().point(t0)),
            s1.shared().point(s1.rail().point(t1)),
        ]
    };
    let (fa, fb) = (feet(a, ea), feet(b, eb));
    let (af, bf) = (a.faces(), b.faces());
    (0..2).all(|i| {
        let Some(j) = bf.iter().position(|f| Some(f) == af.get(i)) else {
            return false;
        };
        matches!((fa.get(i), fb.get(j)), (Some(p), Some(q)) if (*p - *q).length() <= tol)
    })
}

/// The piece of `run` past its smooth crossing `at` (over the seam `boundary`) toward its own
/// end ([`Toward::End`], row `PF1002`): its rail on the face it keeps continues `run`'s, and
/// the crossing rail runs on `at.onto` from the seam on the support across it, both marched
/// as far as `run`'s kept rail ran on there. `None` where it is not such a piece
/// ([`march_piece`]) or a rail leaves its face before then.
///
/// # Errors
///
/// As [`piece`], but for a march that stalls ([`TraceError::Stalled`]): the roll-on over the seam is
/// then the one that is not built ([`TraceError::RollOn`]), and the size its rail still fits its
/// faces at is named as for any other.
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
        body,
        run,
        run,
        size,
        at,
        swap,
        side,
        tol,
        scale,
        KeptLeave::Stays,
        false,
        None,
        budget,
        stop,
    ) {
        Ok(Some(p)) if p.whole => Ok(Some(p.run)),
        Ok(_) => Ok(None),
        // #4037: the ball turns back on the face beyond, short of the end, and has no way on
        Err(TraceError::Stalled { .. }) => Err(TraceError::RollOn {
            edge: run.lead(),
            boundary,
            face: at.onto,
        }),
        Err(cause) => Err(cause),
    }
}

/// The run of the chain's other link at `at.vertex` that lies on `at.onto`, the one run `k`'s piece
/// past `at` rolls on to ([`piece`]); `None` where there is none. No marching: the piece itself is
/// traced only when the chain's own faces are built.
///
/// # Errors
///
/// The budget's and the stop's ([`NextRuns::apart`]).
pub(crate) fn next_of(
    next: &mut NextRuns<'_>,
    k: usize,
    at: Crossing,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, TraceError> {
    Ok(next.apart(k, at.onto, at.vertex, |_, _| true, budget, stop)?)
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
    joins_at_crossing_on(run, nx, at, tol)
}

/// [`joins_at_crossing`] onto the run `nx` that ends at the join: the next link's run, or the
/// piece that runs on its faces to the join there (row `PF4306`, the roll-on off and back
/// onto them mid-link).
pub(crate) fn joins_at_crossing_on(run: &Run, nx: &Run, at: Crossing, tol: f64) -> bool {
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

/// Where a kept rail meets the End's plane ([`kept_to_end_plane`], [`first_exit`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum EndPlane {
    /// The rail first reaches the plane at this spine parameter: the edge's end where it is
    /// on the plane there to the tolerance or past it already.
    At(f64),
    /// The rail is short of the plane at its reach: it stops short of the cap (or crosses
    /// it and comes back short), and the piece runs to the edge's end.
    Short,
}

/// The End's plane at the end `v` of `run`: a point of it and its normal out through `v` (the
/// held plane, [`crate::corner::held_out`], else square to the edge); `None` where it is not
/// read.
fn end_plane_at(body: &Brep, run: &Run, v: VertexId) -> Option<(Point3, Vec3)> {
    let point = body.vertex(v)?.point();
    let out = match crate::corner::held_out(body, run, v)? {
        Some(n) => n,
        None => -crate::runout::leaving(body, run.along(body).ok()?.at_vertex(body, v)?, v)?,
    };
    Some((point, out))
}

/// Row PF5308: where `run`'s rail on its kept face `keep`, run on past the vertex `v` to
/// `reach`, first crosses the End's plane there: the plane through `v` the End's cap lies on
/// (the held plane, [`crate::corner::held_out`], else square to the edge), read on the rail's
/// points from the edge's end `t_v` toward `reach` ([`first_exit`]). The round's sections
/// lean from that plane, so a rail meets it off the edge's end: F21's round of 134 on ruling
/// D59's F20 at V89, whose hole-side rail meets the square cap 0.097 past the edge's end
/// (the cap's spoke, [`crate::corner::missed_side_cap`]). The pin's #851 plate's rolled rail
/// at its top End lies 1.9e-7 off the plane at the edge's end: on it, to `tol`.
///
/// Row PF5347 keeps the two misses apart: `None` where the plane or the rail is not read
/// (no vertex, no edge direction or a refused foot for the held cap, no support), and
/// [`EndPlane::Short`] where the rail is short of the plane at its reach.
fn kept_to_end_plane(
    body: &Brep,
    run: &Run,
    keep: usize,
    v: VertexId,
    span: [f64; 2],
    tol: f64,
) -> Option<EndPlane> {
    let (point, out) = end_plane_at(body, run, v)?;
    let s = run.blend().supports().get(keep)?;
    first_exit(
        |t| (s.shared().point(s.rail().point(t)) - point).dot(out),
        span,
        tol,
    )
}

/// The most steps [`both_on_end_plane`] takes: each covers the foot's rate along the spine of
/// what is left, so a rate of a third reaches the tolerance from a ball's size in under 50.
const CAP_STEPS: usize = 64;

/// How many equal steps [`both_on_end_plane`] takes from the crossing to its first section, for
/// each to start from a foot near its own.
const CAP_LEAD: usize = 8;

/// Row `PF8645`: the spine parameter, from `t` along `dir`, where the rail of `blend` on the
/// face rolled onto (`swap`) is on the End's plane at the vertex of `at` too
/// ([`kept_to_end_plane`]'s plane): `t` itself where its foot there is on the plane to `tol` or
/// past it. Each step moves the station on by the foot's distance to the plane, which a foot
/// that follows the spine no faster than it goes never oversteps by more than `tol`. `None`
/// where a section has no ball before that, or the foot does not come to the plane.
#[allow(clippy::too_many_arguments)]
fn both_on_end_plane(
    body: &Brep,
    run: &Run,
    blend: &Blend,
    at: Crossing,
    swap: usize,
    mut seeds: [Point2; 2],
    [start, mut t, dir]: [f64; 3],
    tol: f64,
    budget: &mut Budget,
) -> Result<Option<f64>, TraceError> {
    let Some((point, out)) = end_plane_at(body, run, at.vertex) else {
        return Ok(None);
    };
    let speed = blend.spine().jet::<1>(t, Approach::Below).d[0].length();
    if speed.is_nan() || speed <= 0.0 {
        return Ok(None);
    }
    let mut from = start;
    for step in 0..CAP_STEPS {
        // the sections between the crossing and the first ask, each seeded by the one before
        let ask = if step < CAP_LEAD {
            from + (t - from) / (CAP_LEAD - step) as f64
        } else {
            t
        };
        budget.charge(1)?;
        let Ok(station) = blend.station_from(ask, seeds) else {
            return Ok(None);
        };
        seeds = station.uv();
        from = ask;
        if step + 1 < CAP_LEAD {
            continue;
        }
        let short = -(*pick(&station.feet(), swap) - point).dot(out);
        if short.is_nan() {
            return Ok(None);
        }
        if short <= tol && step + 1 == CAP_LEAD || short <= 0.0 {
            return Ok(Some(ask));
        }
        t = ask + dir * (short + tol) / speed;
    }
    Ok(None)
}

/// Row PF5347: the first point of `t_v..reach` where `side` (a rail's signed distance past
/// a plane, positive past it) is no longer negative, where the rail is past the plane at
/// `reach`. `side` is read at the pin's `NEAREST_APPROACH_SAMPLES` points from `t_v` toward
/// `reach` (the samples its End cap search starts from, `blend_corner::end`,
/// [`crate::corner::NEAREST_APPROACH_SAMPLES`]), and the first bracket of a sign change is
/// halved its `END_FACE_SOLVE_STEPS` times: the bracket `[t_v, reach]` alone could settle on
/// a later crossing of a rail that crosses the plane and comes back. [`EndPlane::At`] `t_v`
/// where `side(t_v)` is within `tol` of the plane or past it; [`EndPlane::Short`] where the
/// rail is short of the plane at `reach`, as before row PF5347 (a rail that crosses and comes
/// back short by its reach included: `end_rail_rollover`'s middle edge at r 1.9 crosses its
/// End's plane 0.006 past the edge's end and returns, and its round builds to the pin's
/// closed forms with the piece run to the edge's end; cut at that crossing, its cap falls
/// short); `None` where a reading is not a number.
fn first_exit(side: impl Fn(f64) -> f64, [t_v, reach]: [f64; 2], tol: f64) -> Option<EndPlane> {
    let read = |t: f64| {
        let d = side(t);
        (!d.is_nan()).then_some(d)
    };
    if read(t_v)? >= -tol {
        return Some(EndPlane::At(t_v));
    }
    if read(reach)? < 0.0 {
        return Some(EndPlane::Short);
    }
    let n = crate::corner::NEAREST_APPROACH_SAMPLES;
    let mut short = t_v;
    for i in 1..=n {
        let t = t_v + (reach - t_v) * (i as f64 / n as f64);
        if read(t)? < 0.0 {
            short = t;
            continue;
        }
        let mut past = t;
        for _ in 0..crate::corner::NEAREST_APPROACH_STEPS {
            let mid = 0.5 * (short + past);
            if read(mid)? >= 0.0 {
                past = mid;
            } else {
                short = mid;
            }
        }
        return Some(EndPlane::At(past));
    }
    Some(EndPlane::Short)
}

/// Slot `j` of a pair: the first for 0, else the second.
/// `pair` with support `swap`'s lead told that its seam ends at `vertex`, met by the station at
/// spine parameter `t_v` (row PF5629, [`scx_surface::blend::SeamVertex`]): where the support
/// is led, its seam's edge `seam` (the faces' shared edge the lead was made from) has `vertex`
/// for the end its span's end reads, and the spine's point at `t_v` and exactly that end of the
/// seam's span lie within `tol` of the vertex's point (both distances proved within, so a
/// non-finite one fails). Known from the body's topology and checked on the evaluated
/// positions, never read from how near a station's plane comes to the seam (t2 1218zzAA,
/// 1218zzB5). `pair` unchanged elsewhere.
#[allow(clippy::too_many_arguments)]
pub(super) fn at_seam_vertex(
    body: &Brep,
    pair: [Support; 2],
    swap: usize,
    seam: EdgeId,
    vertex: VertexId,
    spine: &Spine,
    t_v: f64,
    tol: f64,
) -> [Support; 2] {
    let leads = pick(&pair, swap).leads();
    let Ok((curve, span)) = curve_of(body, seam) else {
        return pair;
    };
    let is_lead = |lead: &scx_surface::blend::RolledOff| *curve == lead.seam && span == lead.span;
    if !leads.iter().any(is_lead) {
        return pair;
    }
    let Some(v) = body.vertex(vertex) else {
        return pair;
    };
    let p = v.point();
    let Some(edge) = body.edge(seam) else {
        return pair;
    };
    let ends = edge.ends();
    let spine_at = spine.jet::<1>(t_v, Approach::Above).point.distance(p);
    if !(spine_at <= tol) {
        return pair;
    }
    let [a, b] = span.map(|s| curve.point(s).distance(p) <= tol);
    let at_end = match (a, b) {
        (false, true) => true,
        (true, false) => false,
        _ => return pair,
    };
    if ends.get(usize::from(at_end)) != Some(&vertex) {
        return pair;
    }
    let met = Some(scx_surface::blend::SeamVertex { t: t_v, at_end });
    let leads = (leads.iter().cloned())
        .map(|lead| scx_surface::blend::RolledOff {
            vertex: if is_lead(&lead) { met } else { lead.vertex },
            ..lead
        })
        .collect();
    let [s0, s1] = pair;
    if swap == 0 {
        [s0.led_only_by(leads), s1]
    } else {
        [s0, s1.led_only_by(leads)]
    }
}

/// Whether faces `f` and `g` are two parts of one surface: at the edge between them the wall goes on
/// unchanged, and the spine keeps the edge's own exact curve (row PF11737).
///
/// # Errors
///
/// A spent budget or a stop, before two nets are compared point by point and before the body's size is
/// read, off its edges and vertices.
fn splits_one(
    body: &Brep,
    f: FaceId,
    g: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    use scx_surface::Surface;
    stop.check().map_err(|_| TraceError::Stopped)?;
    budget.charge(1)?;
    if f == g {
        return Ok(true);
    }
    let of = |f| body.face(f).map(scx_brep::Face::surface);
    let (Some(a), Some(b)) = (of(f), of(g)) else {
        return Ok(false);
    };
    let nets = match (a, b) {
        (Surface::Nurbs(a), Surface::Nurbs(b)) => Some([a, b]),
        // a definition may hold a base of any depth: its exact net tells the surface as well
        (Surface::Procedural(a), Surface::Procedural(b)) => Some([a.shared_net(), b.shared_net()]),
        _ => None,
    };
    if let Some([a, b]) = nets {
        if Arc::ptr_eq(a, b) {
            return Ok(true);
        }
        let points = a.points().points().len().min(b.points().points().len());
        budget.charge(points as u64)?;
        return Ok(a == b);
    }
    Ok(a == b
        || crate::past_opening::one_quadric(body, f, g, || {
            stop.check().map_err(|_| TraceError::Stopped)?;
            // three points an edge and one a vertex, each face's box left unread
            budget.charge(3 * body.edges().len() as u64 + body.vertices().len() as u64)?;
            Ok::<_, TraceError>(Some(body.span()))
        })?)
}

/// `pair` with the leads of support `swap` ended at the spine parameter `cross` toward the run's
/// `end`: past it the spine's point lies on that support itself (row PF11737).
fn led_until(pair: [Support; 2], swap: usize, end: usize, cross: f64) -> [Support; 2] {
    let leads = (pick(&pair, swap).leads().iter().cloned())
        .map(|lead| {
            let [lo, hi] = lead.on;
            let on = if end == 1 {
                [lo, Some(hi.map_or(cross, |hi| hi.min(cross)))]
            } else {
                [Some(lo.map_or(cross, |lo| lo.max(cross))), hi]
            };
            scx_surface::blend::RolledOff { on, ..lead }
        })
        .collect();
    let [s0, s1] = pair;
    if swap == 0 {
        [s0.led_only_by(leads), s1]
    } else {
        [s0, s1.led_only_by(leads)]
    }
}

fn pick<T>(pair: &[T; 2], j: usize) -> &T {
    let [a, b] = pair;
    if j == 0 { a } else { b }
}

#[cfg(test)]
mod tests {
    use super::{EdgeRoute, EndPlane, edge_carries, edge_route, first_exit};
    use scx_num::vector3d::{Point3, Vec3};

    /// The degree 1 edge from (0, 0, 0) through (1, 0, 0) to (2, k, 0) at t 0, 1, 2.
    fn poly(k: f64) -> scx_curve::Curve {
        let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        scx_curve::Curve::Nurbs(std::sync::Arc::new(
            scx_nurbs::NurbsCurve::new(
                knots,
                vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, k, 0.0]],
                None,
            )
            .unwrap(),
        ))
    }

    /// Row `PF5771` (t2 1220zzIU): the kink check runs from the edge station the piece
    /// marches from, not the run's crossing parameter. On [`poly`]`(1e-6)` (a kink at t 1, a
    /// ball of radius 1, `tol` 1e-7): the run's crossing at 1.01 toward the end at t 2 with
    /// the ball's centre at (0.99, 1, 0), whose edge section is at 0.99, across the kink; and
    /// reversed, the crossing at 0.99 toward the start with the centre at (1.01, 1, 0), its
    /// section at 1.01. Both old spans are clear of the kink, both marched spans cross it:
    /// both take the refold. On the straight edge the same two take the edge from 0.99 and
    /// 1.01. A centre whose section is past the join is no piece.
    #[test]
    fn the_route_is_checked_from_the_edge_station_the_piece_marches_from() {
        let (tol, ball) = (1e-7, [1.0, -1.0]);
        let (end, start) = (Point3::new(2.0, 1e-6, 0.0), Point3::new(0.0, 0.0, 0.0));
        let kinked = poly(1e-6);
        let up = Point3::new(0.99, 1.0, 0.0);
        let down = Point3::new(1.01, 1.0, 0.0);
        assert!(edge_carries(&kinked, [1.01, 2.0], end, ball, tol));
        assert!(edge_carries(&kinked, [0.99, 0.0], start, ball, tol));
        assert_eq!(
            edge_route(&kinked, up, [1.01, 2.0], end, ball, tol),
            EdgeRoute::Refold
        );
        assert_eq!(
            edge_route(&kinked, down, [0.99, 0.0], start, ball, tol),
            EdgeRoute::Refold
        );
        let straight = poly(0.0);
        let end = Point3::new(2.0, 0.0, 0.0);
        let EdgeRoute::Edge(t) = edge_route(&straight, up, [1.01, 2.0], end, ball, tol) else {
            panic!("no edge route up");
        };
        assert!((t - 0.99).abs() < 1e-12, "{t}");
        let EdgeRoute::Edge(t) = edge_route(&straight, down, [0.99, 0.0], start, ball, tol) else {
            panic!("no edge route down");
        };
        assert!((t - 1.01).abs() < 1e-12, "{t}");
        // a moved join: the refold, no section sought
        assert_eq!(
            edge_route(&straight, up, [1.01, 1.9], end, ball, tol),
            EdgeRoute::Refold
        );
        // the ball's section past the join: no piece
        let past = Point3::new(2.5, 1.0, 0.0);
        assert_eq!(
            edge_route(&straight, past, [1.01, 2.0], end, ball, tol),
            EdgeRoute::Refused
        );
    }

    /// Row `PF5771` (t2 1218zzIL): the edge's curve carries a piece toward the join only to
    /// the edge's own end. A degree 1 NURBS edge from (0, 0, 0) through (1, 0, 0) to
    /// (2, k, 0) at t 0, 1, 2, its join vertex at t 2, a ball of radius 1 at `tol` 1e-7: the
    /// run ending at the vertex (either way round: from 0.5 up to 2, or a reversed edge from
    /// its own crossing down to its start) is carried where the kink at t 1 turns the tangent
    /// by less than `tol` over the radius, and not where it turns farther. A join moved on the
    /// run's spine (its end at t 1.9, short of the vertex) is not carried, on a straight edge.
    #[test]
    fn the_edge_carries_a_piece_to_its_own_end_over_no_kink() {
        let (tol, ball) = (1e-7, [1.0, -1.0]);
        let straight = poly(0.0);
        let end = Point3::new(2.0, 0.0, 0.0);
        assert!(edge_carries(&straight, [0.5, 2.0], end, ball, tol));
        // a moved join: the run ends short of the vertex
        assert!(!edge_carries(&straight, [0.5, 1.9], end, ball, tol));
        // the reversed chain: toward the edge's start
        let start = Point3::new(0.0, 0.0, 0.0);
        assert!(edge_carries(&straight, [1.5, 0.0], start, ball, tol));
        assert!(!edge_carries(&straight, [1.5, 0.1], start, ball, tol));
        // a kink inside the piece: 1e-8 rad passes, 1e-6 rad does not, either way round
        let slight = poly(1e-8);
        assert!(edge_carries(
            &slight,
            [0.5, 2.0],
            Point3::new(2.0, 1e-8, 0.0),
            ball,
            tol
        ));
        assert!(edge_carries(&slight, [1.5, 0.0], start, ball, tol));
        let kinked = poly(1e-6);
        assert!(!edge_carries(
            &kinked,
            [0.5, 2.0],
            Point3::new(2.0, 1e-6, 0.0),
            ball,
            tol
        ));
        assert!(!edge_carries(&kinked, [1.5, 0.0], start, ball, tol));
        // a kink outside the piece is not crossed
        assert!(edge_carries(
            &kinked,
            [1.5, 2.0],
            Point3::new(2.0, 1e-6, 0.0),
            ball,
            tol
        ));
    }

    /// The signed distance past the plane through `o` with outward normal `out` of the rail
    /// `rail`.
    fn past(rail: impl Fn(f64) -> Point3, o: Point3, out: Vec3) -> impl Fn(f64) -> f64 {
        move |t| (rail(t) - o).dot(out)
    }

    /// Row PF5347's first-exit control: a rail that crosses the End's plane at t 0.5, turns
    /// back across it at t 1 and crosses it again at t 3 (its distance past the plane
    /// `(t - 0.5)(t - 1)(t - 3)`, signs - + - +) meets the cap first at t 0.5. A sign bracket
    /// over the whole span `[0, 4]` holds all three crossings, and halving it from its middle
    /// (t 2, short of the plane) settles on the one at t 3. A rail that reaches the plane
    /// only at t 3 (read short of it at every sample before) meets it there.
    #[test]
    fn the_first_crossing_of_a_returning_rail_is_its_end() {
        let rail = |t: f64| Point3::new((t - 0.5) * (t - 1.0) * (t - 3.0), t, 0.0);
        let side = past(rail, Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let Some(EndPlane::At(t)) = first_exit(&side, [0.0, 4.0], 1e-9) else {
            panic!("no crossing");
        };
        assert!((t - 0.5).abs() <= 1e-12, "{t}");
        let late = |t: f64| t - 3.0;
        let Some(EndPlane::At(t)) = first_exit(late, [0.0, 4.0], 1e-9) else {
            panic!("no crossing");
        };
        assert!((t - 3.0).abs() <= 1e-12, "{t}");
    }

    /// Row PF5347: a held cap. The rail `(t, 1, 0)` runs on past the edge's end at t 0 (the
    /// edge along x, its End's square plane x = 0). The cap held by a crease leans from the
    /// square plane about z, its outward normal `(3/5, -4/5, 0)`: the rail, one off the edge,
    /// meets it where `3 t / 5 = 4 / 5`, at t 4/3, past the square plane's t 0. The square cap
    /// reads the rail on its plane at the edge's end.
    #[test]
    fn a_held_cap_takes_the_rail_to_its_leaning_plane() {
        let rail = |t: f64| Point3::new(t, 1.0, 0.0);
        let o = Point3::new(0.0, 0.0, 0.0);
        let held = past(rail, o, Vec3::new(0.6, -0.8, 0.0));
        let Some(EndPlane::At(t)) = first_exit(held, [0.0, 2.0], 1e-9) else {
            panic!("no crossing");
        };
        assert!((t - 4.0 / 3.0).abs() <= 1e-12, "{t}");
        let square = past(rail, o, Vec3::new(1.0, 0.0, 0.0));
        assert_eq!(
            first_exit(square, [0.0, 2.0], 1e-9),
            Some(EndPlane::At(0.0))
        );
    }

    /// Row PF5347: a rail known to stop short (short of the plane at its reach, whether it
    /// never reaches it or crosses it at t 1 and comes back at t 2) is told apart from a plane
    /// not read (a reading that is not a number).
    #[test]
    fn a_rail_short_of_the_plane_is_not_a_missing_read() {
        assert_eq!(
            first_exit(|t| t - 5.0, [0.0, 4.0], 1e-9),
            Some(EndPlane::Short)
        );
        let back = |t: f64| -(t - 1.0) * (t - 2.0);
        assert_eq!(first_exit(back, [0.0, 4.0], 1e-9), Some(EndPlane::Short));
        assert_eq!(first_exit(|_| f64::NAN, [0.0, 4.0], 1e-9), None);
    }
}

#[cfg(test)]
mod one_wall_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made;

    use super::*;

    /// Two blocks apart whose tops are one plane, about different points: told so by the body's size, which
    /// is paid for off its edges and vertices. A top and a side are told apart before it is asked.
    #[test]
    fn the_size_two_quadrics_are_one_by_is_paid_for() {
        let doc = Document::default();
        let block = |x: f64| {
            let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let size = [Length::from_mm(5.0); 3];
            made::block(&at, size, &doc).unwrap().body
        };
        let mut cx = PlainCx::new();
        let both = boolean(
            &block(0.0),
            &block(20.0),
            BooleanOp::Union,
            &mut cx.cx(&doc),
        );
        let body = both.unwrap().body;
        let facing = |n: Vec3| {
            let on = move |f: &scx_brep::Face<'_>| match f.surface() {
                scx_surface::Surface::Plane(p) => p.frame().z().as_vec().dot(n).abs() > 0.9,
                _ => false,
            };
            body.faces()
                .filter(on)
                .map(scx_brep::Face::id)
                .collect::<Vec<_>>()
        };
        let top = body.bounding_box().unwrap().max().z;
        let mut tops = facing(Vec3::Z);
        tops.retain(|&f| {
            (body.face(f).unwrap().bounding_box().unwrap().min().z - top).abs() < 1e-3
        });
        let [f, g] = tops[..] else {
            panic!("{} tops", tops.len());
        };
        let ask = |g: FaceId, grant: u64| {
            let mut budget = Budget::new(grant);
            let got = splits_one(&body, f, g, &mut budget, &Stop::new());
            (got, budget.used())
        };
        let size = 3 * body.edges().len() as u64 + body.vertices().len() as u64;
        let (got, work) = ask(g, u64::MAX);
        assert!(got.unwrap());
        assert_eq!(work, 1 + size);
        assert!(matches!(ask(g, size).0, Err(TraceError::Exhausted(_))));
        let (got, work) = ask(facing(Vec3::X)[0], u64::MAX);
        assert!(!got.unwrap());
        assert_eq!(work, 1);
    }
}
