// Written for solidcorex. Apache-2.0.

//! One run over a group of a chain's faces on the same two supports (row `PF2489`): the pin
//! builds one fillet geometry per smooth edge sequence (`create_smooth_edge_sequence`,
//! solidcore-blend `fillet_executive/p1.rs`) and splits it into faces by the rails'
//! classification intervals (`split_fillet_geom`, `fillet_solver/p1.rs`), so the faces of
//! consecutive links that sit on the same two supports, each meeting the next at a Join, are
//! pieces of one surface. Here the first member's run is marched on, on the spine joined
//! from its link across the group's other links ([`super::join_link`], lines and conics
//! too), to the group's far end, with both rails on their supports continued as
//! [`super::past_end`] marches them: the members' rails all lie on those two faces, so over
//! the group's span the continued supports are the faces. The first member's own parameter
//! is the spine's; each later link is read through its joint's map.

use std::sync::Arc;

use super::{AfterExit, NextOn, Run, Tracer, join_link, own_closes, placeholder, valleys_on};
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Debts, Owed};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_surface::blend::{
    Blend, NetJoint, Piece, RailSpan, RolledOff, Section, Spine, Support, rail_curve_closed,
};
use scx_surface::one_to_one::Halted;
use scx_surface::{Definition, Surface};

use crate::TraceError;
use crate::chain::curve_of;
use crate::unroll;

/// The run over a group ([`joined_run`]) and, for each link after the first, the spine
/// parameter at that link's own parameter.
pub(crate) struct JoinedRun {
    pub(crate) run: Run,
    /// The spine joined across the group's links (the run's own once marched).
    pub(crate) spine: Spine,
    /// Per link after the first, in order: `(joint, at, scale)`, the link's own parameter
    /// `u` read at spine parameter `joint + (u - at) / scale`. Its edge's two ends read at the
    /// joint and at the spine's end of its piece.
    maps: Vec<(f64, f64, f64)>,
}

impl JoinedRun {
    /// The spine parameter of the group's link `i` (0 the first) at its own parameter `u`.
    pub(crate) fn t(&self, i: usize, u: f64) -> Option<f64> {
        if i == 0 {
            return Some(u);
        }
        let &(joint, at, scale) = self.maps.get(i - 1)?;
        Some(joint + (u - at) / scale)
    }
}

/// A link after the first of a group ([`joined_run`]).
pub(crate) struct NextLink<'a> {
    pub(crate) edge: EdgeId,
    /// Its own run's supports, in the first link's order.
    pub(crate) supports: [&'a Support; 2],
    /// Its own run's centre curve, where the group is joined on the centre curves (the first
    /// link's run is on its own too) and not on the edges (row `PF7705`).
    pub(crate) centres: Option<&'a Curve>,
    /// What its own run's trace owes ([`Run::trace_debts`]).
    pub(crate) owes: Debts,
}

/// The part of the joined stretch read on each side of a joint for a turn of a chamfer's feet.
const SEEN: f64 = 1e-2;

/// `first`'s support `j` ruled past its face at the group's far end too, where `last`'s run is
/// (row PF9437): each link rules a support past its own open ends ([`super::ruled_past`]), and the
/// group's rails run past both. On the first's alone the net ran on past the far end by the
/// face's own polynomial, off the last link's rails, and the end face's cut missed them. `None`
/// where the first's already runs as far.
fn ruled_at_both(
    body: &Brep,
    first: &Run,
    last: &Run,
    j: usize,
) -> Result<Option<Support>, TraceError> {
    let Some(&face) = first.faces.get(j) else {
        return Ok(None);
    };
    let far = last.faces.iter().position(|&f| f == face);
    let Some(far) = far.filter(|&k| last.ruled.get(k) == Some(&true)) else {
        return Ok(None);
    };
    let (Some(own), Some(run_on)) = (
        first.blend.supports().get(j),
        last.blend.supports().get(far),
    ) else {
        return Ok(None);
    };
    let (Surface::Nurbs(a), Surface::Nurbs(b)) = (own.surface(), run_on.surface()) else {
        return Ok(None);
    };
    let Some(Surface::Nurbs(n)) = body.face(face).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    // its own surface, or that ruled: not a copy unrolled across a seam
    let own_face = first.ruled.get(j) == Some(&true) || a.domain() == n.domain();
    let over = a.domain().union(b.domain());
    if !own_face || over == a.domain() {
        return Ok(None);
    }
    let on = super::ruled_over(&n, over).map_err(|cause| TraceError::Extended { face, cause })?;
    Ok(Some(
        own.clone()
            .on_surface(Arc::new(Surface::Nurbs(Arc::new(on)))),
    ))
}

/// `first`'s run marched on past its end `end` (0 its start) along the spine joined across
/// `links` in order (each across the vertex the one before ends at), to spine parameter
/// `to`'s first (the module docs). `last` is the last link's own run and its end away from the
/// group. The joined run may run on past that end ([`super::past_end`])
/// as far as `to`'s second, the last link's own run's limit read on the joined spine (row
/// PF2544), as its own run may past its own end. Each link's stretch is led as the link's own
/// run is ([`led_along`]). `None` where the group is not one smooth spine
/// ([`super::join_link`]), `first` is a closed form's run, closes at an end, or is on a
/// spine joined at that end to other pieces than the group's, or the march does not reach `to`:
/// its faces are then built each on its own net, as before.
///
/// # Errors
///
/// The budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub(crate) fn joined_run(
    body: &Brep,
    first: &Run,
    end: usize,
    links: &[NextLink<'_>],
    last: (&Run, usize),
    to: impl Fn(&JoinedRun) -> Option<(f64, f64)>,
    size: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<JoinedRun>, TraceError> {
    match march_joined(body, first, end, links, last, to, size, tol, budget, stop) {
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(_) => Ok(None),
        ok => ok,
    }
}

#[allow(clippy::too_many_arguments)]
fn march_joined(
    body: &Brep,
    first: &Run,
    end: usize,
    links: &[NextLink<'_>],
    last: (&Run, usize),
    to: impl Fn(&JoinedRun) -> Option<(f64, f64)>,
    size: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<JoinedRun>, TraceError> {
    let e = first.along(body)?;
    if first.closed.is_some() || first.closes.iter().any(Option::is_some) {
        return Ok(None);
    }
    let (Some(from), Some(until)) = (first.spans.first(), first.spans.last()) else {
        return Ok(None);
    };
    let (_, edge_t) = e.curve(body)?;
    // the spine joined across the links, each from the far end of the one before
    // (row PF7073: a first run already traced on past an end, along the next link's edge to the
    // section their join holds ([`super::spine_past`]): what is joined at its other end stays,
    // and at this end the links are joined anew, which must give the pieces it was traced on)
    let held = first.blend.spine();
    let (before, after) = if end == 1 {
        (held.before().to_vec(), Vec::new())
    } else {
        (Vec::new(), held.after().to_vec())
    };
    let Ok(mut spine) = Spine::from_pieces(held.own().clone(), before, after) else {
        return Ok(None);
    };
    let (mut link, mut at_end) = (e.at_end(end), end);
    let mut joint = if end == 0 { edge_t[0] } else { edge_t[1] };
    let mut maps = Vec::with_capacity(links.len());
    // the faces whose own seam a joint is on (row PF2703): the rails cross it there
    let mut at_seam = [false; 2];
    // of those, the faces of revolution whose turn closes at every such seam (row PF9758)
    let mut of_turn = [true; 2];
    let mut on_rim = first.rim;
    let bend = first.blend.held_along().then_some(tol);
    for link_on in links {
        let next = link_on.edge;
        let shared = body
            .edge(link)
            .ok_or(TraceError::NoEdge { edge: link })?
            .ends()
            .get(at_end)
            .copied()
            .ok_or(TraceError::NoEdge { edge: link })?;
        // row PF5548: a chamfer held from the edge runs on along each link's own meeting
        let rim = if first.on_meeting && first.blend.size().from_edge() {
            // a distance and angle's by its distance, the only one it states
            let depth = first.blend.size().length().mm();
            super::next_rim(body, next, depth, budget, stop)?
        } else {
            None
        };
        on_rim = on_rim.or_else(|| rim.is_some().then_some(Owed::RimBetween));
        let on = link_on
            .centres
            .map(NextOn::Centres)
            .or_else(|| rim.as_ref().map(NextOn::Rim));
        let Some((joined, far)) = join_link(
            body,
            link,
            &spine,
            joint,
            shared,
            end == 1,
            next,
            on,
            size,
            bend,
        )?
        else {
            return Ok(None);
        };
        let piece = if end == 1 {
            joined.after().last()
        } else {
            joined.before().last()
        };
        let Some(p) = piece else {
            return Ok(None);
        };
        // the link's own ends are the joint and the piece's far end, also where the piece was cut
        // at a knot beside one ([`super::join_link`]): read by the cut's own map such an end
        // came out as far past the spine's, and the face with it (row PF6732)
        let (_, [na, nb]) = curve_of(body, next)?;
        let edge = body.edge(next).ok_or(TraceError::NoEdge { edge: next })?;
        let [near, off] = if edge.start().id() == shared {
            [na, nb]
        } else {
            [nb, na]
        };
        let scale = if near == p.at && p.t(off) == far {
            p.scale
        } else {
            (off - near) / (far - p.joint)
        };
        maps.push((p.joint, near, scale));
        for ((slot, turn), f) in at_seam.iter_mut().zip(&mut of_turn).zip(first.faces) {
            if on_own_seam(body, shared, f) {
                *slot = true;
                *turn &= seam_of_turn(body, shared, f);
            }
        }
        // the next join is at the far end of this link, the end away from the vertex shared
        at_end = usize::from(edge.start().id() == shared);
        (spine, link, joint) = (joined, next, far);
    }
    let (ran_on, joined) = if end == 1 {
        (held.after(), spine.after())
    } else {
        (held.before(), spine.before())
    };
    if !joined.starts_with(ran_on) {
        return Ok(None);
    }
    // the last link's run may itself be traced on past its far end, to the section its join
    // with the link beyond holds: the group's spine runs on along the same pieces, read on the
    // joined spine through that link's map
    let (last, far) = last;
    let beyond = if far == 1 {
        last.blend.spine().after()
    } else {
        last.blend.spine().before()
    };
    // (a link read by its centres has them run on themselves)
    let run_on = links.last().is_some_and(|l| l.centres.is_none()) && !beyond.is_empty();
    if let (Some(&(joint, at, scale)), true) = (maps.last(), run_on) {
        let on = beyond.iter().map(|p| Piece {
            curve: p.curve.clone(),
            joint: joint + (p.joint - at) / scale,
            at: p.at,
            scale: p.scale * scale,
            gap: p.gap,
        });
        let (mut before, mut after) = (spine.before().to_vec(), spine.after().to_vec());
        if end == 1 {
            after.extend(on);
        } else {
            before.extend(on);
        }
        let Ok(whole) = Spine::from_pieces(spine.own().clone(), before, after) else {
            return Ok(None);
        };
        spine = whole;
        // the pieces beyond may run on the meeting of an edge that is no link here
        on_rim = on_rim.or(last.rim);
    }
    let mut out = JoinedRun {
        run: first.clone(),
        spine: spine.clone(),
        maps,
    };
    let Some((limit, past)) = to(&out) else {
        return Ok(None);
    };
    let dir = if end == 0 { -1.0 } else { 1.0 };
    let (t0, span) = if end == 0 {
        (from.t()[0], *from)
    } else {
        (until.t()[1], *until)
    };
    if !((limit - t0) * dir > 0.0) {
        return Ok(None);
    }
    // a support whose own seam the rails cross at a joint is unrolled across it, as a
    // single link's rails crossing its face's seam (`crate::unroll`, research 80 `BL45f`): its
    // middle copy is the face's own surface, so the first link's spans read on it as they are;
    // one that does not close ([`unroll::Closes`]) keeps its group apart
    let (mut supports, mut ruled) = (first.blend.supports().clone(), first.ruled);
    for (j, (s, r)) in supports.iter_mut().zip(&mut ruled).enumerate() {
        if let Some(on) = ruled_at_both(body, first, last, j)? {
            (*s, *r) = (on, true);
        }
    }
    let mut unrolled = [None, None];
    let own = first.unrolled;
    for ((((s, slot), crossed), turns), own) in
        (supports.iter_mut().zip(&mut unrolled).zip(at_seam))
            .zip(of_turn)
            .zip(own)
    {
        if !crossed {
            continue;
        }
        // the first link's own run is on the copies already (row PF9123)
        if own.is_some() {
            *slot = own;
            continue;
        }
        // an analytic surface reads its period itself. So does a surface of revolution over the
        // seam its turn closes at (row PF9758: a spindle's seam crossing a valley's round parts
        // no face): its `u` is a whole turn by definition, one period, so a point's parameters
        // either side of that seam differ by the period and the rail runs on over it on the one
        // surface. Any other seam of a procedural support has no period and no unrolled copy to
        // cross it on (a revolved closed net's own seam, along `v`): the group keeps its split
        // there, the pin's. Told from the seam's two uses, before the march ([`seam_of_turn`])
        let n = match s.surface() {
            Surface::Nurbs(n) => n,
            Surface::Procedural(p)
                if turns && matches!(p.definition(), Definition::Revolution(_)) =>
            {
                continue;
            }
            Surface::Procedural(_) => return Ok(None),
            _ => continue,
        };
        let closes = unroll::Closes::paid(s.surface(), tol, budget, stop)?;
        let Some((axis, l)) = closes.one() else {
            return Ok(None);
        };
        let Some(u) = unroll::unrolled_paid(n, axis, l, budget, stop)? else {
            return Ok(None);
        };
        let own = n.knot_vector(axis).domain();
        let own = [own.min(), own.max()];
        let surface = Arc::new(Surface::Nurbs(Arc::new(u)));
        // each copy is the surface itself, so what it stands for holds over the copies too
        *s = match s.stand_in() {
            Some(a) => {
                Support::standing_for(surface, s.side(), s.rail().clone(), a.unrolled(axis, own))
            }
            None => Support::new(surface, s.side(), s.rail().clone()),
        };
        *slot = Some((axis, l));
    }
    let at_seam = unrolled.iter().any(Option::is_some);
    let each = supports.iter_mut().zip(first.blend.supports()).enumerate();
    for (j, (s, own)) in each {
        let later: Vec<_> = (out.maps.iter().copied())
            .zip(links.iter().filter_map(|l| l.supports.get(j)))
            .map(|(map, x)| (map, x.leads()))
            .collect();
        let leads = led_along(own.leads(), &later, end == 1);
        *s = s.clone().led_only_by(leads);
    }
    let blend = Blend::new(
        supports,
        spine,
        first.blend.size().clone(),
        first.blend.section(),
    )
    .map_err(|cause| TraceError::Blend { cause })?
    .narrowing_as(&first.blend);
    // a support unrolled across its seam is no longer the face's surface ruled past its domain
    let mut continued = first.continued;
    for ((r, c), u) in ruled.iter_mut().zip(continued.iter_mut()).zip(&unrolled) {
        *r &= u.is_none();
        *c &= u.is_none();
    }
    let tracer = Tracer {
        held: Arc::default(),
        sides: super::Sides::default(),
        inward: [scx_num::vector2d::Vec2::default(); 2],
        body,
        edge: e,
        faces: first.faces,
        blend,
        edge_t,
        tol,
        scale: 0.0,
        entry: None,
        vanish: [None, None],
        zeros: [None, None],
        runs_out: [false; 2],
        extension: [scx_surface::blend::SURFACE_EXTENSION; 2],
        proved: [None, None],
        carries: None,
        settles: false,
        passes_side: [false; 2],
        past: [true, true],
        unrolled,
        swapped: [None, None],
        ruled,
        continued,
        // across an unrolled seam the trace is the pin's sampled one, as a single link's
        // (research 80 `SE1j`); under another debt the seam's is listed beside it ([`Run::joined`])
        sampled: first
            .sampled
            .or_else(|| at_seam.then_some(Owed::TraceAtSeam)),
        exits: first.exits,
        exit_past_end: first.exit_past_end,
        to_crossing: [super::Past::default(); 2],
        fold: first.fold,
        rim: on_rim,
        on_meeting: first.on_meeting,
        proofs: first.proofs,
        stops: first.stops,
        cut: &first.cut,
        grown: None,
        stretch: super::Stretch::Edge,
        flat_past: [[None; 2]; 2],
        ring_rail: None,
        planned: None,
        far_edge: [None; 2],
        after_exit: AfterExit::RollsOn,
        creased: None,
        scanned: None,
    };
    // each rail's control at the span's end the march leaves from
    let seeds = span
        .controls()
        .map(|[a, _, _, b]| if end == 0 { a } else { b });
    budget.charge(1)?;
    let station = tracer
        .blend
        .station_from(t0, seeds)
        .map_err(|cause| TraceError::Station {
            edge: e.named(),
            cause,
        })?;
    budget.charge(1)?;
    let k0 = tracer
        .first_knot(&station, dir)
        .map_err(|cause| TraceError::Rail {
            edge: e.named(),
            cause,
        })?;
    tracer.held_before(&first.spans, &k0, dir, budget)?;
    let leg = tracer.march(&k0, dir, limit, None, false, budget, stop)?;
    if leg.out || leg.reached != limit || leg.spans.is_empty() {
        return Ok(None);
    }
    let run = first;
    // row PF9143: every link's debts, and the seam's, whatever the first link owes already
    let seam = at_seam.then_some(Basis::Sampled {
        owed: Owed::TraceAtSeam,
    });
    let owes = links
        .iter()
        .map(|l| l.owes)
        .chain(seam.map(Basis::debts))
        .fold(first.joined, Debts::with);
    // a sampled march has a joint only where a support turns across a line, a certified one at each
    // line it crosses. The net cuts a support at the last joint on a line, so a first link traced
    // certified keeps, before a sampled leg, only the joints its support turns at: at one more,
    // the leg's part of the net is on the wrong side of it (0.49 off the rails, issue 3391). At those
    // left out the net keeps its exact row, uncut ([`Run::stations`]): the support is less smooth across a
    // knot line it doesn't turn at, and a span over one stood farther off (a drum's rim round of 2 on nets
    // lost 3.5e-4 of its volume for 2.1e-4)
    let certified = run.sampled.is_none() && !run.blend.held_along();
    // perf: one turn test per joint of the first link, only where the leg is sampled and it is not
    let turning;
    let mut passed = Vec::new();
    let own_joints = if certified && tracer.sampled() {
        (turning, passed) = turning_joints(&tracer.blend, &run.joints, tol, budget, stop)?;
        turning.iter()
    } else {
        run.joints.iter()
    };
    let (spans, joints): (Vec<RailSpan>, Vec<_>) = if end == 0 {
        (
            leg.spans.iter().rev().chain(&run.spans).copied().collect(),
            (leg.joints.iter().rev())
                .chain(own_joints)
                .copied()
                .collect(),
        )
    } else {
        (
            run.spans.iter().chain(&leg.spans).copied().collect(),
            own_joints.chain(&leg.joints).copied().collect(),
        )
    };
    let own = tracer.blend.supports();
    let mut curves = Vec::with_capacity(2);
    for (j, (s, ends)) in own.iter().zip(run.ends).enumerate() {
        let closes = own_closes(&run.closes, ends);
        curves.push(match rail_curve_closed(&spans, &closes, j) {
            Some(c) => c,
            None => placeholder(s.rail().point(t0))?,
        });
    }
    let [r0, r1] =
        <[Curve2; 2]>::try_from(curves).map_err(|_| TraceError::NotTwoFaces { edge: e.named() })?;
    let [s0, s1] = own;
    let blend = Blend::new(
        [s0.with_rail(r0), s1.with_rail(r1)],
        tracer.blend.spine().clone(),
        tracer.blend.size().clone(),
        tracer.blend.section(),
    )
    .map_err(|cause| TraceError::Blend { cause })?
    .narrowing_as(&tracer.blend);
    // a leg that winds past the copies its support is unrolled into is off the face there
    // (row PF7289): the group is kept apart
    if !on_copies(body, &blend, run, (end, limit), tol, budget, stop)? {
        return Ok(None);
    }
    // a chord leans with its two feet, so where one turns at a joint (the edge was cut there,
    // [`crate::rail_split`]) one face over it would crease (row PF11637); an arc is tangent to its
    // faces at its feet on both sides
    if blend.section() == Section::Chord {
        let reach = SEEN * (limit - t0).abs();
        for &(joint, ..) in &out.maps {
            // the joint off the middle, clear of the places the search reads
            let over = [joint - 0.7 * reach, joint + reach];
            let least = crate::rail_split::turn_of(blend.section());
            let turns = blend
                .rail_corners(over, least, tol, budget, stop)
                .map_err(|cause| match cause {
                    Halted::Exhausted(x) => TraceError::Exhausted(x),
                    Halted::Stopped => TraceError::Stopped,
                })?;
            if !turns.is_empty() {
                return Ok(None);
            }
        }
    }
    let mut lims = run.lims;
    if let Some(l) = lims.get_mut(end) {
        *l = if (past - limit) * dir > 0.0 {
            past
        } else {
            limit
        };
    }
    // each end's own cap, the far one read through its link's map, where it is nearer than the
    // limit: one round an arc keeps the net's two ends apart (row PF8856)
    let mut caps = lims;
    let own_cap = run.room.and_then(|r| r.caps.get(1 - end).copied());
    let far_cap = (last.room.and_then(|r| r.caps.get(far).copied()))
        .zip(out.maps.last())
        .map(|(c, (joint, at, scale))| joint + (c - at) / scale);
    for (i, own) in [(1 - end, own_cap), (end, far_cap)] {
        if let (Some(c), Some(own)) = (caps.get_mut(i), own) {
            *c = if i == 0 { c.max(own) } else { c.min(own) };
        }
    }
    let wedge_unkept = run.wedge_unkept || tracer.sides.unkept(&spans);
    out.run = Run {
        held: tracer.held_feet(&run.held),
        blend,
        spans,
        joints,
        lims,
        // the joined spine's parameter is not the member's: its run on keeps these limits
        room: run.room.map(|r| super::room::Room { caps, ..r }),
        // the group's face is its net: no closed form is read off the joined spine
        exact: None,
        sampled: tracer.sampled,
        joined: owes,
        // the first link may keep its edge's curve where a later one runs on its faces' meeting
        rim: tracer.rim,
        unrolled,
        // row PF2811: a run's stations are on its own spine, not the joined one; the first link's joints
        // left out are on both
        stations: passed,
        contacts: Vec::new(),
        valleys: valleys_on(run, &leg, end),
        wedge_unkept,
        ..run.clone()
    };
    Ok(Some(out))
}

/// Those of `joints` at which `blend`'s support turns ([`Blend::turns_at_joint`]), and the spine
/// parameters of the others. A unit each before
/// it is asked, and one for each [`ITEMS`] items read of a blend's own net (its spans, and the points
/// of its sides where a span turns), counted over all the joints together. The stop is asked at each
/// joint and each time the reading is told of; the points of one turning span are read without it.
fn turning_joints(
    blend: &Blend,
    joints: &[NetJoint],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<NetJoint>, Vec<f64>), TraceError> {
    let mut pay = |units: u64| {
        if stop.is_set() {
            return Err(TraceError::Stopped);
        }
        budget.charge(units).map_err(TraceError::Exhausted)
    };
    let (mut kept, mut passed) = (Vec::new(), Vec::new());
    let mut read = 0;
    for j in joints {
        pay(1)?;
        let told = |n: usize| {
            read += n;
            let units = read / ITEMS;
            read %= ITEMS;
            pay(units as u64)
        };
        if blend.turns_at_joint(j, tol, told)? {
            kept.push(*j);
        } else {
            passed.push(j.t());
        }
    }
    Ok((kept, passed))
}

/// The items of a net read for a unit of work ([`turning_joints`]).
const ITEMS: usize = 64;

/// A later link's map onto the joined spine ([`JoinedRun`]) and its support's leads.
type Later<'a> = ((f64, f64, f64), &'a [RolledOff]);

/// `lead` read on the joined spine, whose parameter at the link's own `u` is
/// `joint + (u - at) / scale`.
fn read_along(lead: &RolledOff, map: (f64, f64, f64)) -> RolledOff {
    let (joint, at, scale) = map;
    let t = |u: f64| joint + (u - at) / scale;
    RolledOff {
        on: if scale > 0.0 {
            lead.on.map(|u| u.map(t))
        } else {
            let [lo, hi] = lead.on;
            [hi.map(t), lo.map(t)]
        },
        vertex: lead
            .vertex
            .map(|v| scx_surface::blend::SeamVertex { t: t(v.t), ..v }),
        before: (lead.before.as_deref()).map(|b| Arc::new(read_along(b, map))),
        ..lead.clone()
    }
}

/// The leads of one support along a joined run (row `PF1992`): `own`, the first link's, on its
/// stretch and each later link's on its own, `later` its map ([`JoinedRun`]) and leads in
/// order, the links run up the spine where `up`. The groove block's second top is reached from
/// the groove over the second round, and from the round's link over the round alone: with the
/// first link's leads all along, the groove's stations were measured with no leg on the groove
/// (6e-4 long at 0.5).
///
/// A lead's stretch ([`RolledOff::on`]) is cut at its link's joints, so the links led may come
/// in any order. The farthest link's is told first, and one that reaches a joint the next link
/// is led from runs on under it: the station at the joint itself is led too.
fn led_along(own: &[RolledOff], later: &[Later<'_>], up: bool) -> Vec<RolledOff> {
    let beyond = |t: f64, than: f64| if up { t > than } else { t < than };
    let mut out = Vec::new();
    // the joint the link ends at, and how far a lead that reaches it runs on
    let (mut joint, mut reach): (Option<f64>, Option<f64>) = (None, None);
    let mut cut = |leads: Vec<RolledOff>, near: Option<f64>| {
        let mut on_from_near = near;
        for lead in leads {
            let [lo, hi] = lead.on;
            let (from, to) = if up { (lo, hi) } else { (hi, lo) };
            let from = match (from, near) {
                (Some(a), Some(b)) if beyond(a, b) => Some(a),
                (a, None) => a,
                (_, b) => b,
            };
            let to = match (to, reach) {
                (Some(a), Some(b)) if beyond(b, a) => Some(a),
                (a, None) => a,
                (_, b) => b,
            };
            // on no station of its link: past the end the link is joined at
            let none =
                |end: Option<f64>| matches!((from, end), (Some(a), Some(b)) if !beyond(b, a));
            if none(joint) || none(to) {
                continue;
            }
            if from == near {
                on_from_near = match (on_from_near, to) {
                    (Some(a), Some(b)) => Some(if beyond(b, a) { b } else { a }),
                    _ => None,
                };
            }
            let on = if up { [from, to] } else { [to, from] };
            out.push(RolledOff { on, ..lead });
        }
        (joint, reach) = (near, on_from_near);
    };
    for (map, leads) in later.iter().rev() {
        cut(
            leads.iter().map(|l| read_along(l, *map)).collect(),
            Some(map.0),
        );
    }
    cut(own.to_vec(), None);
    out
}

/// Whether both rails of `blend`, `run`'s run on past its end `end` to `limit`, are proved to stay
/// within `tol` of the copies their supports are unrolled into ([`unroll::past_copies`], row
/// `PF7289`), each from where `run` has it end at its other end.
pub(super) fn on_copies(
    body: &Brep,
    blend: &Blend,
    run: &Run,
    (end, limit): (usize, f64),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    for ((s, face), [lo, hi]) in blend.supports().iter().zip(run.faces).zip(run.rails) {
        let far = if end == 0 { hi } else { lo };
        let (Some(face), Some(over)) = (
            body.face(face),
            Extent1d::new(far.min(limit), far.max(limit)),
        ) else {
            return Ok(false);
        };
        let past = unroll::past_copies(face.surface(), s.surface(), s.rail(), over, budget, stop)?;
        if past.is_none_or(|by| by > tol) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether an edge with `face` on both sides (its seam) ends at `v`.
fn on_own_seam(body: &Brep, v: VertexId, face: FaceId) -> bool {
    body.vertex(v).is_some_and(|x| {
        x.edges().any(|e| {
            let mut fs = e.fins().map(|f| f.face);
            matches!((fs.next(), fs.next(), fs.next()), (Some(a), Some(b), None) if a == b && a == face)
        })
    })
}

/// Whether each seam of `face` that ends at `v` is one its turn closes at: `face` a surface of
/// revolution, the middles of the seam's two uses strictly more than half a turn apart along `u`
/// and strictly less than half the range of `v` apart. That tells the seams of a sound chart apart:
/// it does not test that both uses are at one `v`, nor prove the period, which is the surface's
/// own. `false` where one is the generator's own seam, its uses apart along `v`.
fn seam_of_turn(body: &Brep, v: VertexId, face: FaceId) -> bool {
    let (Some(x), Some(f)) = (body.vertex(v), body.face(face)) else {
        return false;
    };
    let Surface::Procedural(p) = f.surface() else {
        return false;
    };
    let domain = p.domain();
    let Some(turn) = domain.u.period() else {
        return false;
    };
    let along = match domain.v {
        ParamDomain::Periodic { period, .. } => period,
        ParamDomain::Bounded(e) => e.length(),
        _ => f64::INFINITY,
    };
    matches!(p.definition(), Definition::Revolution(_))
        && x.edges()
            .filter(|e| e.fins().filter(|n| n.face == face).count() == 2)
            .all(|e| {
                super::uses_apart(f, e.id())
                    .is_some_and(|[du, dv]| du > 0.5 * turn && dv < 0.5 * along)
            })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_curve::{Curve, Line};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::Plane;

    /// A lead told by its seed, holding on `on`.
    fn lead(id: f64, on: [Option<f64>; 2]) -> RolledOff {
        RolledOff {
            surface: Arc::new(Surface::Plane(Plane::new(Frame::WORLD))),
            seam: Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap()),
            span: [0.0, 1.0],
            fin: Sense::Forward,
            seed: Point2::new(id, 0.0),
            on,
            vertex: None,
            before: None,
        }
    }

    /// The seed of the lead that holds at `t`, 0 where none does.
    fn at(leads: &[RolledOff], t: f64) -> f64 {
        leads.iter().find(|l| l.holds(t)).map_or(0.0, |l| l.seed.x)
    }

    /// Row PF1992: each stretch of a joined run is led by its own link's leads and by none
    /// where its link has none, in every order of led and unled links, up the spine and down
    /// it, the links' own parameters running with the spine or against it. A joint between two
    /// led links is led.
    #[test]
    fn each_stretch_is_led_as_its_own_link() {
        const ALL: [Option<f64>; 2] = [None, None];
        let joints = [5.0, 9.0, 12.0];
        for (up, dir) in [(true, 1.0), (false, -1.0)] {
            for (which, with) in (0..16_u32).flat_map(|w| [(w, 1.0), (w, -1.0)]) {
                let led = |i: u32| which & (1 << i) != 0;
                let id = |i: u32| f64::from(i) + 1.0;
                let of = |i: u32| {
                    if led(i) {
                        vec![lead(id(i), ALL)]
                    } else {
                        Vec::new()
                    }
                };
                let (own, rest) = (of(0), [of(1), of(2), of(3)]);
                let later: Vec<Later<'_>> = (joints.iter().zip(&rest))
                    .map(|(j, l)| ((j * dir, 4.0, 2.0 * with), l.as_slice()))
                    .collect();
                let got = led_along(&own, &later, up);
                let how = format!("links {which:04b} up {up} with {with}");
                for (i, t) in (0..4).zip([[1.0, 4.9], [5.1, 8.9], [9.1, 11.9], [12.1, 40.0]]) {
                    let want = if led(i) { id(i) } else { 0.0 };
                    assert_eq!(t.map(|t| at(&got, t * dir)), [want; 2], "{how} link {i}");
                }
                for (i, j) in (0..3).zip(joints) {
                    if led(i) && led(i + 1) {
                        assert!(got.iter().any(|l| l.holds(j * dir)), "{how} joint {j}");
                    }
                }
            }
        }
    }

    /// Row PF1992: a link's lead past its own end (row `PF6113`) keeps that end on the joined
    /// spine; past the end another link is joined at, that link's own leads are read instead.
    #[test]
    fn a_lead_past_a_link_s_end_gives_way_to_the_link_joined_there() {
        for (up, dir) in [(true, 1.0), (false, -1.0)] {
            // the bounds of "past `t` the way the links run", and the other way
            let ahead = |t: f64| if up { [Some(t), None] } else { [None, Some(t)] };
            let behind = |t: f64| if up { [None, Some(t)] } else { [Some(t), None] };
            let read = |own: &[RolledOff], later: &[Later<'_>]| {
                [-2.0, 2.0, 7.0, 11.0].map(|t| at(&led_along(own, later, up), t * dir))
            };
            // the first link from 0 to 5, the second from 5 to 10, its own parameter 4 at 5
            // and running with the spine
            let map = (5.0 * dir, 4.0, 1.0);
            let own = [lead(1.0, behind(0.0)), lead(2.0, ahead(5.0 * dir))];
            let next = [lead(3.0, behind(4.0)), lead(4.0, ahead(4.0 + 5.0 * dir))];
            assert_eq!(read(&own, &[(map, &next)]), [1.0, 0.0, 0.0, 4.0], "up {up}");
            assert_eq!(read(&own, &[(map, &[])]), [1.0, 0.0, 0.0, 0.0], "up {up}");
            // against the spine: above its own 4 is behind the joint, below -1 past its end
            let map = (5.0 * dir, 4.0, -1.0);
            let next = [lead(3.0, ahead(4.0)), lead(4.0, behind(4.0 - 5.0 * dir))];
            assert_eq!(read(&own, &[(map, &next)]), [1.0, 0.0, 0.0, 4.0], "up {up}");
        }
    }

    /// `body` with each wall that goes all the way round as its NURBS image, closed at a cut.
    fn cut_walls(body: &Brep) -> Brep {
        let turn = core::f64::consts::TAU;
        let mut draft = body.clone().into_draft();
        for face in body.faces() {
            let (Surface::Cylinder(_), Some(over)) = (face.surface(), face.uv_box()) else {
                continue;
            };
            let (lo, hi) = (over.min(), over.max());
            if hi.x - lo.x < turn - 1e-9 {
                continue;
            }
            // a turn is an exact difference from 0
            assert!(lo.x.abs() < 1e-9, "the wall is cut at 0: {}", lo.x);
            let over = Extent2d::from_bounds(0.0, lo.y, turn, hi.y).unwrap();
            let net = face.surface().to_nurbs(&over).unwrap();
            // the image of a leaning wall closes to rounding alone: its last row is made its first
            let mut points = net.points().points().to_vec();
            let across = net.knot_vector(ParamAxis::V).point_count();
            let last = points.len() - across;
            points.copy_within(..across, last);
            let rows = points.len() / across;
            let weights = net.weights().map(|w| {
                let mut w = w.points().to_vec();
                w.copy_within(..across, last);
                scx_nurbs_surface::Net::new(rows, across, w).unwrap()
            });
            let net = scx_nurbs_surface::NurbsSurface::new(
                net.knot_vector(ParamAxis::U).clone(),
                net.knot_vector(ParamAxis::V).clone(),
                scx_nurbs_surface::Net::new(rows, across, points).unwrap(),
                weights,
            )
            .unwrap();
            draft.face_mut(face.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
        }
        let done = draft.finish(&scx_brep::Document::default());
        done.map_err(|u| u.cause).unwrap().0
    }

    /// Row `PF7118` (t2 1284Z): a run joined over a NURBS wall's own cut, from either end, owes
    /// the cut's proof; a first link that owes another keeps it, and the cut's is listed beside it
    /// (row `PF9143`), as is what the later link owes.
    #[test]
    fn a_run_over_a_walls_cut_is_never_proved() {
        let body = cut_walls(&crate::link_edge::tests::rods(180.0));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let tol = scx_num::units::Length::from_mm(1e-4);
        let r = scx_num::units::Length::from_mm(0.05);
        let mut read = 0;
        for e in body.edges() {
            let v = e.end().id();
            let Some(next) = crate::chain::across_seam_vertex(&body, e.id(), v).unwrap() else {
                continue;
            };
            let on_cut = e.fins().any(|f| on_own_seam(&body, v, f.face));
            let pair = crate::EdgePieces::pair([e.id(), next]);
            if !on_cut || crate::link_edge::LinkEdge::of(&body, &pair).is_err() {
                continue;
            }
            let chain = crate::Chain::new(&body, &[e.id(), next]).unwrap();
            let size = crate::Size::Radius(r);
            let section = Section::Circle;
            let traced =
                crate::trace(&body, &chain, &size, section, tol, &mut budget, &stop).unwrap();
            let [a, b] = traced.runs() else {
                panic!("two links")
            };
            for (first, last, end) in [(a, b, 1), (b, a, 0)] {
                let far = match end {
                    1 => last.spans().last().unwrap().t()[1],
                    _ => last.spans().first().unwrap().t()[0],
                };
                for own in [None, Some(Owed::TraceContraction)] {
                    let mut first = first.clone();
                    first.sampled = own;
                    // any kind neither the first link nor the cut owes
                    let mut last = last.clone();
                    last.sampled = Some(Owed::ScxRetry);
                    let links = [NextLink {
                        edge: last.pieces().lead(),
                        supports: last.blend().supports().each_ref(),
                        centres: None,
                        owes: last.trace_debts(),
                    }];
                    let last = &last;
                    let run = joined_run(
                        &body,
                        &first,
                        end,
                        &links,
                        (last, end),
                        |jr| jr.t(1, far).map(|t| (t, t)),
                        r.mm(),
                        tol.mm(),
                        &mut budget,
                        &stop,
                    );
                    let run = run.unwrap().unwrap().run;
                    assert_eq!(run.sampled, own.or(Some(Owed::TraceAtSeam)), "end {end}");
                    let all: std::collections::BTreeSet<_> = run.trace_debts().sampled().collect();
                    let owed = [Owed::TraceAtSeam, Owed::ScxRetry].into_iter().chain(own);
                    assert_eq!(all, owed.collect(), "end {end}");
                    read += 1;
                }
            }
        }
        assert!(read > 0);
    }

    /// The mouth of the bore of radius 5 in a plate, cut by a wide trough and, at `x = 3`, by a
    /// step: one edge between two flat ends, which the bore's own seam, `seam` degrees round, parts.
    /// Both walls are nets, and each link's curve runs on past the flat end it is trimmed at.
    fn parted_mouth(seam: f64) -> (Brep, [EdgeId; 2], VertexId) {
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
        use scx_num::units::Length;
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        // under Sample a cut's curve is one spline over both ends it is trimmed at
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut cut = |a: &Brep, b: &Brep| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body;
        let rod = |at: Point3, z: Vec3, x: Vec3, r: f64, l: f64| {
            let f = Frame::new(at, z, x).unwrap();
            scx_testkit::bodies::made::cylinder(&f, mm(r), mm(l), &doc)
                .unwrap()
                .body
        };
        let slab = |at: Point3, sides: [f64; 3]| {
            let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            scx_testkit::bodies::made::block(&f, sides.map(mm), &doc)
                .unwrap()
                .body
        };
        let (s, c) = scx_num::fmath::sin_cos(seam.to_radians());
        let bore = rod(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0), 5.0, 12.0);
        let b = cut(
            &slab(Point3::new(-10.0, -10.0, 0.0), [20.0, 20.0, 12.0]),
            &bore,
        );
        let trough = rod(Point3::new(4.0, -30.0, 20.0), Vec3::Y, Vec3::X, 12.5, 60.0);
        let b = cut(&b, &trough);
        let b = cut(&b, &slab(Point3::new(3.0, -20.0, 4.0), [20.0, 40.0, 20.0]));
        let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let mut found = Vec::new();
        for e in b.edges() {
            for v in e.ends() {
                let Some(next) = crate::chain::across_seam_vertex(&b, e.id(), v).unwrap() else {
                    continue;
                };
                if e.id() < next {
                    found.push(([e.id(), next], v));
                }
            }
        }
        // the mouth alone lies above the step's floor
        found.retain(|&(_, v)| b.vertex(v).is_some_and(|x| x.point().z > 5.0));
        let [(links, v)] = found[..] else {
            panic!("one mouth: {found:?}")
        };
        (b, links, v)
    }

    /// Row `PF9123`: a run on two nets which is already traced on along its next edge
    /// ([`super::super::spine_past`]) is joined over that edge on the very same spine, from either
    /// end and in every mode: the edge's curve as far as it goes, past the end the edge is trimmed at.
    #[test]
    fn a_run_already_on_its_next_edge_is_joined_on_the_spine_it_has() {
        use scx_brep::op::Proofs;
        // which ends of a first run on its own edge were joined at
        let mut from = [false; 2];
        for seam in [60.0, -60.0] {
            let (body, [a, b], v) = parted_mouth(seam);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let tol = scx_num::units::Length::from_mm(5e-6);
            let r = scx_num::units::Length::from_mm(0.5);
            let chain = crate::Chain::new(&body, &[a, b]).unwrap();
            let section = Section::Circle;
            let size = crate::Size::Radius(r);
            let traced =
                crate::trace(&body, &chain, &size, section, tol, &mut budget, &stop).unwrap();
            for (e, next) in [(a, b), (b, a)] {
                let run = |x: EdgeId| traced.runs().iter().find(|r| r.lead() == x).unwrap();
                let (first, last) = (run(e), run(next));
                let edge = body.edge(e).unwrap();
                let end = usize::from(edge.end().id() == v);
                let (_, own) = curve_of(&body, e).unwrap();
                // the end the next edge is trimmed at, and how far its curve goes on there
                let (theirs, [na, nb]) = curve_of(&body, next).unwrap();
                let Curve::Nurbs(n) = theirs else {
                    panic!("a trimmed spline")
                };
                let far = usize::from(body.edge(next).unwrap().start().id() == v);
                let (off, stops) = if far == 1 {
                    (nb, n.domain().max())
                } else {
                    (na, n.domain().min())
                };
                let on = (theirs.point(off) - theirs.point(stops)).length();
                assert!(on > 0.5, "{next:?} is trimmed at {off}, {on} from {stops}");

                let along = first.along(&body).unwrap();
                let single = Spine::from(curve_of(&body, e).unwrap().0.clone());
                let past = super::super::spine_past(
                    &body,
                    &along,
                    &single,
                    own,
                    end,
                    next,
                    r.mm(),
                    true,
                    None,
                    None,
                    super::super::RunOn::Across,
                );
                let past = past.unwrap().unwrap();
                let ends = past.ends()[end].unwrap();
                let (joined, far_t) = join_link(
                    &body,
                    e,
                    &single,
                    own[end],
                    v,
                    end == 1,
                    next,
                    None,
                    r.mm(),
                    None,
                )
                .unwrap()
                .unwrap();
                assert_eq!(joined, past, "from {e:?}");
                // the whole curve is the spine's, not the edge's part of it run on
                let on = (past.point(ends) - theirs.point(stops)).length();
                assert!(on < tol.mm(), "from {e:?}: {on}");
                assert!((past.point(far_t) - theirs.point(off)).length() < tol.mm());
                // a run on its ball's centre curve is not joined along the edges
                let off_edge = |t: f64| (first.blend.spine().point(t) - single.point(t)).length();
                if own.iter().any(|&t| off_edge(t) > tol.mm()) {
                    continue;
                }
                from[end] = true;
                let mut already = first.clone();
                already.blend = Blend::new(
                    first.blend.supports().clone(),
                    past.clone(),
                    first.blend.size().clone(),
                    section,
                )
                .unwrap()
                .narrowing_as(&first.blend);
                let turned = first.faces != last.faces;
                let [s, t] = last.blend().supports();
                for proofs in Proofs::ALL {
                    let links = [NextLink {
                        edge: next,
                        supports: if turned { [t, s] } else { [s, t] },
                        centres: None,
                        owes: last.trace_debts(),
                    }];
                    let joined = joined_run(
                        &body,
                        &already.clone().under(proofs),
                        end,
                        &links,
                        (last, far),
                        |jr| jr.t(1, off).map(|t| (t, t)),
                        r.mm(),
                        tol.mm(),
                        &mut budget,
                        &stop,
                    );
                    let how = format!("from {e:?}, {proofs:?}");
                    let joined = joined.unwrap().unwrap_or_else(|| panic!("{how}: apart"));
                    assert_eq!(joined.spine, past, "{how}");
                    for u in [off, 0.5 * (off + stops), stops] {
                        let t = joined.t(1, u).unwrap();
                        let gap = (joined.spine.point(t) - theirs.point(u)).length();
                        assert!(gap < tol.mm(), "{how}: {gap} at {u}");
                    }
                }
            }
        }
        assert_eq!(from, [true; 2]);
    }

    /// The joints of a proved link on a wall of many smooth lines are read for a unit each, however many
    /// lines there are, and none is kept. On a blend's own net each 64 spans read cost a unit more, one
    /// joint's or many joints' together. A grant one short is exhausted, and a stop ends the reading.
    #[test]
    fn the_turn_tests_of_a_link_s_joints_are_paid() {
        use scx_num::interval::Ivl;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::blend::{KnotLine, Side};
        let blend = |net: NurbsSurface<3>, marked: bool| {
            let rail = placeholder(Point2::ORIGIN).unwrap();
            let wall = Support::new(
                Arc::new(Surface::Nurbs(Arc::new(net))),
                Side::Front,
                rail.clone(),
            );
            let wall = if marked { wall.of_blend_net() } else { wall };
            let floor = Surface::Plane(Plane::new(Frame::WORLD));
            let line = Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            Blend::new(
                [wall, Support::new(Arc::new(floor), Side::Front, rail)],
                Spine::from(Curve::Line(line)),
                scx_surface::blend::Size::Constant(scx_num::units::Length::from_mm(0.5)),
                Section::Circle,
            )
            .unwrap()
        };
        let joint = |axis: ParamAxis, knot: f64, over: [f64; 2]| {
            let line = KnotLine {
                support: 0,
                axis,
                knot,
            };
            let (on, other) = (Ivl::from(knot), Ivl::new(over[0], over[1]));
            let [u, v] = if axis == ParamAxis::U {
                [on, other]
            } else {
                [other, on]
            };
            let zero = Ivl::from(0.0);
            NetJoint::new(0.0, line, true, zero, [u, v, zero, zero]).unwrap()
        };
        let kept = |b: &Blend, joints: &[NetJoint], grant: Option<u64>, stop: &Stop| {
            let mut budget = grant.map_or_else(Budget::unlimited, Budget::new);
            let kept = turning_joints(b, joints, 1e-5, &mut budget, stop);
            let told = kept.map(|(k, passed)| {
                assert_eq!(k.len() + passed.len(), joints.len());
                k.len()
            });
            (told, budget.used())
        };
        let go = Stop::new();
        let stopped = Stop::new();
        stopped.set();
        let check = |b: &Blend, joints: &[NetJoint], units: u64| {
            let (n, used) = kept(b, joints, None, &go);
            assert_eq!((n.unwrap(), used), (0, units));
            assert_eq!(kept(b, joints, Some(units), &go).0.unwrap(), 0);
            let short = kept(b, joints, Some(units - 1), &go).0;
            assert!(matches!(short, Err(TraceError::Exhausted(_))), "{short:?}");
            let (ended, used) = kept(b, joints, None, &stopped);
            assert!(matches!(ended, Err(TraceError::Stopped)), "{ended:?}");
            assert_eq!(used, 0);
        };
        for n in [256_u32, 4096] {
            let at = |k: u32| f64::from(k) / f64::from(n);
            let mut knots = vec![0.0; 3];
            knots.extend((1..n).map(at));
            knots.extend([1.0; 3]);
            let points = (0..n + 2)
                .map(f64::from)
                .flat_map(|x| [[x, 0.0, 0.01 * x * x], [x, 1.0, 0.01 * x * x]])
                .collect();
            let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(n as usize + 2, 2, points).unwrap();
            let net = NurbsSurface::new(KnotVector::new(2, knots).unwrap(), across, net, None);
            let joints: Vec<_> = (1..n)
                .map(|k| joint(ParamAxis::U, at(k), [0.5, 0.5]))
                .collect();
            check(&blend(net.unwrap(), false), &joints, u64::from(n) - 1);

            // a flat net, its line down the section
            let mut knots = vec![0.0];
            knots.extend((0..=n).map(at));
            knots.push(1.0);
            let points = (0..=n)
                .flat_map(|k| [-1.0, 0.0, 1.0].map(|x| [x, at(k), 0.0]))
                .collect();
            let across = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(n as usize + 1, 3, points).unwrap();
            let net = NurbsSurface::new(KnotVector::new(1, knots).unwrap(), across, net, None);
            let b = blend(net.unwrap(), true);
            let narrow = joint(ParamAxis::V, 0.0, [0.4, 0.4]);
            check(&b, &[narrow; 5], 5);
            // a span each: the 64th joint's makes up the unit
            check(&b, &[narrow; 63], 63);
            check(&b, &[narrow; 64], 65);
            let wide = joint(ParamAxis::V, 0.0, [0.0, 1.0]);
            check(&b, &[wide; 3], 3 * (1 + u64::from(n) / 64));
        }
    }
}
