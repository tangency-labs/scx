// Written for solidcorex. Apache-2.0.

//! The trace run on past a net's open end (row `BL7n-a`): where an end face cuts a net
//! round obliquely, its rib can bulge past where the rails leave their faces, so the net
//! over the rails alone does not hold it. Whether it does is known only once the net is
//! cut, so every such end is run on before the net is built (row `PF1008`), as the pin
//! traces every such end past its faces
//! (`extend_before`/`extend_after` at a corner that is neither blending nor degenerate).
//! The pin's march past the end goes on while the feet stay on the supports' surfaces grown
//! by `reaching_extension` (`fillet_solver/trace_reach.rs`): the larger of half the
//! support's domain (`surface_extension_factor`) and the trace reach, an arc's march held
//! to its extension clipping (`fillet_solver/p4.rs`). Here the run is marched on from its
//! last span's end with both rails on their supports continued ([`trace_past`]) while both
//! feet stay inside those grown domains, within the run's own constraints there (row PF1992,
//! [`super::room`]: an arc's closing extension, a shared turn, a joined end, a law's held
//! span). Row PF5697: the former limit, half the traced spans' parameter, stopped a held
//! chamfer's net 0.0056 short of its end face's crossing
//! (`stepped_chamfers`, the chamfer of 1 past its whole cylinder). The rails, their ends and
//! every other part of the run stay as traced: only the spans and the blend's rails, over
//! which the net is built, run on (a vanishing other end keeps its closing piece, row
//! `PF1924`).
//!
//! A ball's run keeps the former limit: half the parameter its spans ran over as traced (however
//! far it was run on past the other end since), and no further than the run's own limit there; and
//! as much again past an end faces' crossing known to lie beyond that, as [`super::search_reach`].
//! Its
//! net then has its rows where it had them before the held chamfer's room. The planned end is a
//! round number on a body of round sizes, and so were the rows shared out up to it: a foot's round
//! of 1 beside an upright's net of 8 ran along the row at 1, where no crossing of the line is
//! proved ([`Blend::runs_along`]), and was sampled under Prove (row PF7198's `pass_order` tests).
//!
//! [`trace_past`]: super::trace_past

use super::room::EndCut;
use super::{AfterExit, Run, Tracer, own_closes, placeholder, valleys_on};
use scx_brep::Brep;
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_surface::blend::{Blend, RailSpan, rail_curve_closed};

use crate::TraceError;

/// A ball's open end is traced on past by this share of the trace's span (the pin's
/// `surface_extension_factor`).
pub(crate) const EXTENSION: f64 = 0.5;

/// `run` with its spans marched on past its `end` (0 or 1, the module docs), `traced` being the
/// run as it was before any end was run on and `far` how far past that end, as a length, the end
/// faces' crossing may lie (0 where none is known), no farther than
/// its planned end where the end faces' planes `planned` cut it ([`EndCut`]). `None` where there is nothing to run on: a
/// closed-form run (its ends are its faces' edges), a run that closes on a vertex at that
/// end, spans already at the run's limit, or a march that does not go on (its first station
/// not solved, a fold, a ball's stall short of its end faces' cut); the net is then built over the
/// run as traced.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn past_end(
    body: &Brep,
    [run, traced]: [&Run; 2],
    (end, far): (usize, f64),
    planned: Option<&EndCut>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    let typed = |r: Result<Option<Run>, TraceError>| match r {
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(_) => Ok(None),
        ok => ok,
    };
    typed(march_past(
        body,
        [run, traced],
        (end, far),
        planned,
        tol,
        budget,
        stop,
    ))
}

fn march_past(
    body: &Brep,
    [run, traced]: [&Run; 2],
    (end, far): (usize, f64),
    planned: Option<&EndCut>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    let e = run.along(body)?;
    let (Some(first), Some(last)) = (run.spans.first(), run.spans.last()) else {
        return Ok(None);
    };
    if run.closed.is_some() || run.closes.get(end).is_some_and(Option::is_some) {
        return Ok(None);
    }
    let held = run.blend.held_along();
    let room = run.room().filter(|_| held);
    if held && room.is_none() {
        return Ok(None);
    }
    let (lo, hi) = (first.t()[0], last.t()[1]);
    let (dir, from) = if end == 0 {
        (-1.0, *first)
    } else {
        (1.0, *last)
    };
    let t0 = if end == 0 { lo } else { hi };
    // perf: PF1992, the march runs on while both feet stay in their supports' grown domains
    // (no longer to the run's reach, PF5697, nor half its span before it): longer run-on legs
    // and nets at every such end where a support is broad
    let limit = if let Some(room) = &room {
        room.caps.get(end).copied().unwrap_or(t0)
    } else {
        let (Some(a), Some(b)) = (traced.spans.first(), traced.spans.last()) else {
            return Ok(None);
        };
        let lim = run.lims.get(end).copied().unwrap_or(t0);
        let want = t0 + dir * EXTENSION * (b.t()[1] - a.t()[0]);
        // nor past the run's own cap there, which leaves the net's ends apart round an arc
        let cap = run.room().and_then(|r| r.caps.get(end)).copied();
        let nearer = |to: f64, x: f64| if (to - x) * dir > 0.0 { x } else { to };
        let own = nearer(want, lim);
        // a crossing the run's own limit does not reach: on to it and that far again, as
        // [`super::search_reach`]; only the cap bounds that, so without one the limit stands
        let spine = run.blend.spine();
        let long = (spine.point(own) - spine.point(t0)).length();
        let to = if cap.is_some() && long > 0.0 && far > long {
            own + (own - t0) * (far / long)
        } else {
            own
        };
        cap.map_or(to, |cap| nearer(to, cap))
    };
    if !((limit - t0) * dir > 0.0) {
        return Ok(None);
    }
    let (_, edge_t) = e.curve(body)?;
    let tracer = Tracer {
        held: std::sync::Arc::default(),
        sides: super::Sides::default(),
        inward: [scx_num::vector2d::Vec2::default(); 2],
        body,
        edge: e,
        faces: run.faces,
        blend: run.blend.clone(),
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
        unrolled: [None, None],
        swapped: [None, None],
        ruled: run.ruled,
        continued: run.continued,
        sampled: run.sampled,
        exits: run.exits,
        exit_past_end: run.exit_past_end,
        to_crossing: [super::Past::default(); 2],
        fold: run.fold,
        rim: run.rim,
        on_meeting: run.on_meeting,
        proofs: run.proofs,
        stops: run.stops,
        cut: &run.cut,
        grown: room.as_ref().map(|r| r.grown),
        stretch: super::Stretch::PastEnd,
        flat_past: [[None; 2]; 2],
        ring_rail: None,
        planned: planned.filter(|_| held),
        far_edge: [None; 2],
        after_exit: AfterExit::RollsOn,
        creased: None,
        scanned: None,
    };
    // each rail's control at the span's end the march leaves from
    let seeds = from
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
    // the room in the turn of the feet the march leaves from
    let room = room.map(|r| r.aligned(station.near().uv));
    let tracer = Tracer {
        grown: room.as_ref().map(|r| r.grown),
        ..tracer
    };
    // a foot already outside its grown domain at the spans' end: no room past it
    if room.is_some_and(|r| !r.holds(station.near().uv)) {
        return Ok(None);
    }
    budget.charge(1)?;
    let k0 = tracer
        .first_knot(&station, dir)
        .map_err(|cause| TraceError::Rail {
            edge: e.named(),
            cause,
        })?;
    tracer.held_before(&run.spans, &k0, dir, budget)?;
    let mut leg = tracer.march(&k0, dir, limit, None, false, budget, stop)?;
    if leg.stall.is_some() && !held {
        up_to_the_cut(&tracer, &mut leg, end, planned, budget)?;
    }
    if leg.spans.is_empty() {
        return Ok(None);
    }
    let (spans, joints): (Vec<RailSpan>, Vec<_>) = if end == 0 {
        (
            leg.spans.iter().rev().chain(&run.spans).copied().collect(),
            leg.joints
                .iter()
                .rev()
                .chain(&run.joints)
                .copied()
                .collect(),
        )
    } else {
        (
            run.spans.iter().chain(&leg.spans).copied().collect(),
            run.joints.iter().chain(&leg.joints).copied().collect(),
        )
    };
    let own = run.blend.supports();
    let mut curves = Vec::with_capacity(2);
    for (j, (s, ends)) in own.iter().zip(run.ends).enumerate() {
        // the other end keeps its closing piece where the rail vanishes there (row PF1924):
        // the spans run on at `end` only, and a rail cut at the spans' far end would be read
        // past it, over the closing piece, as its last cubic continued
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
        run.blend.spine().clone(),
        run.blend.size().clone(),
        run.blend.section(),
    )
    .map_err(|cause| TraceError::Blend { cause })?
    .narrowing_as(&run.blend);
    // past the copies its support is unrolled into the leg is off the face (row PF7289)
    let reached = if end == 0 {
        spans.first().map(|s| s.t()[0])
    } else {
        spans.last().map(|s| s.t()[1])
    };
    if !super::joined_run::on_copies(
        body,
        &blend,
        run,
        (end, reached.unwrap_or(t0)),
        tol,
        budget,
        stop,
    )? {
        return Ok(None);
    }
    let wedge_unkept = run.wedge_unkept || tracer.sides.unkept(&spans);
    Ok(Some(Run {
        blend,
        spans,
        joints,
        valleys: valleys_on(run, &leg, end),
        wedge_unkept,
        held: tracer.held_feet(&run.held),
        ..run.clone()
    }))
}

/// A ball's `leg` that stalled, kept as far as its first span whose far section lies past the end
/// faces' cut `planned`: the cut's rib then lies on the net (row `PF9238`). Nothing of it is kept
/// where no span's does, or where no plane cuts the end, as at a corner with another round. The
/// spans on to the stall shorten toward a limit point of the sections, and a net that ends in one of
/// those can't be continued past its end, which a corner's march does.
// perf: a station solved at the end of each span up to the cut, only on a leg that stalled
fn up_to_the_cut(
    tracer: &Tracer<'_>,
    leg: &mut super::Leg,
    end: usize,
    planned: Option<&EndCut>,
    budget: &mut Budget,
) -> Result<(), TraceError> {
    let mut kept = 0;
    if let Some(cut) = planned {
        for (i, span) in leg.spans.iter().enumerate() {
            let feet = span
                .controls()
                .map(|[a, _, _, b]| if end == 0 { a } else { b });
            budget.charge(1)?;
            let Ok(s) = tracer.blend.station_from(far(span, end), feet) else {
                break;
            };
            let near = s.near();
            if cut.arc_past(near.centre, near.feet) {
                kept = i + 1;
                break;
            }
        }
    }
    leg.spans.truncate(kept);
    let reached = leg.spans.last().map(|s| far(s, end));
    let sign = if end == 0 { -1.0 } else { 1.0 };
    let inside = |j: &super::NetJoint| reached.is_some_and(|t| (t - j.t()) * sign > 0.0);
    let joints = leg.joints.iter().take_while(|j| inside(j)).count();
    leg.joints.truncate(joints);
    leg.valleys.retain(|(j, _)| *j < joints);
    Ok(())
}

/// The parameter at the far end of a `span` marched on past `end`.
fn far(span: &RailSpan, end: usize) -> f64 {
    let [a, b] = span.t();
    if end == 0 { a } else { b }
}
