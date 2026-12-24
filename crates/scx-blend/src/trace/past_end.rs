// Written for solidcorex. Apache-2.0.

//! The trace run on past a net's open end (row `BL7n-a`): where an end face cuts a net
//! round obliquely, its rib can bulge past where the rails leave their faces, so the net
//! over the rails alone does not hold it. Whether it does is known only once the net is
//! cut, so every such end is run on before the net is built (row `PF1008`), as the pin
//! traces every such end past its faces
//! (`extend_before`/`extend_after` at a corner that is neither blending nor degenerate),
//! by half the trace's own span (`surface_extension_factor`), and cuts the rib on that wider
//! surface. Here the run is marched on from its last span's end with both rails on their
//! supports continued ([`trace_past`]), by half the spine parameter its spans ran over as
//! traced (however far it was run on past the other end since) and no further than the run's
//! own limit there (the WR-609 reach, an arc's closing extension, a law's held span). The
//! rails, their ends and every other part of the run stay as traced: only the spans and the
//! blend's rails, over which the net is built, run on (a vanishing other end keeps its
//! closing piece, row `PF1924`).
//!
//! [`trace_past`]: super::trace_past

use super::{Run, Tracer, own_closes, placeholder, valleys_on};
use scx_brep::Brep;
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, RailSpan, rail_curve_closed};

use crate::TraceError;
use crate::chain::curve_of;

/// The pin's `surface_extension_factor`: an open end is traced on past by this share of
/// the trace's span.
const EXTENSION: f64 = 0.5;

/// `run` with its spans marched on past its `end` (0 or 1, the module docs), `traced` being
/// the run as it was before any end was run on. `None` where there is nothing to run on: a
/// closed-form run (its ends are its faces' edges), a run that closes on a vertex at that
/// end, spans already at the run's limit, or a march that does not go on (its first station
/// not solved, a fold, a stall); the net is then built over the run as traced.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn past_end(
    body: &Brep,
    run: &Run,
    traced: &Run,
    end: usize,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    let typed = |r: Result<Option<Run>, TraceError>| match r {
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(_) => Ok(None),
        ok => ok,
    };
    typed(march_past(body, run, traced, end, tol, budget, stop))
}

fn march_past(
    body: &Brep,
    run: &Run,
    traced: &Run,
    end: usize,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    let e = run.sole();
    let (Some(first), Some(last)) = (run.spans.first(), run.spans.last()) else {
        return Ok(None);
    };
    if run.closed.is_some() || run.closes.get(end).is_some_and(Option::is_some) {
        return Ok(None);
    }
    let (lo, hi) = (first.t()[0], last.t()[1]);
    let [lim_lo, lim_hi] = run.lims;
    let (dir, from, lim) = if end == 0 {
        (-1.0, *first, lim_lo)
    } else {
        (1.0, *last, lim_hi)
    };
    let t0 = if end == 0 { lo } else { hi };
    let (Some(a), Some(b)) = (traced.spans.first(), traced.spans.last()) else {
        return Ok(None);
    };
    let want = t0 + dir * EXTENSION * (b.t()[1] - a.t()[0]);
    let limit = if (want - lim) * dir > 0.0 { lim } else { want };
    if !((limit - t0) * dir > 0.0) {
        return Ok(None);
    }
    let (_, edge_t) = curve_of(body, e)?;
    let tracer = Tracer {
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
        settles: false,
        past: [true, true],
        unrolled: [None, None],
        swapped: [None, None],
        ruled: run.ruled,
        continued: run.continued,
        sampled: run.sampled,
        exits: run.exits,
        exit_past_end: run.exit_past_end,
        proofs: run.proofs,
        creased: None,
    };
    // each rail's control at the span's end the march leaves from
    let seeds = from
        .controls()
        .map(|[a, _, _, b]| if end == 0 { a } else { b });
    budget.charge(1)?;
    let station = tracer
        .blend
        .station_from(t0, seeds)
        .map_err(|cause| TraceError::Station { edge: e, cause })?;
    budget.charge(1)?;
    let k0 = tracer
        .rail_knot(&station, Approach::Above)
        .map_err(|cause| TraceError::Rail { edge: e, cause })?;
    tracer.held_before(&run.spans, &k0, dir, budget)?;
    let leg = tracer.march(&k0, dir, limit, None, false, budget, stop)?;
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
        <[Curve2; 2]>::try_from(curves).map_err(|_| TraceError::NotTwoFaces { edge: e })?;
    let [s0, s1] = own;
    let blend = Blend::new(
        [s0.with_rail(r0), s1.with_rail(r1)],
        run.blend.spine().clone(),
        run.blend.size().clone(),
        run.blend.section(),
    )
    .map_err(|cause| TraceError::Blend { cause })?;
    // past the copies its support is unrolled into the leg is off the face (row PF7289)
    let reached = if end == 0 {
        spans.first().map(|s| s.t()[0])
    } else {
        spans.last().map(|s| s.t()[1])
    };
    if !super::joined_run::on_copies(body, &blend, run, (end, reached.unwrap_or(t0)), tol, budget)?
    {
        return Ok(None);
    }
    Ok(Some(Run {
        blend,
        spans,
        joints,
        valleys: valleys_on(run, &leg, end),
        ..run.clone()
    }))
}
