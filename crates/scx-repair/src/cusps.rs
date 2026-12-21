// Written for solidcorex. Apache-2.0.
//! Curve cusps healed without growing an accuracy (PF2083, the pin's `heal::curve_cusps`,
//! #25636): an edge whose NURBS curve fails the curve check's radius test (test 14 of the
//! pin's `AssertValid`, [`ShapeTest::Radius`]) is mended by an exact edit of its curve, its
//! uses' pcurves following, each done only where the check's own questions pass on the
//! result.
//!
//! **Items:** each edge the shape tests ([`scx_check::shapes`]) prove to fail test 14, in
//! edge order, with every parameter they fail at (the pin reads each test 14 report of its
//! `AssertValid` list); an edge the pin's sampled minimiser read is read again by the
//! certified test 14 (row PF5700, below).
//!
//! **The edits**, in the pin's order, the first certified kept:
//!
//! 1. **Trim** (the pin's strategy 14.1): where the curve runs past the edge's interval, the
//!    curve cut to it ([`Curve::restrict`]): the same point set on the edge, and the check's
//!    reading of whole spans no longer reaches a failure outside it.
//! 2. **Reparametrize** (14.1b, `try_reparameterize_edge_cusp`): where the interval is
//!    shorter than half the edge's length (at least 1), the curve and every pcurve mapped by
//!    one affine change of parameter onto `[0, max(length, 1)]`: the radius test's tolerance
//!    is the control box over at most one parameter unit on the edge (the pin's
//!    `bounded_radius_tol`, row PF4510) and, on a trim, the same over the mapped box (the
//!    pin's WR-560, row PF4556); the speed test still reads the parameter length, and the
//!    pin's ladder runs this edit wherever the radius fails. The geometry is the same.
//!    The rule, with the pin's five-step length, is [`scx_curve::length_shift`], which a
//!    loft's maker reads too (PF3602).
//! 3. **Split** (14.2, `try_split_3d_cusp_edge`): the edge cut at each failing parameter
//!    strictly inside it (moved onto a knot within `1e-7` of the interval's length, the
//!    pin's snap), each piece's curve and NURBS pcurves cut to the piece
//!    ([`Draft::split_edge`](scx_brep::Draft::split_edge), then [`Curve::restrict`]); the
//!    new vertices keep the edge's accuracy. With no failing parameter strictly inside, the
//!    cuts are where [`scx_curve::split_sharp_ends`] cuts the curve's sharp ends; after the
//!    cuts, a piece whose curve still fails a test is cut at its own sharp ends too (the pin's
//!    `validate_split_3d_cusp_edge`). All the cuts are planned on the curve before the draft
//!    is cut once.
//! 4. **Refit** (14.3, `try_refit_3d_cusp_edge`, PF2083 slice 2): the curve replaced over its
//!    interval by each candidate of [`refit`] in the pin's order (the certified refit within a
//!    quarter, two fifths and a tenth of the edge's tolerance; G1 bridges over hooks and
//!    cusps; least-squares cubics on 8, 16 and 32 spans). The uses follow the new curve as
//!    the pin's `sync_trims_for_replaced_3d_curve` (PF2083 slice 5, [`synced`]): a use whose
//!    pcurve's lift is not certified within the edge's tolerance of the candidate, or whose
//!    trim failed a shape test before, is given the candidate's exact pcurve on a plane
//!    (PF2258; the pin fits there too, which an import's accuracy refuses), else the first fit
//!    of [`trim2d`] against the candidate, either only where it passes the trim shape tests
//!    and its lift is certified within the tolerance (the pin's
//!    `validate_2d_uv_trim_candidate` order); the others keep their pcurves. A candidate
//!    with such a use and no such fit is refused (the pin's `Ok(false)`).
//!
//! **The 2D path** (PF2083 slice 3, the pin's `heal_2d_uv_trim_cusps`), after every edge:
//! each use whose NURBS pcurve fails the trim check's radius test (test 13,
//! [`TrimFault::Sharp`]), read again where the 3D path mended an edge. The edge is
//! reparametrized as in edit 2 (the pin's first try), else the use's pcurve replaced by each
//! fit of [`trim2d`] in the pin's order. Each is kept only when the body finishes and, on
//! the edge, that trim passes every shape test, no other trim fails one it passed, the curve
//! fails no test it passed (nothing undecided), and the gaps leave no more findings and no
//! more undecided gaps than the edge had (the pin accepts a fit within the original's sampled
//! gap, which may exceed the edge's tolerance).
//!
//! **One selection in every mode** (row PF5700). The certified check (`Proofs::Prove`)
//! reports test 14 once a run, where the radius is first proved below the tolerance, past the
//! stretch a stopped end clears; the pin's sampled minimiser (`Proofs::Sample`) reports the
//! least radius once an edge, which on a sharp end lies a hair short of the end (the
//! sharp-end cubic: `t = 0.99999833` against Prove's `0.99694`), where a split's end piece is
//! shorter than the resolution and is refused, as the pin refuses it. The heal therefore
//! takes its places from the certified reading in both modes
//! ([`scx_check::radius_failures`]): the findings themselves where they are certified, one
//! certified reading of each edge the sampled minimiser failed otherwise (its finding names
//! only the edge); with them, each inner run end (a knot held the degree times) that the run
//! before reaches below the tolerance ([`scx_check::radius_run_ends`]), where the pin's
//! minimiser reads that run's least: a cut at the run's first failing place alone leaves the
//! turn inside the next piece, against the next run (t2's repeated-knot case). Both modes
//! cut, bridge and refit at the same places, so Sample heals what
//! Prove heals, but for a stopped planar end, whose stretch Sample's own check does not yet
//! clear as Prove's does (row PF5720); the check's public finding stays the pin's least. The
//! certified reading's work is in the heal's report, as the rest of its work. An edge the sampled
//! minimiser fails whose certified reading proves no failure (undecided, or its share spent)
//! has no place to cut and is a failed item ([`CuspCause::NotCertified`]).
//!
//! **Certified on the check's questions** (as RP1 and RP2, not the pin's `GAP_SHARE`): an
//! edit is kept only when the body with it finishes and, on the edges it touched:
//!
//! - the curve check proves every test passes ([`CuspCause::StillFails`]): no failure and
//!   nothing undecided;
//! - no trim fails a shape test that passed before (the pin's `prev_ok && !trim_ok`); after a
//!   split every trim of the pieces passes (the pin certifies each piece's trims);
//! - the gaps ([`scx_check::edge_gaps`]: each edge against its faces, uses, vertices and own
//!   extent) leave no more findings and no more undecided gaps than the edge had: none at all
//!   after a split, whose new vertices and pieces the pin certifies outright.
//!
//! No accuracy is written but a split's copies of the edge's own, so none grows (the pin's
//! `count_grown_tolerances` guard holds by construction).
//!
//! **Retries.** The edits are the pin's ladder: each is tried only after the ones before it
//! were refused on the same edge, and so are the refit's candidates (targets, bridges, spans).
//! That is the pin's own fallback, declared as [`Owed::PinRetry`] (RD78): an edge mended by
//! an edit or candidate past the first one asked of it owes it, recorded on the edge.

use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report, Skipped, settle};
use scx_brep::{Brep, Changes, Draft, EdgeId, EdgeShape, Entity, FaceId, UseGeom};
use scx_check::{Finding, Findings, TrimFault, Undecided};
use scx_curve::{
    Curve, Curve2, PropertyError, ShapeTest, length_shift, shifted_nurbs, split_sharp_ends,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_nurbs::NurbsCurve;

use crate::error::{CuspCause, RepairCause, RepairDefect, RepairError};
use crate::heal::OnItemFailure;

mod refit;
mod trim2d;

/// The pin's snap of a split parameter onto a knot: within this share of the interval's
/// length (`try_split_3d_cusp_edge`'s `1e-7 * (hi - lo)`).
const KNOT_SNAP: f64 = 1e-7;

/// One item: an edge whose curve fails test 14, at these parameters.
struct Cusp {
    edge: EdgeId,
    at: Vec<f64>,
}

/// The edits of the ladder, in the pin's order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Edit {
    Trim,
    Reparametrize,
    Split,
    Refit,
}

/// The items of `found` (each edge failing test 14, its parameters in order): the
/// certified findings as listed; each edge whose test 14 the pin's sampled minimiser read
/// (listed in `found.unchecked` owing [`Owed::SampledCurveMinimum`]) at the places the
/// certified reading of it proves ([`scx_check::radius_failures`], row PF5700), with no
/// place where it proves none; with those, every inner run end the turn of the run before
/// reaches ([`scx_check::radius_run_ends`]). With them, the work the certified reading spent,
/// which the heal reports (row PF5700): charged on `cx.scratch` already, never again; and
/// whether an edge's certified reading spent its share of the budget (row PF6211,
/// [`scx_check::radius_failures_read`]).
///
/// # Errors
///
/// As [`scx_check::radius_failures`].
fn items(
    body: &Brep,
    found: &Findings,
    cx: &mut Cx<'_>,
) -> Result<(Vec<Cusp>, u64, bool), RepairError> {
    let sampled = |e: EdgeId| {
        found
            .unchecked
            .iter()
            .any(|&(of, owed)| of == Entity::Edge(e) && owed == Owed::SampledCurveMinimum)
    };
    let mut out: Vec<Cusp> = Vec::new();
    for f in &found.list {
        let Finding::CurveShape {
            edge,
            test: ShapeTest::Radius,
            at,
        } = *f
        else {
            continue;
        };
        let at = if sampled(edge) { None } else { Some(at) };
        match out.iter_mut().find(|c| c.edge == edge) {
            Some(c) => c.at.extend(at),
            None => out.push(Cusp {
                edge,
                at: at.into_iter().collect(),
            }),
        }
    }
    // one certified reading of every edge the sampled minimiser failed (one finding an edge)
    let reread: Vec<EdgeId> = out
        .iter()
        .filter(|c| sampled(c.edge))
        .map(|c| c.edge)
        .collect();
    // perf: one certified test 14 reading of each such edge under Sample (row PF5700)
    let (failures, spent, spent_share) =
        scx_check::radius_failures_read(body, &reread, cx).map_err(checked)?;
    for (edge, at) in failures {
        if let Some(c) = out.iter_mut().find(|c| c.edge == edge) {
            c.at.push(at);
        }
    }
    // the inner run ends a tight turn reaches, read from the run before (one reading a knot
    // held the degree times), so no piece carries the turn past them
    for c in &mut out {
        if !c.at.is_empty() {
            c.at.extend(scx_check::radius_run_ends(body, c.edge));
        }
    }
    out.sort_by_key(|c| c.edge);
    for c in &mut out {
        c.at.sort_by(f64::total_cmp);
        c.at.dedup();
    }
    Ok((out, spent.work, spent_share))
}

/// The edge's NURBS curve and interval in `body`.
fn nurbs_of(body: &Brep, e: EdgeId) -> Option<(Arc<NurbsCurve<3>>, Extent1d)> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Nurbs(c),
            interval,
        } => Some((Arc::clone(c), *interval)),
        _ => None,
    }
}

/// `100` scaled zeros of `t`, the pin's `100 * t.scaled_zero()` margin on an interval's end.
fn margin(t: f64) -> f64 {
    100.0 * scx_num::math::EFF_ZERO_PARAM * (1.0 + t.abs())
}

/// Edit 1: the curve cut to the interval, where it runs past it.
fn trim(d: &mut Draft, body: &Brep, e: EdgeId) -> Option<Vec<EdgeId>> {
    let (c, ivl) = nurbs_of(body, e)?;
    let nat = c.domain();
    if !(ivl.min() > nat.min() + margin(ivl.min()) || ivl.max() < nat.max() - margin(ivl.max())) {
        return None;
    }
    let cut = Curve::Nurbs(c).restrict(ivl).ok()?;
    let g = d.edge_mut(e)?;
    g.shape = EdgeShape::Curve {
        curve: cut,
        interval: ivl,
    };
    Some(vec![e])
}

/// Edit 2: the edge and its pcurves on `[0, max(length, 1)]`, where its interval is shorter
/// than half that.
fn reparametrize(d: &mut Draft, body: &Brep, e: EdgeId) -> Option<Vec<EdgeId>> {
    let (c, ivl) = nurbs_of(body, e)?;
    let shift = length_shift(&c, ivl)?;
    let base = if c.domain() == ivl {
        c
    } else {
        match Curve::Nurbs(c).restrict(ivl).ok()? {
            Curve::Nurbs(n) => n,
            _ => return None,
        }
    };
    let curve = Curve::Nurbs(Arc::new(shifted_nurbs(&base, shift)?));
    let interval = shift.extent(ivl)?;
    let edge = body.edge(e)?;
    let mut uses = Vec::new();
    for u in edge.uses() {
        let face = u.face().id();
        let UseGeom::Pcurve {
            curve: pc,
            interval: over,
        } = u.geom()
        else {
            continue;
        };
        uses.push((
            face,
            u.sense(),
            pc.reparametrized(shift)?,
            shift.extent(*over)?,
        ));
    }
    let g = d.edge_mut(e)?;
    g.shape = EdgeShape::Curve { curve, interval };
    for (face, sense, pc, over) in uses {
        d.edit_face(face, |f| {
            for l in &mut f.loops {
                for u in &mut l.uses {
                    if u.edge == e && u.sense == sense {
                        u.geom = UseGeom::Pcurve {
                            curve: pc.clone(),
                            interval: over,
                        };
                    }
                }
            }
        })?;
    }
    Some(vec![e])
}

/// The split parameters of `at` on `c` over `ivl`: strictly inside, each moved onto a knot
/// within the pin's snap, distinct, in order.
fn split_params(c: &NurbsCurve<3>, ivl: Extent1d, at: &[f64]) -> Vec<f64> {
    let (lo, hi) = (ivl.min(), ivl.max());
    let zero = scx_num::math::EFF_ZERO_PARAM * (1.0 + lo.abs().max(hi.abs()));
    let mut out: Vec<f64> = Vec::new();
    for &tf in at {
        if !(tf.is_finite() && tf > lo + zero && tf < hi - zero) {
            continue;
        }
        let p = c
            .knots()
            .iter()
            .copied()
            .find(|&k| k > lo + zero && k < hi - zero && (k - tf).abs() <= KNOT_SNAP * (hi - lo))
            .unwrap_or(tf);
        if !out.iter().any(|&x| (x - p).abs() <= zero) {
            out.push(p);
        }
    }
    out.sort_by(f64::total_cmp);
    out
}

/// The pieces of `c` between consecutive `cuts` (inside its domain, in order).
fn pieces_of(c: &NurbsCurve<3>, cuts: &[f64]) -> Option<Vec<NurbsCurve<3>>> {
    let dom = c.domain();
    let ends: Vec<f64> = std::iter::once(dom.min())
        .chain(cuts.iter().copied())
        .chain(std::iter::once(dom.max()))
        .collect();
    ends.windows(2)
        .map(|w| match w {
            [a, b] => c.trimmed(Extent1d::new(*a, *b)?).ok(),
            _ => None,
        })
        .collect()
}

/// The interior ends of `pieces`, strictly inside `(lo, hi)` by `zero`.
fn piece_ends(pieces: &[NurbsCurve<3>], lo: f64, hi: f64, zero: f64) -> Vec<f64> {
    pieces
        .iter()
        .take(pieces.len().saturating_sub(1))
        .map(|p| p.domain().max())
        .filter(|&s| s > lo + zero && s < hi - zero)
        .collect()
}

/// Where edit 3 cuts the edge (`c` over `ivl`): the failing parameters strictly inside (on a
/// knot within the pin's snap), else the cuts of the curve's sharp ends; then the sharp ends
/// of each piece whose curve still fails a test (the pin's `try_split_3d_cusp_edge` and
/// `validate_split_3d_cusp_edge`). In order, distinct.
fn split_plan(
    c: &NurbsCurve<3>,
    ivl: Extent1d,
    at: &[f64],
    res: scx_num::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, PropertyError> {
    let (lo, hi) = (ivl.min(), ivl.max());
    let zero = scx_num::math::EFF_ZERO_PARAM * (1.0 + lo.abs().max(hi.abs()));
    let mut params = split_params(c, ivl, at);
    let source = if c.domain() == ivl {
        c.clone()
    } else {
        match c.trimmed(ivl) {
            Ok(s) => s,
            Err(_) => return Ok(Vec::new()),
        }
    };
    if params.is_empty()
        && let Some(pieces) = split_sharp_ends(&source, res, budget, stop)?
    {
        params = piece_ends(&pieces, lo, hi, zero);
    }
    if params.is_empty() {
        return Ok(params);
    }
    let Some(pieces) = pieces_of(&source, &params) else {
        return Ok(Vec::new());
    };
    let mut extra = Vec::new();
    // perf: each piece's `split_sharp_ends` runs the full shape check, which the certify after
    // runs again on the same pieces (SD223); slow where a piece's radius is near its
    // tolerance (PF2148)
    for p in &pieces {
        // (the pin asks this of a piece failing any test; one passing every test has no
        // sharp end to cut, and `split_sharp_ends` answers `None` for it after the same
        // reading)
        if let Some(cut) = split_sharp_ends(p, res, budget, stop)? {
            let d = p.domain();
            let z = scx_num::math::EFF_ZERO_PARAM;
            extra.extend(
                piece_ends(&cut, d.min(), d.max(), 0.0)
                    .into_iter()
                    .filter(|&s| {
                        s > d.min() + z * (1.0 + s.abs()) && s < d.max() - z * (1.0 + s.abs())
                    }),
            );
        }
    }
    params.extend(extra);
    params.sort_by(f64::total_cmp);
    params.dedup_by(|a, b| (*a - *b).abs() <= zero);
    Ok(params)
}

/// Edit 3: the edge cut at `params` (strictly inside its interval, in order), each piece's
/// curve and NURBS pcurves cut to the piece.
fn split(d: &mut Draft, body: &Brep, e: EdgeId, params: &[f64]) -> Option<Vec<EdgeId>> {
    let (c, _) = nurbs_of(body, e)?;
    if params.is_empty() {
        return None;
    }
    // Cut from the last parameter down, so the edge keeps the first piece and each cut is
    // inside the edge's current interval.
    let mut pieces = vec![e];
    for &t in params.iter().rev() {
        let (_, new) = d.split_edge(e, t).ok()?;
        pieces.push(new);
    }
    let curve = Curve::Nurbs(c);
    for &p in &pieces {
        let (interval, faces) = {
            let ed = d.edge(p)?;
            let Some(EdgeShape::Curve { interval, .. }) = ed.shape() else {
                return None;
            };
            let mut faces: Vec<FaceId> = ed.uses().flatten().map(|u| u.face().id()).collect();
            faces.sort_unstable();
            faces.dedup();
            (*interval, faces)
        };
        let cut = curve.restrict(interval).ok()?;
        let g = d.edge_mut(p)?;
        g.shape = EdgeShape::Curve {
            curve: cut,
            interval,
        };
        for face in faces {
            let mut ok = true;
            d.edit_face(face, |f| {
                for l in &mut f.loops {
                    for u in &mut l.uses {
                        if u.edge != p {
                            continue;
                        }
                        if let UseGeom::Pcurve {
                            curve: pc @ Curve2::Nurbs(_),
                            interval: over,
                        } = &mut u.geom
                        {
                            match pc.restrict(*over) {
                                Ok(cut) => *pc = cut,
                                Err(_) => ok = false,
                            }
                        }
                    }
                }
            })?;
            if !ok {
                return None;
            }
        }
    }
    Some(pieces)
}

/// The uses of an edge re-made in `trial` for a refit candidate (the pin's
/// `sync_trims_for_replaced_3d_curve`): `to` is the edge, the candidate curve, its interval
/// and the edge's tolerance. Each use of the edge in `cur` whose pcurve's lift is not
/// certified within the tolerance of the candidate at the same parameter
/// ([`trim2d::lift_within`], the pin's `trim_same_parameter_gap_bound_within`), or whose
/// trim is in `faulty` (failed a shape test before, the pin's `check_bspline`), is given the
/// candidate's exact pcurve where the surface has one in closed form ([`exact_pcurve`]; the
/// pin fits a trace here too, which cannot follow a candidate whose parameter crowds into a
/// knot cluster within the tolerance: PF2258), else the first fit of [`trim2d::candidates`]
/// against the candidate (no failing parameter, as the pin's), either only where it passes the finish's checks of that one use under `res` (`Use::offered`: the
/// pin's periodic jump and pole dog-leg reads), the trim shape tests
/// ([`scx_check::trim_shape`], the pin's `check_bspline`), all in the pin's
/// `validate_2d_uv_trim_candidate`, and whose lift is certified within the tolerance, in the
/// pin's order: a fit that fails any of them is passed over for the next. `false` where such
/// a use has no NURBS pcurve, or its exact pcurve or every fit fails: the candidate is refused, as the pin's
/// `Ok(false)`.
fn synced(
    trial: &mut Draft,
    cur: &Brep,
    to: (EdgeId, &Curve, Extent1d, f64),
    faulty: &[(FaceId, EdgeId)],
    res: scx_num::Resolution,
    traces: &mut Budget,
    gauge: &mut Budget,
    stop: &Stop,
) -> Result<bool, RepairError> {
    let (edge, cand, ivl, tol) = to;
    let Some(e) = cur.edge(edge) else {
        return Ok(false);
    };
    for u in e.uses() {
        let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
            continue;
        };
        let face = u.face().id();
        let sense = u.sense();
        let surface = u.face().surface().clone();
        let on = trim2d::lift_within(&surface, pc, cand, ivl, tol, gauge, stop)?;
        if on && !faulty.contains(&(face, edge)) {
            continue;
        }
        let Curve2::Nurbs(old) = pc else {
            return Ok(false);
        };
        let src = trim2d::Source {
            surface: &surface,
            curve: cand,
            interval: ivl,
            tol,
        };
        let mut fit = None;
        let mut take = |c: NurbsCurve<2>| -> Result<bool, RepairError> {
            // A fit is taken when it passes the pin's `check_bspline` (one failing shape test
            // refuses it, and the next fit is offered) and its lift is certified within the
            // tolerance. The pin asks the shape first; both only refuse, so the fit taken is
            // the same in either order, and the lift is asked first here: the shape tests'
            // certify of a sampled reading below the tolerance costs far more than a lift.
            let c = Arc::new(c);
            let pc = Curve2::Nurbs(Arc::clone(&c));
            // The finish's checks of this one use with the fit in place, the candidate as the
            // edge (the pin's `assert_no_periodic_jump` and `trim_clears_pole_dog_leg`): a fit
            // the finish would refuse is passed over for the next, not left to refuse the
            // whole candidate.
            let held = trial
                .face(face)
                .and_then(|f| {
                    f.loops()
                        .flat_map(scx_brep::Loop::uses)
                        .find(|x| x.record().edge == edge && x.sense() == sense)
                })
                .and_then(|x| x.offered(&pc, ivl, res));
            if !matches!(held, Some(Ok(()))) {
                return Ok(false);
            }
            if !trim2d::lift_within(&surface, &pc, cand, ivl, tol, gauge, stop)? {
                return Ok(false);
            }
            // perf: tests 11 and 13 read on every fit within the tolerance (SD258: 2.9x to
            // 3.5x on the refit-sync tests)
            if !scx_check::trim_shape(u, &c, ivl, gauge, stop)
                .map_err(checked)?
                .is_empty()
            {
                return Ok(false);
            }
            fit = Some(pc);
            Ok(true)
        };
        // The candidate's own pcurve where the surface gives it in closed form (the exact
        // writer's `pcurve_of`, as every exact pcurve in scx is written); the pin's fits
        // of its traces only where it has none. Chosen by the pair, before either is
        // offered: an exact form refused is not followed by the fits.
        let taken = match exact_pcurve(cand, &surface, ivl, res) {
            Some(c) => take(c)?,
            None => trim2d::candidates(&src, old, &[], traces, stop, &mut take)?,
        };
        if !taken {
            return Ok(false);
        }
        let Some(pc) = fit else {
            return Ok(false);
        };
        trial.edit_face(face, |f| {
            for l in &mut f.loops {
                for x in &mut l.uses {
                    if x.edge == edge && x.sense == sense {
                        x.geom = UseGeom::Pcurve {
                            curve: pc.clone(),
                            interval: ivl,
                        };
                    }
                }
            }
        });
    }
    Ok(true)
}

/// `curve`'s exact pcurve on `surface` over `ivl` as a NURBS curve, where the pair has one in
/// closed form ([`scx_surface::pcurve_of`], within `res`'s approximation tolerance): today a
/// NURBS curve on a plane, through the plane's affine uv (a plane has no period, so no window
/// to move it into). `None` elsewhere (a chart form on a curved surface, a free-form surface,
/// a curve off the surface within the edge's tolerance), which leaves the pin's fits.
fn exact_pcurve(
    curve: &Curve,
    surface: &scx_surface::Surface,
    ivl: Extent1d,
    res: scx_num::Resolution,
) -> Option<NurbsCurve<2>> {
    if !matches!(surface, scx_surface::Surface::Plane(_)) {
        return None;
    }
    match scx_surface::pcurve_of(curve, surface, ivl, res).ok()? {
        Curve2::Nurbs(c) => Some(Arc::unwrap_or_clone(c)),
        _ => None,
    }
}

/// The trim shape failures of `found` on `edges`, as `(face, edge)` pairs.
fn trim_faults(found: &Findings, edges: &[EdgeId]) -> Vec<(FaceId, EdgeId)> {
    let mut out: Vec<_> = found
        .list
        .iter()
        .filter_map(|f| match *f {
            Finding::TrimShape { face, edge, .. } if edges.contains(&edge) => Some((face, edge)),
            _ => None,
        })
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// What the edge read before any edit: its trims' shape failures and its gaps' counts.
struct Before {
    trims: Vec<(FaceId, EdgeId)>,
    gaps: (usize, usize),
}

/// Whether `trial`, the body with an edit of `edit` that touched `touched`, passes the
/// check's questions (module docs); the cause where it does not.
fn certify(
    trial: &Brep,
    cusp: &Cusp,
    edit: Edit,
    touched: &[EdgeId],
    before: &Before,
    cx: &mut Cx<'_>,
    work: &mut u64,
    spent: &mut bool,
) -> Result<Result<(), CuspCause>, RepairError> {
    let shapes = scx_check::shapes(trial, touched, cx).map_err(checked)?;
    *work = work.saturating_add(shapes.spent.work);
    *spent |= findings_spent(&shapes);
    let curve_open = shapes
        .list
        .iter()
        .any(|f| matches!(f, Finding::CurveShape { .. }))
        || shapes
            .undecided
            .iter()
            .any(|u| matches!(u, Undecided::CurveShape { .. }));
    if curve_open {
        return Ok(Err(CuspCause::StillFails { edge: cusp.edge }));
    }
    let trims = trim_faults(&shapes, touched);
    let trims_ok = if edit == Edit::Split {
        trims.is_empty()
    } else {
        trims.iter().all(|t| before.trims.contains(t))
    };
    if !trims_ok {
        return Ok(Err(CuspCause::TrimFails { edge: cusp.edge }));
    }
    let gaps = scx_check::edge_gaps(trial, touched, cx).map_err(checked)?;
    *work = work.saturating_add(gaps.spent.work);
    *spent |= findings_spent(&gaps);
    let (n, u) = (gaps.list.len(), gaps.undecided.len());
    let gaps_ok = if edit == Edit::Split {
        n == 0 && u == 0
    } else {
        n <= before.gaps.0 && u <= before.gaps.1
    };
    if !gaps_ok {
        return Ok(Err(CuspCause::NotCertified { edge: cusp.edge }));
    }
    Ok(Ok(()))
}

fn checked(e: scx_check::CheckError) -> RepairError {
    match e {
        scx_check::CheckError::Exhausted { .. } => RepairError::Exhausted { item: 0, work: 0 },
        _ => RepairError::Cancelled,
    }
}

/// The trial `trial`, an edit `edit` that touched `touched`, finished and certified
/// ([`certify`]): the draft and its body where it passes, else `None` with `cause` set.
#[allow(clippy::too_many_arguments)]
fn attempt(
    trial: Draft,
    touched: &[EdgeId],
    cusp: &Cusp,
    edit: Edit,
    before: &Before,
    cx: &mut Cx<'_>,
    work: &mut u64,
    spent: &mut bool,
    cause: &mut CuspCause,
) -> Result<Option<(Draft, Brep)>, RepairError> {
    let tb = match trial.clone().finish(cx.doc) {
        Ok((tb, _)) => tb,
        Err(u) => {
            *cause = CuspCause::Finish {
                edge: cusp.edge,
                cause: Box::new(u.cause),
            };
            return Ok(None);
        }
    };
    match certify(&tb, cusp, edit, touched, before, cx, work, spent)? {
        Ok(()) => Ok(Some((trial, tb))),
        Err(c) => {
            *cause = c;
            Ok(None)
        }
    }
}

/// One item of the 2D path: a use of `edge` on `face` whose pcurve fails the trim radius
/// test, at these parameters.
struct SharpTrim {
    face: FaceId,
    edge: EdgeId,
    at: Vec<f64>,
}

/// The items of the 2D path in `found` (each `(face, edge)` failing the trim radius test, its
/// parameters in order).
fn sharp_trims(found: &Findings) -> Vec<SharpTrim> {
    let mut out: Vec<SharpTrim> = Vec::new();
    for f in &found.list {
        let Finding::TrimShape {
            face,
            edge,
            fault: TrimFault::Sharp,
            at,
            ..
        } = *f
        else {
            continue;
        };
        match out.iter_mut().find(|c| c.face == face && c.edge == edge) {
            Some(c) => c.at.push(at),
            None => out.push(SharpTrim {
                face,
                edge,
                at: vec![at],
            }),
        }
    }
    out.sort_by_key(|c| (c.edge, c.face));
    for c in &mut out {
        c.at.sort_by(f64::total_cmp);
        c.at.dedup();
    }
    out
}

/// The uses of the item's edge on its face with a NURBS pcurve over the edge's interval: the
/// use's sense and pcurve.
fn sharp_uses(body: &Brep, sharp: &SharpTrim) -> Vec<(Sense, NurbsCurve<2>)> {
    let Some(edge) = body.edge(sharp.edge) else {
        return Vec::new();
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Vec::new();
    };
    edge.uses()
        .filter(|u| u.face().id() == sharp.face)
        .filter_map(|u| match u.geom() {
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(pc),
                interval: over,
            } if over == interval => Some((u.sense(), (**pc).clone())),
            _ => None,
        })
        .collect()
}

/// Whether `found` has a curve shape finding on `edge`.
fn curve_faults(found: &Findings, edge: EdgeId) -> bool {
    found
        .list
        .iter()
        .any(|f| matches!(f, Finding::CurveShape { edge: e, .. } if *e == edge))
}

/// What an item of the 2D path read before any edit: its edge's trim shape failures, whether
/// its curve failed a shape test, and its gaps' counts.
struct TrimBefore {
    trims: Vec<(FaceId, EdgeId)>,
    curve: bool,
    gaps: (usize, usize),
}

/// `trial`, an edit of the item's use that touched `touched`, finished and certified: the
/// item's trim passes every shape test, no other trim of the edge fails one it passed, the
/// curve fails no test it passed, and the edge's gaps leave no more findings and no more
/// undecided gaps than it had. The draft and its body where it passes, else `None` with
/// `cause` set.
fn attempt_trim(
    trial: Draft,
    touched: &[EdgeId],
    sharp: &SharpTrim,
    before: &TrimBefore,
    cx: &mut Cx<'_>,
    work: &mut u64,
    spent: &mut bool,
    cause: &mut CuspCause,
) -> Result<Option<(Draft, Brep)>, RepairError> {
    let edge = sharp.edge;
    let tb = match trial.clone().finish(cx.doc) {
        Ok((tb, _)) => tb,
        Err(u) => {
            *cause = CuspCause::Finish {
                edge,
                cause: Box::new(u.cause),
            };
            return Ok(None);
        }
    };
    let shapes = scx_check::shapes(&tb, touched, cx).map_err(checked)?;
    *work = work.saturating_add(shapes.spent.work);
    *spent |= findings_spent(&shapes);
    let trims = trim_faults(&shapes, touched);
    let trims_ok = trims
        .iter()
        .all(|t| *t != (sharp.face, edge) && before.trims.contains(t));
    if !trims_ok {
        *cause = CuspCause::TrimFails { edge };
        return Ok(None);
    }
    let curve_open = touched.iter().any(|&e| curve_faults(&shapes, e))
        || shapes
            .undecided
            .iter()
            .any(|u| matches!(u, Undecided::CurveShape { .. }));
    if !before.curve && curve_open {
        *cause = CuspCause::StillFails { edge };
        return Ok(None);
    }
    let gaps = scx_check::edge_gaps(&tb, touched, cx).map_err(checked)?;
    *work = work.saturating_add(gaps.spent.work);
    *spent |= findings_spent(&gaps);
    if gaps.list.len() > before.gaps.0 || gaps.undecided.len() > before.gaps.1 {
        *cause = CuspCause::NotCertified { edge };
        return Ok(None);
    }
    Ok(Some((trial, tb)))
}

/// The split plan, the budget's and the stop's ends as the heal's errors; no cut for any
/// other failure of the check (the pin's analyses failing leave the curve as it is).
fn planned(plan: Result<Vec<f64>, PropertyError>) -> Result<Vec<f64>, RepairError> {
    match plan {
        Ok(p) => Ok(p),
        Err(PropertyError::Exhausted(_)) => Err(RepairError::Exhausted { item: 0, work: 0 }),
        Err(PropertyError::Stopped) => Err(RepairError::Cancelled),
        Err(_) => Ok(Vec::new()),
    }
}

/// The edge's NURBS curve over its interval (the interval its domain), the interval, and the
/// edge's tolerance (its accuracy's reach), for the refit.
fn refit_source(body: &Brep, e: EdgeId) -> Option<(NurbsCurve<3>, Extent1d, f64)> {
    let (c, ivl) = nurbs_of(body, e)?;
    let src = if c.domain() == ivl {
        (*c).clone()
    } else {
        c.trimmed(ivl).ok()?
    };
    let tol = crate::heal::reach(body.edge(e)?.accuracy(), body.resolution());
    Some((src, ivl, tol))
}

/// Every edge of `body` whose curve fails test 14 mended by the first certified exact edit
/// (see the [module](self)).
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] for a body finished under another resolution;
/// - the first edge's [`RepairCause::Cusps`] under [`OnItemFailure::Stop`], every one
///   under [`OnItemFailure::Collect`] ([`RepairError::Items`]); under
///   [`OnItemFailure::Skip`] none;
/// - [`RepairError::Exhausted`] when a check's budget runs out, [`RepairError::Cancelled`]
///   when `cx.stop` is set;
/// - [`RepairError::Defect`] when the draft of kept edits does not finish: a bug.
pub fn heal_cusps(
    body: &Brep,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Done<CuspCause>, RepairError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    let found = scx_check::shapes(body, &[], cx).map_err(checked)?;
    let work = found.spent.work;
    heal_found(body, &found, work, on_failure, cx)
}

/// [`heal_cusps`] on the findings `found` of the caller's own check of `body`: the items are
/// its [`Finding::CurveShape`] radius failures (test 14) and [`Finding::TrimShape`]
/// [`TrimFault::Sharp`] failures (test 13), as [`scx_check::check`] under
/// [`Scope::Full`](scx_check::Scope::Full) or [`scx_check::shapes`] lists them; every other
/// finding is ignored, and none of the body is checked again before the edits (the caller
/// paid for that reading) but the edges the pin's sampled minimiser failed, which the heal
/// reads once certified to place its cuts, that work in its report. A finding of another body gives no edit or a refused one.
///
/// # Errors
///
/// As [`heal_cusps`].
pub fn heal_cusps_found(
    body: &Brep,
    found: &Findings,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Done<CuspCause>, RepairError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    heal_found(body, found, 0, on_failure, cx)
}

/// Whether `f` is a finding [`heal_cusps_found`] mends: an edge curve failing the radius
/// test (test 14) or a trim turning sharply (test 13).
#[must_use]
pub fn mends(f: &Finding) -> bool {
    matches!(
        f,
        Finding::CurveShape {
            test: ShapeTest::Radius,
            ..
        } | Finding::TrimShape {
            fault: TrimFault::Sharp,
            ..
        }
    )
}

/// How many of `found`'s shape findings are on `edges`.
fn shape_count(found: &Findings, edges: &[EdgeId]) -> usize {
    found
        .list
        .iter()
        .filter(|f| match **f {
            Finding::CurveShape { edge, .. } | Finding::TrimShape { edge, .. } => {
                edges.contains(&edge)
            }
            _ => false,
        })
        .count()
}

/// A heal [`heal_cusps_kept`] keeps.
#[derive(Debug)]
#[non_exhaustive]
pub struct CuspsKept {
    /// The healed body, its changes and report.
    pub done: Done<CuspCause>,
    /// The shape failures the touched edges had before the heal.
    pub before: usize,
    /// The shape failures left on them after it (fewer than `before`).
    pub after: usize,
}

/// What [`heal_cusps_kept`] did: the heal kept, if it was, and the work spent either way.
#[derive(Debug)]
#[non_exhaustive]
pub struct CuspsHealed {
    /// The heal, where it is kept.
    pub kept: Option<CuspsKept>,
    /// The work of the heal and of the shape tests of the edges it touched, whether kept or
    /// not.
    pub work: u64,
    /// Whether a check the heal asked ran out of its share of the budget
    /// ([`findings_spent`]): a trial's, which refuses that edit (a later one may be kept), or
    /// the touched edges' recheck, which keeps nothing. The heal goes on as before; a caller
    /// whose operation must finish what it selected reads this as exhaustion (row `PF6211`,
    /// docs/01's budget: running out is `Exhausted`, never a skipped item).
    pub spent: bool,
}

/// Whether `found` holds an item whose reading ran out of its share of the budget (a curve's
/// shape test, [`scx_check::ShapeOpen::Exhausted`], or a gap, crossing or clearance,
/// [`scx_check::Why::Exhausted`]): undecided for want of budget, not for the geometry.
#[must_use]
pub fn findings_spent(found: &Findings) -> bool {
    use scx_check::{ShapeOpen, Why};
    found.undecided.iter().any(|u| match u {
        Undecided::CurveShape { open, .. } => *open == ShapeOpen::Exhausted,
        Undecided::EdgeOffFace { why, .. }
        | Undecided::PcurveOffEdge { why, .. }
        | Undecided::VertexOffEdge { why, .. }
        | Undecided::DegenerateEdge { why, .. }
        | Undecided::EdgesWithinCoincidence { why, .. }
        | Undecided::EdgeAlongChain { why, .. }
        | Undecided::VerticesWithinCoincidence { why, .. }
        | Undecided::TubeNotClear { why, .. }
        | Undecided::FacesCross { why, .. }
        | Undecided::ShellsTouch { why, .. }
        | Undecided::LoopsCross { why, .. }
        | Undecided::RadialOrder { why, .. } => *why == Why::Exhausted,
        _ => false,
    })
}

/// [`heal_cusps_found`] (failing items skipped) on the shape findings `found` of `body`,
/// kept only where it mends: the pin's `heal_curve_cusps` keep rule as ported for the
/// import (row PF2127, `scx_step`'s heal) and the round past an opening (row PF5686). The
/// heal runs only where `found` lists an item it mends ([`mends`]); its body is kept only
/// where the shape tests of the edges it touched (pieces, new and replaced) find fewer
/// failures than those edges had, none undecided. The pin asks its full check of both
/// bodies there (strictly fewer failures, no class more); an operation does not check its
/// own result (12-08), and every edit the heal keeps is already certified within the edge's
/// tolerance with no gap opened and no trim fault added (its `attempt`), so only the touched
/// edges are read again (pin-shape, PF2127). No accuracy grows (the pin's
/// `count_grown_tolerances`: the heal's edits keep them).
///
/// [`CuspsHealed::kept`] is `None`, the notes the heal made set aside, where nothing is
/// healed or kept. A kept heal's notes are settled on its body. [`CuspsHealed::work`] is the
/// work the heal and the reading of the touched edges spent, kept or not (row PF5686: a
/// skipped item or a rejected recheck spends work too); not the work of reading `found`.
///
/// # Errors
///
/// As [`heal_cusps_found`]; a stop or the budget in the shape tests of the touched edges.
pub fn heal_cusps_kept(
    body: &Brep,
    found: &Findings,
    cx: &mut Cx<'_>,
) -> Result<CuspsHealed, RepairError> {
    if !found.list.iter().any(mends) {
        return Ok(CuspsHealed {
            kept: None,
            work: 0,
            spent: false,
        });
    }
    if body.resolution() != cx.doc.resolution() {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    let mark = cx.scratch.owed_mark();
    let (mut done, spent) = heal_found_spent(body, found, 0, OnItemFailure::Skip, cx)?;
    let none = |work: u64, spent: bool, cx: &mut Cx<'_>| {
        drop(cx.scratch.take_owed(mark));
        Ok(CuspsHealed {
            kept: None,
            work,
            spent,
        })
    };
    if done.changes.is_empty() {
        return none(done.report.work, spent, cx);
    }
    // the heal's notes are its body's (row PF3476)
    done.settle(cx.scratch, mark);
    // the edges the heal touched, before (cut or replaced) and after (pieces, new, replaced)
    let ch = &done.changes.edges;
    let mut was: Vec<EdgeId> = ch.replaced.iter().map(|&(e, _)| e).collect();
    was.extend(ch.split.iter().map(|s| s.from));
    let mut now: Vec<EdgeId> = ch.replaced.iter().map(|&(e, _)| e).collect();
    now.extend(ch.created.iter().map(|&(e, _)| e));
    now.extend(ch.split.iter().flat_map(|s| s.pieces.iter().copied()));
    now.retain(|&e| done.body.edge(e).is_some());
    now.sort_unstable();
    now.dedup();
    if now.is_empty() {
        return none(done.report.work, spent, cx);
    }
    let after = scx_check::shapes(&done.body, &now, cx).map_err(checked)?;
    done.report.work = done.report.work.saturating_add(after.spent.work);
    let work = done.report.work;
    let (before, left) = (shape_count(found, &was), shape_count(&after, &now));
    let spent = spent || findings_spent(&after);
    if left >= before || !after.undecided.is_empty() {
        return none(work, spent, cx);
    }
    Ok(CuspsHealed {
        kept: Some(CuspsKept {
            done,
            before,
            after: left,
        }),
        work,
        spent,
    })
}

/// The heal of [`heal_cusps`] on `found`, `work` already spent reading it.
fn heal_found(
    body: &Brep,
    found: &Findings,
    work: u64,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Done<CuspCause>, RepairError> {
    heal_found_spent(body, found, work, on_failure, cx).map(|(done, _)| done)
}

/// [`heal_found`], and whether a check of a trial ran out of its share of the budget
/// ([`findings_spent`]): an edit refused, or a later one kept, for want of budget.
fn heal_found_spent(
    body: &Brep,
    found: &Findings,
    mut work: u64,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<(Done<CuspCause>, bool), RepairError> {
    let mut spent = false;
    let mark = cx.scratch.owed_mark();
    // the selection's certified reading counts once, whatever becomes of the items (row PF5700)
    let (items, selected, spent_share) = items(body, found, cx)?;
    spent |= spent_share;
    work = work.saturating_add(selected);
    let mut d = body.edit();
    let mut cur = body.clone();
    let mut mended = false;
    let mut failed: Vec<Skipped<CuspCause>> = Vec::new();
    for (item, cusp) in items.iter().enumerate() {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        if cusp.at.is_empty() {
            // the sampled minimiser's failure, which the certified reading places nowhere
            let cause = CuspCause::NotCertified { edge: cusp.edge };
            if on_failure == OnItemFailure::Stop {
                return Err(RepairError::Cause(RepairCause::Cusps(cause)));
            }
            failed.push(Skipped {
                item,
                round: 1,
                cause,
            });
            continue;
        }
        let gaps = scx_check::edge_gaps(&cur, &[cusp.edge], cx).map_err(checked)?;
        work = work.saturating_add(gaps.spent.work);
        spent |= findings_spent(&gaps);
        let before = Before {
            trims: trim_faults(found, &[cusp.edge]),
            gaps: (gaps.list.len(), gaps.undecided.len()),
        };
        let mut cause = CuspCause::NotCertified { edge: cusp.edge };
        let mut asked = 0usize;
        let mut kept = None;
        // The pin's ladder (RD78): each edit only after the ones before it are refused.
        for edit in [Edit::Trim, Edit::Reparametrize, Edit::Split] {
            let mut trial = d.clone();
            let touched = match edit {
                Edit::Trim => trim(&mut trial, &cur, cusp.edge),
                Edit::Reparametrize => reparametrize(&mut trial, &cur, cusp.edge),
                Edit::Split | Edit::Refit => {
                    let Some((c, ivl)) = nurbs_of(&cur, cusp.edge) else {
                        continue;
                    };
                    let mut budget = cx.budget();
                    let plan =
                        split_plan(&c, ivl, &cusp.at, cur.resolution(), &mut budget, cx.stop);
                    work = work.saturating_add(budget.used());
                    split(&mut trial, &cur, cusp.edge, &planned(plan)?)
                }
            };
            let Some(touched) = touched else {
                continue;
            };
            asked += 1;
            if let Some(k) = attempt(
                trial, &touched, cusp, edit, &before, cx, &mut work, &mut spent, &mut cause,
            )? {
                kept = Some(k);
                break;
            }
        }
        // Edit 4, the refit: its candidates in the pin's order, each after the last refused.
        if kept.is_none()
            && let Some((src, ivl, tol)) = refit_source(&cur, cusp.edge)
        {
            let stop = cx.stop;
            let mut budget = cx.budget();
            let mut accept = |cand: NurbsCurve<3>| -> Result<bool, RepairError> {
                let mut trial = d.clone();
                let cand = Curve::Nurbs(Arc::new(cand));
                let Some(g) = trial.edge_mut(cusp.edge) else {
                    return Ok(false);
                };
                g.shape = EdgeShape::Curve {
                    curve: cand.clone(),
                    interval: ivl,
                };
                asked += 1;
                // the pin's trim sync, decided by certified readings before the certify
                // perf: one certified lift reading per use for every candidate, and the
                // trim rebuild's traces and fits where a use is off (SD223)
                let (mut traces, mut gauge) = (cx.budget(), cx.budget());
                let ok = synced(
                    &mut trial,
                    &cur,
                    (cusp.edge, &cand, ivl, tol),
                    &before.trims,
                    cx.doc.resolution(),
                    &mut traces,
                    &mut gauge,
                    cx.stop,
                )?;
                work = work
                    .saturating_add(traces.used())
                    .saturating_add(gauge.used());
                if !ok {
                    cause = CuspCause::TrimFails { edge: cusp.edge };
                    return Ok(false);
                }
                let touched = [cusp.edge];
                let got = attempt(
                    trial,
                    &touched,
                    cusp,
                    Edit::Refit,
                    &before,
                    cx,
                    &mut work,
                    &mut spent,
                    &mut cause,
                )?;
                let ok = got.is_some();
                kept = got;
                Ok(ok)
            };
            // perf: each candidate within the shift bound pays the full certify on the touched
            // edges, up to 3 refits, the bridges and 3 least-squares fits (SD223)
            refit::refits(&src, tol, &cusp.at, &mut budget, stop, &mut accept)?;
            work = work.saturating_add(budget.used());
        }
        if let Some((trial, tb)) = kept {
            if asked > 1 {
                // an edit past the first one asked: the pin's fallback ran (RD78)
                cx.scratch
                    .owe(Owed::PinRetry, Some(Entity::Edge(cusp.edge)));
            }
            d = trial;
            cur = tb;
            mended = true;
            continue;
        }
        if on_failure == OnItemFailure::Stop {
            return Err(RepairError::Cause(RepairCause::Cusps(cause)));
        }
        failed.push(Skipped {
            item,
            round: 1,
            cause,
        });
    }
    // The 2D path (PF2083 slice 3): each use whose pcurve fails the trim radius test, read
    // on the body as the 3D path left it.
    // perf: where the 3D path mended an edge, the shape tests are read again over every edge
    // (SD223)
    let refound;
    let read = if mended {
        refound = scx_check::shapes(&cur, &[], cx).map_err(checked)?;
        work = work.saturating_add(refound.spent.work);
        spent |= findings_spent(&refound);
        &refound
    } else {
        found
    };
    for (k, sharp) in sharp_trims(read).iter().enumerate() {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let item = items.len() + k;
        let gaps = scx_check::edge_gaps(&cur, &[sharp.edge], cx).map_err(checked)?;
        work = work.saturating_add(gaps.spent.work);
        spent |= findings_spent(&gaps);
        let before = TrimBefore {
            trims: trim_faults(read, &[sharp.edge]),
            curve: curve_faults(read, sharp.edge),
            gaps: (gaps.list.len(), gaps.undecided.len()),
        };
        let mut cause = CuspCause::TrimFails { edge: sharp.edge };
        let mut asked = 0usize;
        let mut kept = None;
        // the pin's `try_reparameterize_edge_cusp` with the use, then the rebuild
        let mut trial = d.clone();
        if let Some(touched) = reparametrize(&mut trial, &cur, sharp.edge) {
            asked += 1;
            kept = attempt_trim(
                trial, &touched, sharp, &before, cx, &mut work, &mut spent, &mut cause,
            )?;
        }
        if kept.is_none() {
            for (sense, pc) in sharp_uses(&cur, sharp) {
                let Some(face) = cur.face(sharp.face) else {
                    break;
                };
                let Some((curve, interval)) = cur.edge(sharp.edge).and_then(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
                    EdgeShape::Collapsed => None,
                }) else {
                    break;
                };
                let tol = crate::heal::reach(
                    cur.edge(sharp.edge).and_then(scx_brep::Edge::accuracy),
                    cur.resolution(),
                );
                let surface = face.surface().clone();
                let src = trim2d::Source {
                    surface: &surface,
                    curve: &curve,
                    interval,
                    tol,
                };
                let stop = cx.stop;
                let mut budget = cx.budget();
                let mut accept = |cand: NurbsCurve<2>| -> Result<bool, RepairError> {
                    let mut trial = d.clone();
                    let pc = Curve2::Nurbs(Arc::new(cand));
                    trial.edit_face(sharp.face, |f| {
                        for l in &mut f.loops {
                            for u in &mut l.uses {
                                if u.edge == sharp.edge && u.sense == sense {
                                    u.geom = UseGeom::Pcurve {
                                        curve: pc.clone(),
                                        interval,
                                    };
                                }
                            }
                        }
                    });
                    asked += 1;
                    let got = attempt_trim(
                        trial,
                        &[sharp.edge],
                        sharp,
                        &before,
                        cx,
                        &mut work,
                        &mut spent,
                        &mut cause,
                    )?;
                    let ok = got.is_some();
                    kept = got;
                    Ok(ok)
                };
                // perf: each fit pays the full certify on the edge, up to 4 spans for each
                // of 2 traces and the fallback, after the traces' surface inversions
                let took =
                    trim2d::candidates(&src, &pc, &sharp.at, &mut budget, stop, &mut accept)?;
                work = work.saturating_add(budget.used());
                if took {
                    break;
                }
            }
        }
        if let Some((trial, tb)) = kept {
            if asked > 1 {
                // a candidate past the first one asked: the pin's fallback ran (RD78)
                cx.scratch
                    .owe(Owed::PinRetry, Some(Entity::Edge(sharp.edge)));
            }
            d = trial;
            cur = tb;
            mended = true;
            continue;
        }
        if on_failure == OnItemFailure::Stop {
            return Err(RepairError::Cause(RepairCause::Cusps(cause)));
        }
        failed.push(Skipped {
            item,
            round: 1,
            cause,
        });
    }
    if on_failure == OnItemFailure::Collect && !failed.is_empty() {
        return Err(RepairError::Items(
            failed
                .into_iter()
                .map(|s| Skipped {
                    item: s.item,
                    round: s.round,
                    cause: RepairCause::Cusps(s.cause),
                })
                .collect(),
        ));
    }
    if !mended {
        let report = Report::new(Vec::new(), failed, Vec::new(), work);
        return Ok((Done::new(body.clone(), Changes::default(), report), spent));
    }
    let (mut out, changes) = d
        .finish(cx.doc)
        .map_err(|u| RepairError::Defect(RepairDefect::Finish(Box::new(u.cause))))?;
    let warnings = settle(&mut out, cx.scratch, mark);
    let report = Report::new(warnings, failed, Vec::new(), work);
    Ok((Done::new(out, changes, report), spent))
}

#[cfg(test)]
mod tests;
