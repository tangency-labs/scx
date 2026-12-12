// Written for solidcorex. Apache-2.0.
//! The general surface-surface intersector (research 73, step 5): every pair the closed
//! forms answer [`Closed::General`](scx_surface::Closed) for.
//!
//! [`intersect`] takes a pair as [`analytic::intersect`](crate::analytic::intersect) does,
//! plus the caller's [`Budget`] and [`Stop`] as `scx_algo::global_solve::solve` takes them,
//! and answers [`Traced`] or a typed [`SsiError`]. It never answers an empty result in
//! place of a refusal: an empty [`Traced`] is a proof that the surfaces do not meet within
//! the extents.
//!
//! # The pipeline (73 §4.1), by builder row (73 §7, `SM` and the number)
//!
//! | stage | row | until it lands |
//! |---|---|---|
//! | Bézier pieces, `BoxTree::pairs`, pairs dropped only by proof ([`Candidates`]) | 4 | |
//! | loop-free pairs (normal cones, Sederberg-Meyers, the critical-point solve), boundary seeds, splitting to `Unresolved` ([`Survey`]) | 5 | |
//! | the field path when a side has an implicit form; critical cells, valleys, poles | 6a, 6b, 6c | 6a and 6b landed (6b: valleys of the survey refused by name before its solve, a contact of order 2 [`SsiError::Untraced`], above 2 `Singular`); 6c: the field path's touch cells (to `g`'s rounding), saddle node cells and pole cuts; nodes whose saddle cells within `g`'s rounding span more than the coincidence, and curves along the extent's rim, stay `Unresolved` |
//! | the march for NURBS against NURBS, [`SsiError::Stalled`] | 7 | |
//! | one knot vector, certification per span, [`SsiError::Uncertified`] | 8 | |
//!
//! # The answer
//!
//! A [`Traced`] holds [`Branch`]es (curves), [`Node`]s (points where branch ends meet)
//! and [`Touch`]es (isolated points). Topology is claimed up to the coincidence, as the
//! closed forms' depth rule claims it (04 R73, Q3): two branches passing within it are a
//! node, and a loop or a gap within it is a touch.
//!
//! Each branch is three B-splines on one parameter: its 3D curve and a pcurve on each
//! surface, with the [`Certificate`] that bounds them (73 §4.7, §4.8). The 3D curve is
//! stored on an edge as `Curve::Nurbs` with a `Basis::Certified` record (04 R73, Q1).
//!
//! # Termination and determinism (73 §4.9)
//!
//! - Every unit of work is charged to `budget`, one unit per pair of pieces and per
//!   marching step, and `stop` is polled per pair after the budget, as the global solver
//!   does. There is no fixed cap: running out is [`SsiError::Budget`], a set flag
//!   [`SsiError::Stopped`]. A call that finishes gives the same bits whatever the limit.
//! - Pairs, seeds, branches, nodes and touches are in a fixed order (by pair of piece
//!   indices, then boundary side, then parameter), with no hash-order iteration and only
//!   `fmath` functions. Each pair's answer depends only on the pair, so the output is
//!   bit-identical across runs and platforms.

mod algebraic;
pub mod axial;
mod closed_walk;
mod coincide;
mod compact;
mod field;
mod flat;
mod implicit;
mod interior;
mod lens;
mod local;
mod loops;
mod march;
mod net;
mod patch;
mod pieces;
mod plane;
mod region;
mod rim_curves;
mod rim_point;
mod rims;
mod ring_pair;
mod sampled;
mod shared;
mod solve;
mod tangent;
mod touch_end;
mod traced;
mod tube;
mod valley;
mod zeros;

pub use implicit::Implicit;
pub use loops::{Critical, CriticalKind, Loops, Plan, Seed, Side, Site, Survey};
pub use pieces::{Candidates, Piece, PiecePair};
pub use sampled::{SPAN_SAMPLES, Taken, refit, sampled_deviation};
pub use traced::{
    Away, Branch, Certificate, CurveBound, Definitions, End, Ends, Node, NodeKind, OnSurface, Rim,
    SharedRegion, Strip, Touch, Traced,
};
pub use zeros::{
    Interrupted, RimSide, Stall, StallWhy, ZeroChain, ZeroRim, ZeroTrace, trace_zeros,
    trace_zeros_on_rim,
};

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::{SingularKind, SsiError};
use touch_end::{TouchEnd, touch_end};
pub use touch_end::{ball_box, height_hessian, height_hessian_over, tangency};
pub use tube::{TouchingLoop, touching_loop};

/// Where `a` over `ae` meets `b` over `be`, by the general method (module docs). The
/// extents are in each surface's uv (research 63 D13); the tolerance is
/// `coincident(res, acc[0], acc[1])`, as [`analytic::intersect`](crate::analytic::intersect)'s.
///
/// It answers any pair, the closed-form ones included, but is meant for those the closed
/// forms answer `General` for: [`crate::intersect`] tries the closed forms first.
///
/// When a side has an implicit form (an analytic kind) the field path traces the pair
/// (row SM6a): branches of degree-1 curves, coincident pieces, or a refusal. Otherwise the
/// survey's seeds and nodes (row SM5) are marched (row SM7): branches of degree-1 curves
/// through them, the nodes their ends meet at, and the touches; a pair with no seed and no
/// node holds touches only. The march runs in one order of the operands (by their extents,
/// then their points), so either order gives the same bits.
///
/// `within` is the bound the caller needs of each branch's [`Certificate`]: the field path
/// places its vertices so the chords' sag is within half of it (half the coincidence when
/// `within` is larger). The certificate states what was proved, and the march's is what its
/// test proves (looser beside a node): the caller judges it.
///
/// # Errors
///
/// [`SsiError::Unresolved`], [`SsiError::Stalled`], [`SsiError::Singular`],
/// [`SsiError::Uncertified`] or [`SsiError::Untraced`] where the method cannot finish the
/// pair, each naming the place; [`SsiError::Procedural`] at once for a procedural operand
/// (in the caller's order); [`SsiError::Budget`] when `budget` runs out;
/// [`SsiError::Stopped`] when `stop` is set. A valley in a candidate pair
/// ([`Survey::valleys`]) refuses the pair before any plan: `Singular` at the least flat one,
/// else `Untraced` at the least one. A singular contact is `Singular` at the least such
/// point (by x, then y, then z), whatever the operands' order.
///
/// The pair is worked in its own frame (74 §85.2): moved exactly near the origin when it
/// sits far from it, and the answer moved back with the rounding of that move added to its
/// bounds, so a pair certifies alike wherever it is placed.
///
/// Never a sampled answer: [`intersect_sampled`] is the one that may give one.
pub fn intersect(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    moved(
        a, ae, b, be, acc, None, res, within, false, false, budget, stop,
    )
    .map(|(t, _)| t)
}

/// [`intersect`] for a caller that refuses every branch whose [`Certificate`] is past
/// `within`: a crossing branch whose claim is past it is returned as traced, its runs of
/// short spans not refitted (`compact`). A refit only adds its move to that claim, so the
/// branch is past `within` either way; the same branches and certificates as [`intersect`]
/// otherwise. A blend's rib cut takes no such branch and marches the rib instead (row SD293:
/// the refit's whole-branch re-proof of a loose branch was most of the cut's cost).
///
/// # Errors
///
/// As [`intersect`].
pub fn intersect_within(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    moved(
        a, ae, b, be, acc, None, res, within, false, true, budget, stop,
    )
    .map(|(t, _)| t)
}

/// Whether [`intersect`] answers the pair `a`, `b` in closed form wherever its general
/// method does not: a ring torus and a cylinder on parallel axes off the torus's axis, or on
/// square axes of the tube's radius (the `tube` module, research 80 `BL15s`, PF1723), or two
/// ring tori of one size on parallel axes with level centres (the `ring_pair` module, PF2205). The
/// form holds the whole curves, so such a pair is answered over any extents, a crease's
/// coincident strip included; asked at the tolerances [`intersect`] reads (`res`, `within`).
/// Decided from the surfaces alone.
#[must_use]
pub fn in_closed_form(a: &Surface, b: &Surface, res: Resolution, within: Length) -> bool {
    let bar = within.mm().min(res.approx().mm());
    tube::tangent(a, b, res.approx().mm(), bar).is_some() || ring_pair::tangent(a, b)
}

/// [`intersect`], and where that refuses two NURBS patches, the pin's boundary-curve step (row
/// PF693): the sides that lie along the other patch, the points where a side only touches it,
/// and the survey's method away from both.
///
/// A pair [`intersect`] answers is answered alike, with `None`. With `Some` the answer is
/// sampled, and what is missing to prove it is the [`Owed`]'s:
///
/// - an empty field of [`Traced`] is no proof that there is nothing of that kind;
/// - whether the surfaces cross or touch along a curve ([`Branch::contact`]) is read at one
///   point of it;
/// - the [`Certificate`] of a side that lies along the other patch bounds its distance from
///   the surfaces, [`CurveBound::ToIntersection`] too, not from their intersection.
///
/// The caller must record the [`Owed`] with whatever it builds on the answer, an empty one
/// included; one with no place to record it calls [`intersect`].
///
/// # Errors
///
/// As [`intersect`], whose refusal it keeps where the step gives no answer.
pub fn intersect_sampled(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, Option<Owed>), SsiError> {
    moved(
        a, ae, b, be, acc, None, res, within, true, false, budget, stop,
    )
}

/// [`intersect`], or [`intersect_sampled`] when `sampled`, for sides read through nets that
/// stand for other surfaces (a procedural face's net, row PF2656): `gaps` holds each side's
/// bound on its distance from the surface it stands for at the same uv, over its extent
/// (0 for a side that is its surface). The answer is the same as without them; each branch
/// the march proves span by span with the Krawczyk test also states
/// [`Certificate::definitions`], its distance from a crossing of the surfaces stood for.
/// A gap that is no bound (an estimate) must not be given: such a side's caller calls
/// [`intersect`] or [`intersect_sampled`].
///
/// # Errors
///
/// As [`intersect`] (or [`intersect_sampled`]).
pub fn intersect_read(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: [Length; 2],
    res: Resolution,
    within: Length,
    sampled: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, Option<Owed>), SsiError> {
    let gaps = gaps.map(Length::mm);
    let gaps = gaps.iter().any(|g| *g != 0.0).then_some(gaps);
    moved(
        a, ae, b, be, acc, gaps, res, within, sampled, false, budget, stop,
    )
}

/// [`intersect`], or [`intersect_sampled`] when `sampled`, in the pair's own frame.
fn moved(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: Option<[f64; 2]>,
    res: Resolution,
    within: Length,
    sampled: bool,
    refuses_loose: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, Option<Owed>), SsiError> {
    let (ae, be) = (
        &pieces::onto_knots(a, ae, acc[0]),
        &pieces::onto_knots(b, be, acc[1]),
    );
    let local =
        local::Local::of(a, ae, b, be).and_then(|l| Some((l, l.surface(a)?, l.surface(b)?)));
    let mut here = |a: &Surface, b: &Surface| {
        // A rim stretch with a touch on it is answered by the along reading, decided before
        // the survey from the sides alone (row PF3007, `rim_curves::rim_stretch`): never
        // traced as crossing curves through the touch's near-node. Where the along reading
        // gives no answer the pair is refused there, not marched. What it read of a pair that
        // holds none is kept for the along reading below.
        // perf: a pair whose sides may touch (`rims::sides_touch`, certified boxes and normal
        // cones) pays the search of those sides before the survey, rim stretch or not; every
        // sampled pair pays the closed forms' images and that test (PF3007's declared cost).
        let mut kept = None;
        if sampled {
            match rim_curves::rim_stretch([a, b], [ae, be], acc, res, budget, stop)? {
                Ok(Ok((t, owed))) => return Ok((t, Some(owed))),
                Ok(Err(at)) => {
                    return Err(SsiError::Unresolved {
                        at,
                        size: res.zone(),
                    });
                }
                Err(sides) => kept = Some(sides),
            }
        }
        match intersect_here(a, ae, b, be, acc, gaps, res, within, budget, stop) {
            Ok(t) => Ok((t, None)),
            Err(e @ (SsiError::Budget(_) | SsiError::Stopped)) => Err(e),
            Err(e) if sampled => {
                // The pin's order: two NURBS patches traced against an implicit form fitted to
                // one of them (`intersect_bodies` with its forms), then the curves along the
                // sides with the marcher's, then its tangent curve pass where the march refused
                // at a valley, a stall or an undecided pair.
                let tangent = matches!(
                    e,
                    SsiError::Untraced { .. }
                        | SsiError::Singular { .. }
                        | SsiError::Unresolved { .. }
                        | SsiError::Stalled { .. }
                );
                // A fitted form is sampled (a side proved planar is the field side up front, row
                // PF2114, and never comes here).
                if let Some(t) =
                    algebraic::trace([a, b], [ae, be], acc, res, within, tangent, budget, stop)?
                {
                    return Ok((t, Some(Owed::FittedForm)));
                }
                if let Some((t, owed)) =
                    rim_curves::trace([a, b], [ae, be], acc, res, kept, budget, stop)?
                {
                    return Ok((t, Some(owed)));
                }
                if tangent
                    && let Some((t, owed)) =
                        tangent::trace([a, b], [ae, be], acc, res, budget, stop)?
                {
                    return Ok((t, Some(owed)));
                }
                Err(e)
            }
            Err(e) => Err(e),
        }
    };
    // Each branch's runs of short spans collapsed where it is finished, before any consumer
    // writes it (PF2150, `compact`).
    let bar = within.mm().min(res.approx().mm());
    let need = refuses_loose.then_some(within.mm());
    if let Some((l, la, lb)) = local {
        let (t, owed) = here(&la, &lb).map_err(|e| l.error(e))?;
        Ok((
            l.traced(compact::compacted(t, [&la, &lb], bar, need, budget, stop))?,
            owed,
        ))
    } else {
        let (t, owed) = here(a, b)?;
        Ok((compact::compacted(t, [a, b], bar, need, budget, stop), owed))
    }
}

/// [`intersect`] in the frame the surfaces are given in.
fn intersect_here(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: Option<[f64; 2]>,
    res: Resolution,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    // No patch enclosure reads a procedural surface's net yet (75 §13.27): refuse before any
    // work rather than subdivide to the budget.
    if let Some(operand) = [a, b]
        .iter()
        .position(|s| matches!(s, Surface::Procedural(_)))
    {
        return Err(SsiError::Procedural { operand });
    }
    // A ring torus and a cylinder on parallel (or square, PF1723) axes: the closed form, split at its tangent
    // nodes (80 BL15s as built). Where the curves meet no tangency the general method
    // answers first, with far fewer vertices, and the closed form only where it refuses
    // (80 BL15s-perf as built).
    let bar = within.mm().min(res.approx().mm());
    // Two ring tori of one size on parallel axes, centres level (PF2205): the closed form,
    // its four tangent nodes refuse the general method.
    if ring_pair::tangent(a, b)
        && let Some(t) = ring_pair::closed(a, ae, b, be, bar)?
    {
        return Ok(t);
    }
    let closed = || tube::closed(a, ae, b, be, res.approx().mm(), bar);
    match tube::tangent(a, b, res.approx().mm(), bar) {
        Some(true) => match closed()? {
            Some(t) => Ok(t),
            None => traced_here(a, ae, b, be, acc, gaps, res, within, budget, stop),
        },
        Some(false) => match traced_here(a, ae, b, be, acc, gaps, res, within, budget, stop) {
            Err(e) if !matches!(e, SsiError::Stopped) => closed()?.ok_or(e),
            other => other,
        },
        None => traced_here(a, ae, b, be, acc, gaps, res, within, budget, stop),
    }
}

/// [`intersect_here`] by the general method: the field path, shared rims, or the survey's
/// plans traced, which also run where the field path cannot resolve a square.
fn traced_here(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: Option<[f64; 2]>,
    res: Resolution,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    // NURBS against NURBS is traced in one order of the operands, by the march or by the
    // field path over a planar side (once row PF2114 routes one there; until then such a
    // pair has no field side), and turned back, so that either order gives
    // the same bits mirrored. The field path's choice of side does not depend on the order,
    // but its run's direction does (`n_a x n_b`), and the march's thinning of the run starts
    // at its first vertex. With an analytic side, the field path takes the operands as given.
    let nurbs = matches!((a, b), (Surface::Nurbs(_), Surface::Nurbs(_)));
    let swap =
        (nurbs || field::field_side([a, b], [ae, be], 0.0).is_none()) && key(b, be) < key(a, ae);
    let [acc_a, acc_b] = acc;
    let (a, ae, b, be, acc) = if swap {
        (b, be, a, ae, [acc_b, acc_a])
    } else {
        (a, ae, b, be, acc)
    };
    let gaps = gaps.map(|[ga, gb]| if swap { [gb, ga] } else { [ga, gb] });
    // Two NURBS patches on opposite sides of the plane of a rim each has in it meet only along
    // those rims, when the proof of the pin's boundary plane test closes (row PF693): the
    // route is taken from the nets, before the survey, as the pin asks it first.
    let tol = coincident(res, acc[0], acc[1]).mm();
    if let Some(t) = plane::boundary_plane([a, b], [ae, be], tol, swap, budget, stop)? {
        return Ok(t);
    }
    let survey = Survey::new(a, ae, b, be, acc, res, budget, stop)?;
    let found = survey.candidates();
    match field::trace(
        found,
        [a, b],
        [ae, be],
        found.floor(),
        within.mm(),
        budget,
        stop,
    ) {
        // A pcurve of a branch over a NURBS patch is a B-spline, which turns.
        Ok(Some(t)) if swap => {
            return t.turned().ok_or_else(|| SsiError::Uncertified {
                at: a.point(ae.mid()),
            });
        }
        Ok(Some(t)) => return Ok(t),
        Ok(None) => {}
        // Where the field path cannot resolve a square, the pin's method, its march from
        // the survey's seeds, may still trace the pair: march it, in the one order of the
        // operands the march takes, and keep the field path's refusal where the march
        // refuses too (row PT13). As the pin skips a pair whose normals lie within 5 degrees
        // at its seed, a square where the surfaces touch (a tangent node or touch, which the
        // field path refuses where it lies) keeps its refusal unmarched. The march spends
        // the caller's budget; its own bounds are the pin's trace limits (`march`).
        //
        // Where the surfaces touch at the square (normals within the 5 degrees), the march
        // still runs from the survey's transverse seeds, as the pin's per-seed skip does,
        // once the point is proved a common tangency whose relative curvature is certified
        // indefinite: a crossing node, which the branches arriving from both sides join
        // (`touch_end`, row PF1102). Every other node the survey cannot resolve is
        // classified the same way before the march (`settled`). A definite or undecided
        // contact, or none, keeps the refusal.
        Err(e @ SsiError::Unresolved { at, size }) => {
            let ends: Vec<TouchEnd> = if crosses_at(a, ae, b, be, at, budget, stop) {
                Vec::new()
            } else {
                let res = found.floor();
                match touch_end([a, b], [ae, be], at, size.mm(), res, budget, stop)? {
                    Some((t, touch_end::Contact::Crossing)) => vec![t],
                    // A NURBS pair the march traced whole before its planar side had a form
                    // (row PF2114) is marched as it was, touch and all: the march reads a
                    // touch it meets (row PF1072), as the pin's survey of such a pair does.
                    _ if nurbs => Vec::new(),
                    _ => return Err(e),
                }
            };
            // Operands the field path took swapped into the march's order (`swap`) are marched
            // so and turned back.
            let marched = if key(b, be) < key(a, ae) {
                let [acc_a, acc_b] = acc;
                let back: Vec<TouchEnd> = ends.iter().map(|t| t.swapped()).collect();
                Survey::new(b, be, a, ae, [acc_b, acc_a], res, budget, stop).and_then(|s| {
                    let gaps = gaps.map(|[ga, gb]| [gb, ga]);
                    marched(
                        b,
                        be,
                        a,
                        ae,
                        &s,
                        true,
                        &back,
                        Some(within),
                        gaps,
                        budget,
                        stop,
                    )
                })
            } else {
                marched(
                    a,
                    ae,
                    b,
                    be,
                    &survey,
                    swap,
                    &ends,
                    Some(within),
                    gaps,
                    budget,
                    stop,
                )
            };
            return kept(!ends.is_empty(), marched, e);
        }
        Err(e) => return Err(e),
    }
    marched(
        a,
        ae,
        b,
        be,
        &survey,
        swap,
        &[],
        Some(within),
        gaps,
        budget,
        stop,
    )
}

/// The answer of the march run where the field path refused with `e`: a cut (stop or
/// budget) passes through, any other march refusal keeps `e`. Where the march ran from
/// proved crossing nodes (`crossing`), the nodes have branches through them: a march that
/// finds none has lost them, and keeps `e` too, never an empty answer.
fn kept(
    crossing: bool,
    marched: Result<Traced, SsiError>,
    e: SsiError,
) -> Result<Traced, SsiError> {
    match marched {
        Err(cut @ (SsiError::Stopped | SsiError::Budget(_))) => Err(cut),
        Err(_) => Err(e),
        Ok(t) if crossing && t.branches.is_empty() => Err(e),
        ok => ok,
    }
}

/// The pin's seed test for its march: whether the surfaces' normals at their feet of `at`
/// lie more than 5 degrees apart. A foot that cannot be found, or a point with no normal,
/// does not cross.
fn crosses_at(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    let mut normal = |s: &Surface, e: &Extent2d| {
        let uv = s
            .invert(at, None, Some(e), budget, stop)
            .ok()?
            .into_foot()
            .at;
        s.normal(uv, [Approach::Above; 2])
    };
    match (normal(a, ae), normal(b, be)) {
        (Some(na), Some(nb)) => !na.is_parallel_to(*nb, 5.0f64.to_radians()),
        _ => false,
    }
}

/// The survey's plans traced: the pair's answer where no side has an implicit form, and where
/// the field path refuses a square it cannot resolve.
fn marched(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    survey: &Survey,
    swap: bool,
    touch: &[TouchEnd],
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    let tol = survey.candidates().tolerance();
    // Two patches on one basis whose rims are shared meet along the rims alone, when the
    // proof of 73 §36 closes; the survey would refuse at their corners.
    if let Some(t) = shared::shared_rims([a, b], [ae, be], tol, swap, budget, stop)? {
        return Ok(t);
    }
    surveyed(a, ae, b, be, survey, swap, touch, aim, gaps, budget, stop)
}

/// The survey's pairs settled, and the curves through its seeds and nodes marched.
fn surveyed(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    survey: &Survey,
    swap: bool,
    touch: &[TouchEnd],
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    settled(
        [a, b],
        [ae, be],
        survey,
        swap,
        false,
        touch,
        aim,
        gaps,
        budget,
        stop,
    )
    .map(|(t, _)| t)
}

/// [`surveyed`]; with `search`, the pairs the survey leaves undecided are searched from their
/// middles instead of refusing it ([`interior`], row PF1053 step 2), each point that
/// converges a seed of the march. The flag says whether any pair was so searched: the answer
/// then rests on the search.
fn settled(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    survey: &Survey,
    swap: bool,
    search: bool,
    touch: &[TouchEnd],
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, bool), SsiError> {
    let found = survey.candidates();
    let tol = found.tolerance();
    // A valley refuses the whole intersection: its least point, a contact of order above 2
    // (singular) before one of order 2 (a curve to trace).
    let valleys = survey.valleys(budget, stop)?;
    let flat = valleys
        .iter()
        .filter(|c| c.kind == CriticalKind::Valley { flat: true })
        .map(|c| c.point)
        .reduce(|p, q| if less(q, p) { q } else { p });
    if let Some(at) = flat {
        return Err(SsiError::Singular {
            at,
            kind: SingularKind::DegenerateForm,
        });
    }
    if let Some(at) = valleys
        .iter()
        .map(|c| c.point)
        .reduce(|p, q| if less(q, p) { q } else { p })
    {
        return Err(SsiError::Untraced { at });
    }
    let mut touches = Vec::new();
    let mut lenses = Vec::new();
    let mut seeds: Vec<Seed> = Vec::new();
    let mut nodes: Vec<&Critical> = Vec::new();
    // The refusal names the least point (x, then y, then z), so it does not depend on the
    // order of the operands.
    let mut singular: Option<(Point3, SingularKind)> = None;
    let mut untraced: Option<Point3> = None;
    // Every node the survey cannot resolve is classified here, before the march: a proved
    // crossing joins the touch ends, anything else keeps the survey's refusal (row PF1102;
    // on every route since PF1256: where neither side has an implicit form, a piece edge
    // through a tangent crossing, a double root its seed solve cannot isolate, refused the
    // NURBS pair outright, where the pin reports the crossing and traces the branches
    // through it).
    let mut ends: Vec<TouchEnd> = touch.to_vec();
    let (plans, aside) = if search {
        survey.plans_beside(budget, stop)?
    } else {
        let res = found.floor();
        // The judge answers only yes or no; the budget or the stop running out in it ends
        // the survey with that error (the answer never depends on the budget).
        let mut ended: Option<SsiError> = None;
        let planned = {
            let mut node = |at: Point3, size: f64, budget: &mut Budget| {
                // A refusal beside a proved corner end, where the nets are proved within the
                // resolution of each other (row PF2542).
                if ends
                    .iter()
                    .any(|o| touch_end::covered([a, b], o, at, size, res))
                {
                    return true;
                }
                match touch_end([a, b], [ae, be], at, size, res, budget, stop) {
                    Ok(Some((t, touch_end::Contact::Crossing))) => {
                        if !ends
                            .iter()
                            .any(|o| (o.point - t.point).length() <= o.err.max(t.err))
                        {
                            ends.push(t);
                        }
                        true
                    }
                    // A refusal beside a corner end the survey has not met yet: that corner,
                    // found from the knots, proved and kept as the node is when the survey
                    // meets it, so the verdict does not depend on which of the two the survey
                    // meets first (row PF2567).
                    Ok(_) => match touch_end::covering_corner([a, b], [ae, be], at, size, res) {
                        Some(t) => {
                            if !ends
                                .iter()
                                .any(|o| (o.point - t.point).length() <= o.err.max(t.err))
                            {
                                ends.push(t);
                            }
                            true
                        }
                        None => false,
                    },
                    Err(e) => {
                        ended.get_or_insert(e);
                        false
                    }
                }
            };
            survey.plans_with(&mut node, budget, stop)
        };
        if let Some(e) = ended {
            return Err(e);
        }
        (planned?, Vec::new())
    };
    let touch = ends.as_slice();
    let mut add = |s: &Seed| {
        if !seeds.iter().any(|o| o.same_as(s, tol)) {
            seeds.push(*s);
        }
    };
    for plan in &plans {
        if let Loops::Critical { points, .. } = &plan.loops {
            for c in points {
                match c.kind {
                    CriticalKind::Singular(kind) => {
                        if singular.is_none_or(|(p, _)| less(c.point, p)) {
                            singular = Some((c.point, kind));
                        }
                    }
                    CriticalKind::Touch => {
                        lenses.push(c.lens());
                        touches.push(Touch {
                            point: c.point,
                            uv: if swap { [c.uv[1], c.uv[0]] } else { c.uv },
                        });
                    }
                    CriticalKind::Node => nodes.push(c),
                    // A contact of order above 2: an isolated touch and a curve of them are
                    // not told apart.
                    CriticalKind::Valley { flat: true } => {
                        let kind = SingularKind::DegenerateForm;
                        if singular.is_none_or(|(p, _)| less(c.point, p)) {
                            singular = Some((c.point, kind));
                        }
                    }
                    CriticalKind::Valley { flat: false } => least(&mut untraced, c.point),
                    _ => {}
                }
                c.ray.iter().for_each(&mut add);
            }
        }
        plan.seeds.iter().for_each(&mut add);
    }
    let searched = !aside.is_empty();
    if let Some((at, kind)) = singular {
        return Err(SsiError::Singular { at, kind });
    }
    if let Some(at) = untraced {
        return Err(SsiError::Untraced { at });
    }
    if seeds.is_empty() && nodes.is_empty() && aside.is_empty() && touch.is_empty() {
        return Ok((
            Traced {
                touches,
                ..Traced::default()
            },
            searched,
        ));
    }
    let marched = |seeds: &[Seed], budget: &mut Budget| {
        if seeds.is_empty() && nodes.is_empty() {
            return Ok(march::Marched {
                branches: Vec::new(),
                nodes: Vec::new(),
                grazed: Vec::new(),
                owed: None,
            });
        }
        let floor = found.floor();
        march::march(
            [a, b],
            [ae, be],
            seeds,
            &nodes,
            &[],
            touch,
            tol,
            floor,
            aim,
            gaps,
            swap,
            budget,
            stop,
        )
    };
    let mut m = marched(&seeds, budget)?;
    // The pin's order (`find_interior_curves_from_node_pairs`, after the boundary traces):
    // each pair set aside, unless a curve found so far passes its boxes, is searched from its
    // middles; a point that converges off every curve found seeds the march again.
    for pair in &aside {
        budget.charge(1)?;
        stop.check()?;
        if interior::passed(pair, &m.branches, tol, budget, stop)? {
            continue;
        }
        let Some((point, uv)) = interior::start([a, b], [ae, be], pair, tol) else {
            continue;
        };
        match rim_curves::on_branch(point, &m.branches, tol, budget, stop) {
            Ok(false) => {}
            // Not shown apart from a curve found: the pin's point on a curve already found.
            Ok(true) | Err(rims::Cut::Undecided) => continue,
            Err(rims::Cut::End(e)) => return Err(e),
        }
        seeds.push(Seed::found(point, uv, Site::Interior));
        m = marched(&seeds, budget)?;
    }
    // A proved crossing node has branches through it, which the march reaches from the
    // seeds of the other pairs (row PF1102). One it reached by none has lost them: every
    // pair around it was taken whole for the node, seeds on their edges too (PF72, #24307:
    // a thickened twisted strip's end faces turned 60 degrees, whose four branches lie in
    // the four pairs about the node). The survey's refusal there stands, as [`kept`]
    // keeps it for a given node, never an answer without the branches.
    // perf: SD48, where this fires the pair is surveyed again on the sampled route, and the
    // survey's interval enclosures of nearly tangent faces cost up to 2.8x the pin's op.
    if let Some(t) = touch.iter().find(|t| !m.reaches(t)) {
        return Err(SsiError::Unresolved {
            at: t.point,
            size: Length::from_mm(t.err),
        });
    }
    // A thin lens's touch inside a traced loop: the loop left the pair whose proof bounds
    // the lens's depth, so it is answered as traced (module docs of `loops`).
    let mut touches: Vec<Touch> = touches
        .into_iter()
        .zip(lenses)
        .filter(|(t, lens)| !lens || !m.branches.iter().any(|b| surrounds(b, t.uv[0])))
        .map(|(t, _)| t)
        .collect();
    // A curve that only grazes a corner of the extents meets them at its seed alone (row
    // PF1073): that point is the intersection there, as the pin's boundary plane test answers
    // it, not nothing.
    for g in m.grazed {
        if !touches.iter().any(|t| (t.point - g.point).length() <= tol) {
            touches.push(g);
        }
    }
    Ok((
        Traced {
            branches: m.branches,
            nodes: m.nodes,
            touches,
            coincident: Vec::new(),
            owed: m.owed,
            strips: Vec::new(),
        },
        searched,
    ))
}

/// Whether closed branch `b`'s pcurve on the first surface (a polyline: the march's are of
/// degree 1) winds around `uv`, by the crossings of a ray along `u`.
fn surrounds(b: &Branch, uv: Point2) -> bool {
    let (Ends::Closed, Curve2::Nurbs(c)) = (b.ends, &b.pcurves[0]) else {
        return false;
    };
    let pts = c.points();
    let mut inside = false;
    for (p, q) in pts.iter().zip(pts.iter().cycle().skip(1)) {
        let ([px, py], [qx, qy]) = (*p, *q);
        if (py > uv.y) != (qy > uv.y) && uv.x < px + (uv.y - py) / (qy - py) * (qx - px) {
            inside = !inside;
        }
    }
    inside
}

/// The order key of an operand: its extent's bits, then its points' at a 3 x 3 grid.
fn key(s: &Surface, e: &Extent2d) -> Vec<u64> {
    let mut k = vec![
        e.x_min().to_bits(),
        e.x_max().to_bits(),
        e.y_min().to_bits(),
        e.y_max().to_bits(),
    ];
    for i in 0..3 {
        for j in 0..3 {
            let (fu, fv) = (f64::from(i) / 2.0, f64::from(j) / 2.0);
            let uv = Point2::new(
                e.x_min() + (e.x_max() - e.x_min()) * fu,
                e.y_min() + (e.y_max() - e.y_min()) * fv,
            );
            k.extend(s.point(uv).to_array().map(f64::to_bits));
        }
    }
    k
}

/// Keeps in `slot` the least point (x, then y, then z) of those offered.
fn least(slot: &mut Option<Point3>, p: Point3) {
    if slot.is_none_or(|q| less(p, q)) {
        *slot = Some(p);
    }
}

/// Whether `a` is before `b`, by x, then y, then z.
fn less(a: Point3, b: Point3) -> bool {
    a.x.total_cmp(&b.x)
        .then(a.y.total_cmp(&b.y))
        .then(a.z.total_cmp(&b.z))
        .is_lt()
}

#[cfg(test)]
mod tests;
