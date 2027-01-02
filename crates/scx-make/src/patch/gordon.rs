// Written for solidcorex. Apache-2.0.
//! The Gordon surface of a network of curves (research 75 `MK11b`; the pin's `nurbs::gordon`).
//!
//! **The network.** Two families of curves, the u-curves `C_k` and the v-curves `D_l`, each
//! given in order across the other, every u-curve crossing every v-curve exactly once within
//! the zone; the outer curves of each family cross the other family's curves at their ends,
//! so the patch is bounded by `C_0`, `C_(m-1)`, `D_0` and `D_(n-1)`. Each curve takes its exact
//! NURBS form, as a patch side does, and may run either way: it is turned so its crossings
//! rise.
//!
//! **Its side** (the pin's `build`). The surface's normal is `u x v`, with `v` the way the
//! first v-curve given is drawn and `u` the way the u-curve it starts on is drawn. So the
//! u-curves are placed in the order that v-curve meets them, and the v-curves in the order
//! that u-curve does ([`placed`]); the other curves' directions, and the order they are listed
//! in, change nothing. A curve collapsed to a point has no direction: the next one stands for
//! it. With one curve in a direction, the other direction counts as `u` (the pin exchanges the
//! families there), whichever list it was given in. The surface's `u` and `v` therefore follow
//! the drawing, not the lists.
//!
//! **By length** (issue #2841). Each curve runs by its length ([`pace`]): its crossings are at
//! their shares of it, and a curve written otherwise is refitted before anything is blended. A
//! family that makes the same surface as it is written is kept exactly as given.
//!
//! **The crossings** are found here by subdividing both curves' parameters under interval
//! enclosures of their points (`point_over` on [`Ivl`]): a pair of pieces whose boxes are
//! further apart than the zone holds no crossing and is dropped. A pair over which the
//! squared distance is proved strictly convex (its Hessian's enclosure, from `jet_over`,
//! positive definite) is kept whole: it has one closest pair, found by Gauss-Newton from
//! anywhere in it. The rest are halved until both boxes are within the zone, and those small
//! pieces are grouped into runs that touch on both curves, each run's closest pair found from
//! its closest piece. A closest pair further apart than the zone is a near miss; closest pairs
//! of one run joined by points all proved within the zone are one crossing. Every pair of
//! pieces is one unit of the budget.
//!
//! **Exact where the crossings allow.** The common parameters are the means of the curves'
//! own crossing parameters, as shares of their lengths, the ends exactly 0 and 1. Where every curve is within
//! the zone of its crossings at the common parameters, and the homogeneous weights at the
//! crossings agree up to one constant per curve (`a_k w_C = b_l w_D`, which leaves each curve
//! the same), the surface is `S = L1 + L2 - T` in homogeneous coordinates: `L1` the u-curves
//! skinned across `v` through the common `v` parameters, `L2` the v-curves skinned across `u`,
//! and `T` the tensor interpolant of the crossings, of the same cross degrees
//! (`min(3, count - 1)`) and averaged knots as the skins, so `L2 - T` vanishes on every
//! u-curve and `L1 - T` on every v-curve. A network of lines is the bilinear patch, quadrics
//! and arcs come back exactly.
//!
//! **Refitted otherwise.** Each curve is reparameterised by the monotone cubic (Fritsch and
//! Butland) from the common parameters to its own crossing parameters, sampled at `8` points
//! a span, the crossings at the common parameters exactly (each the middle of the two curves'
//! crossing points), and interpolated at its own degree as a polynomial curve; the points
//! double until every given curve is proved within the zone, each family's apart: only the
//! family with a curve not yet within the zone is refined again, while it has at most the
//! pin's `MAX_SPANS` (512) points (the pin's `fit_direction` limit of spans a direction: #24604,
//! PF5278: a canopy network of 3D sketch splines, which the pin fits at 1e-5 in 70 by 168
//! spans and scx at 128 points a span). Between the
//! crossings each sample is moved by the shift that takes the curve onto them (the pin's
//! `Placement::shift`: each crossing point less the curve's own point there, linear in the
//! common parameter), so a curve within the zone of its crossings but not through them runs
//! onto them smoothly, and its derivative carries the shift's slope (#24168: between two held
//! curves at strength 3 that shift is what keeps a crossing curve moving).
//!
//! **One curve across** (the pin's `network_params` with one crossing). A family of one curve
//! `V` across two or more sections `C_k`: each section is crossed once, so it runs whole, turned
//! to run as the one before, and `V` runs from its first crossing to its last. The sections'
//! common parameter is the mean `u0` of their crossings; a family crossed at the end of some
//! sections and partway along others ([`PatchRefusal::CrossEndAndPartway`]), or at the start of
//! one and the end of another ([`PatchRefusal::CrossOppositeEnds`], #24164), cannot be lined up
//! through it and is refused. The surface is `S = L1 + V - T`: `L1` the sections skinned across
//! `v` at `V`'s own crossing parameters, `V` and `T` (the skin's iso-curve at `u0`) constant along
//! `u`, each section scaled so its weight at `u0` is `V`'s at its crossing, so `V - T` vanishes
//! on every section and `S(u0, v) = V(v)`. Where the sections are crossed at different places
//! they are refitted through their ends and crossing (each placed at `u0`) as on the refit path.
//! Held against faces it is not built ([`PatchRefusal::Curves`]).
//!
//! **Held** ([`gordon_across`], row `PT37d`). The first and last curve of each family may be
//! held G1 or G2 against the face beside it (the pin's `network_surface` with an
//! `EndCondition`, through the cross curves: `across`). On the exact path `L1` skins the
//! u-curves with the held derivatives across `v`, `L2` the v-curves with theirs across `u`, and
//! `T` interpolates the rows of crossings across `u` (with the v-fields' values there held at
//! its ends) and skins them across `v` with the u-fields' values at the crossings held. The
//! refit path holds them the same way. The face is [`Basis::Sampled`] owing
//! [`Owed::BoundaryContinuity`].
//!
//! **Held both ways** (#23840, G1 only: [`PatchUnsupported::CurvatureBothWays`] otherwise).
//! Where held curves of both families meet, the faces must share a tangent plane
//! ([`PatchRefusal::CreasedCorner`]) and the surface has one twist, the mean of the two fields'
//! derivatives there. The skins then hold each field's coarse part (its values at the
//! crossings, the twists at its ends, interpolated by the operator across), and each field's
//! residual is added back with Gregory's weight, fitted as one cubic tensor spline
//! (`weighted`).
//!
//! **Certified.** Every given curve is bounded against the surface by
//! [`span_bound`](scx_surface::certificate::span_bound) (one shared
//! [`SpanCertificate`] a curve): between its crossings on the exact
//! path (the correspondence is exact there, the curve being the surface's iso-curve with its
//! parameter mapped affinely), between the refit's sample points otherwise (a monotone map is
//! not linear between crossings), with a node on every knot line of the surface along the
//! curve and at every inner knot of the curve (`mapped`), so the certificate never places a node
//! by the line between two others. A surface not proved within the zone after the most points
//! is [`PatchRefusal::PastTolerance`].
//!
//! **It runs on.** A surface can meet every curve and still turn back on itself between them: that
//! one is [`PatchRefusal::SurfaceTurnsBack`] (issue #4531), on every way here to a network's
//! surface. One that is proved to run through itself without turning back is
//! [`PatchRefusal::SurfaceCrossesItself`], on the same ways. Neither is a proof of a sound sheet: the
//! search for a crossing is by samples ([`NurbsSurface::crosses_itself_anywhere`]), and one it doesn't
//! find, or finds and can't prove, is returned without a word, as is a surface that turns exactly on a
//! knot line where it may have a crease. And a smooth bend that isn't told from a turn within 1/4096
//! of a patch may be refused too.
//! [`gordon_or_flat`] and [`gordon_across_or_flat`] leave a flat surface to a caller that unfolds
//! it.
//! A network that turns back with its sections at their places by length is placed again ([`again`],
//! issue #4531), unless it is held or a tube, and refused where it turns back from every place. A
//! surface placed again is also passed over where it bends by more than a right angle from one 1/256 of
//! it to the next ([`open`]): no curve asked for such a sheet. Placing again is
//! a second fitting, proved against every curve as the first is, and a budget that ends in it is
//! [`PatchError::Exhausted`].

use scx_brep::Document;
use scx_brep::op::Cx;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Hull3d;
use scx_num::interval::Ivl;
use scx_num::trig::Ranged;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{self, End};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::fit::{
    Edge, SurfaceFitError, interpolate_on, interpolate_rows, interpolate_rows_on,
};
use scx_nurbs_surface::{CompatibleSurfaces, Net, NurbsSurface, NurbsSurfaceError, ParamAxis};
use scx_surface::certificate::{Node, SpanBound, SpanCertificate};
use std::sync::Arc;

mod again;
mod beside;
mod open;
pub(super) mod rings;

use beside::on_their_knots;
pub(super) use beside::{BesideKnots, knots_beside};

use super::across::{
    AcrossFace, BREAK_GAP, Fields, MAX_SPANS, Mesh, Place, SAMPLES, creased_corner, held_edges,
    network_holds, strength_out_of_range,
};
use super::folds::{FOLD_EXTRA_CELLS, FoldCheck, check_folds, surface_turns_back};
use super::monotone::Monotone;
use super::pace::{self, Across, Paced, Run};
use super::weighted::{self, Weighted};
use super::{
    ArcForm, H, PatchError, PatchRefusal, PatchSide, PatchUnsupported, defect, form_of, from_net,
    held, homogeneous, lift, project, target, unit, worse,
};
use crate::Made;
use crate::blend::EndOrder;
use crate::face::{Bound, face};
use scx_base::union_find;
use scx_num::cert::{Basis, Owed};

/// The fewest curves of a Gordon family.
pub const MIN_CURVES: usize = 2;
/// The most curves of a Gordon family (the pin's limit).
pub const MAX_CURVES: usize = 64;

/// The highest cross degree.
pub(super) const CROSS_DEGREE: usize = 3;
/// The refit's first points a span.
const REFIT_FIRST: usize = 8;
/// The most pieces one crossing search keeps before it calls the curves touching.
const MAX_LEAVES: usize = 4096;
/// The relative agreement of the weights' ratios on the exact path.
const WEIGHT_AGREEMENT: f64 = 1e-10;
/// Knots of two parts this close are one ([`knots_met`]): 16 roundings of a parameter near 1. A
/// knot is a curve's own or a mean of common parameters, themselves means of the curves'
/// crossings, so two ways to one knot differ by a few roundings. No distance is bounded by it.
const KNOT_ROUNDING: f64 = 16.0 * f64::EPSILON;
/// The samples a curve's points are taken at for the network's size, less one.
const SIZE_SAMPLES: usize = 16;
/// The most Gauss-Newton steps of a closest pair.
const CLOSEST_STEPS: usize = 64;
/// The most halvings of one Gauss-Newton step.
const CLOSEST_HALVINGS: usize = 40;

/// How a Gordon surface was built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GordonFit {
    /// From the curves' own forms, their knots joined where they are a rounding apart: each is the
    /// surface's iso-curve within its reported bound, and not the same at every parameter.
    ///
    /// It speaks of the given curves alone. Whether a knot of the surfaces it is summed from was
    /// moved to another's, or a first way of joining them failed, is not told.
    Exact,
    /// From the curves refitted through `points` samples a span between crossings.
    Refitted {
        /// The samples a span (of the family refitted the finest, where a network's two
        /// families are refined apart).
        points: usize,
    },
}

/// A Gordon surface's face and how far each given curve is from it.
#[derive(Debug, Clone, PartialEq)]
pub struct GordonFaces {
    /// The face.
    pub face: scx_brep::FaceId,
    /// For each u-curve in the order given, the proved bound of its distance from the
    /// surface's iso-curve.
    pub us: Vec<SpanBound>,
    /// For each v-curve, likewise.
    pub vs: Vec<SpanBound>,
    /// How the surface was built.
    pub fit: GordonFit,
}

/// The Gordon surface through the network of the u-curves `us` and the v-curves `vs` (module
/// docs of `gordon`): one face over the whole of a NURBS surface whose iso-curves at the
/// crossings are the curves, and for each curve the proved bound of its distance from the
/// surface.
///
/// The surface's `v` runs as `vs[0]` is drawn and its `u` as the u-curve `vs[0]` starts on is
/// drawn, and so its normal is `u x v` of those two (module docs, "Its side"): its `v = 0` side is
/// that u-curve. Each other curve runs whichever way its crossings rise. With one curve in a
/// direction, the other direction counts as `u`: given one u-curve, the surface's `u` runs along
/// the v-curves and its `v` along the u-curve.
///
/// # Errors
///
/// [`PatchError::Refused`] for a family of no curve or more than [`MAX_CURVES`], one curve
/// each way, a family of one curve crossing the others at opposite ends or at an end and
/// partway (module docs, "One curve across"), a pair of curves not crossing exactly once
/// within the zone (or running together), crossings out of order, a curve
/// whose ends meet or an interval not finite or past its curve, and a surface not proved
/// within the zone after the refit's most points ([`PatchRefusal::PastTolerance`]), or one that
/// turns back on itself from every place of its sections that is tried
/// ([`PatchRefusal::SurfaceTurnsBack`]) or is proved to run through itself
/// ([`PatchRefusal::SurfaceCrossesItself`]);
/// [`PatchError::Unsupported`] for a curve with no exact NURBS form, or rational curves whose
/// net's weights are not all positive; [`PatchError::Compatible`] where the forms cannot be
/// made compatible exactly; [`PatchError::Exhausted`] and [`PatchError::Stopped`] from the
/// crossing search, the certificates, the looks for a turn and a crossing and the placing again;
/// [`PatchError::Make`] where the
/// face's constructor refuses. Per-curve refusals count the u-curves first, then the v-curves.
pub fn gordon(
    us: &[PatchSide],
    vs: &[PatchSide],
    cx: &mut Cx<'_>,
) -> Result<Made<GordonFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = gordon_within(us, vs, Turned::Refused, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`gordon`], but a surface planar to the resolution's zone ([`NurbsSurface::is_planar`]) is
/// returned though it turns back on itself. The caller has to unfold it or refuse it: ask
/// [`NurbsSurface::planar_fold`] and put the plane region inside the outer curves in its place, or
/// where there is none ask [`surface_turns_back`] and hand out no surface that does.
///
/// # Errors
///
/// [`gordon`]'s, [`PatchRefusal::SurfaceTurnsBack`] and [`PatchRefusal::SurfaceCrossesItself`] only for a
/// surface that is not planar.
pub fn gordon_or_flat(
    us: &[PatchSide],
    vs: &[PatchSide],
    cx: &mut Cx<'_>,
) -> Result<Made<GordonFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = gordon_within(us, vs, Turned::FlatKept, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// What becomes of a surface that turns back on itself ([`runs_on`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Turned {
    /// It is refused.
    Refused,
    /// It is refused unless it is planar to the zone.
    FlatKept,
}

/// [`gordon`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn gordon_within(
    us: &[PatchSide],
    vs: &[PatchSide],
    turned: Turned,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<GordonFaces>, PatchError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let sizes = MIN_CURVES..=MAX_CURVES;
    match (us, vs) {
        ([one], sections) if sizes.contains(&sections.len()) => {
            return lone(sections, one, true, turned, cx, budget);
        }
        (sections, [one]) if sizes.contains(&sections.len()) => {
            return lone(sections, one, false, turned, cx, budget);
        }
        _ => {}
    }
    let (net, accuracy) = network_of(us, vs, [MIN_CURVES; 2], *doc, budget, stop)?;
    let (made, fit) = surface_face(&net, accuracy, None, turned, cx, budget, stop)?;
    Ok(Made {
        body: made.body,
        faces: GordonFaces {
            face: made.faces.0,
            us: made.faces.1,
            vs: made.faces.2,
            fit,
        },
    })
}

/// Where each of `forms`, crossed once by curve `one_id` at the unit parameters `own`, is
/// crossed (the pin's `network_params` with one crossing): a crossing
/// within `zone` of an end is at that end (0 or 1), and the crossings are all at ends or all
/// partway ([`PatchRefusal::CrossEndAndPartway`]), not at the start of one and the end of
/// another ([`PatchRefusal::CrossOppositeEnds`]: their mean, [`lone_mean`], is no crossing).
fn crossed_once(
    forms: &[NurbsCurve<3>],
    own: &mut [f64],
    one_id: usize,
    zone: f64,
) -> Result<(), PatchError> {
    // Where each section is crossed: at its start (`Some(false)`), its end, or partway.
    let mut at_end = Vec::with_capacity(forms.len());
    for (c, s) in forms.iter().zip(own.iter_mut()) {
        let [start, end] = super::ends(c)?;
        let p = super::at(
            c,
            c.domain().min() + (c.domain().max() - c.domain().min()) * *s,
        )?;
        at_end.push(if p.distance(start) <= zone {
            *s = 0.0;
            Some(false)
        } else if p.distance(end) <= zone {
            *s = 1.0;
            Some(true)
        } else {
            None
        });
    }
    if at_end.iter().any(Option::is_some) && at_end.iter().any(Option::is_none) {
        return Err(PatchError::Refused(PatchRefusal::CrossEndAndPartway));
    }
    if at_end.contains(&Some(false)) && at_end.contains(&Some(true)) {
        return Err(PatchError::Refused(PatchRefusal::CrossOppositeEnds {
            curve: one_id,
        }));
    }
    Ok(())
}

/// The mean of the parameters `sections` are crossed at, once each: the common one.
fn lone_mean(sections: &[Strand]) -> f64 {
    let own = sections.iter().filter_map(|s| s.own.first());
    own.sum::<f64>() / sections.len().max(1) as f64
}

/// The Gordon surface of a family of one curve `one` across `sections` (two or more), the
/// pin's network with one crossing curve (`network_params` with one crossing; module docs,
/// "One curve across"). `swapped`: the sections are the v-curves and `one` the only u-curve; the
/// surface runs along the sections in `u` and along `one` in `v` either way ("Its side").
fn lone(
    sections: &[PatchSide],
    one: &PatchSide,
    swapped: bool,
    turned: Turned,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<GordonFaces>, PatchError> {
    let doc = *cx.doc;
    let stop = cx.stop;
    let zone = doc.resolution().zone().mm();
    let m = sections.len();
    // The ids the refusals name: the u-curves first, then the v-curves.
    let id = |k: usize| if swapped { k + 1 } else { k };
    let one_id = if swapped { 0 } else { m };
    let pair = |k: usize| if swapped { (0, k) } else { (k, 0) };
    let across = form_of(one_id, one, zone, false, ArcForm::Exact)?;
    let given = sections
        .iter()
        .enumerate()
        .map(|(k, side)| form_of(id(k), side, zone, false, ArcForm::Exact))
        .collect::<Result<Vec<_>, PatchError>>()?;
    let (mut own, mut along) = (Vec::with_capacity(m), Vec::with_capacity(m));
    for (k, c) in given.iter().enumerate() {
        let (u, v) = pair(k);
        let found = crossings(c, &across, zone, budget, stop)?
            .ok_or(PatchError::Refused(PatchRefusal::Touching { u, v }))?;
        let &[(s, t)] = found.as_slice() else {
            return Err(PatchError::Refused(PatchRefusal::Crossings {
                u,
                v,
                count: found.len(),
            }));
        };
        own.push(unit_of(c, s));
        along.push(unit_of(&across, t));
    }
    let order = rising(&along);
    let mut own = reordered(&own, &order);
    // The first section as it is drawn, each next one turned to run as the one before
    // (`loft_strands`' rule): one crossing gives no direction.
    let mut forms: Vec<NurbsCurve<3>> = Vec::with_capacity(m);
    for (mut form, s) in reordered(&given, &order).into_iter().zip(&mut own) {
        if let Some(before) = forms.last() {
            let [a0, a1] = super::ends(before)?;
            let [b0, b1] = super::ends(&form)?;
            if b0.distance(a0) + b1.distance(a1) > b1.distance(a0) + b0.distance(a1) {
                form = form.reversed();
                *s = 1.0 - *s;
            }
        }
        forms.push(form);
    }
    crossed_once(&forms, &mut own, one_id, zone)?;
    let mut across = strand(across, reordered(&along, &order), one_id, zone)?;
    let over = across_of(core::slice::from_ref(&across), zone, budget, stop)?;
    run_by_length(
        core::slice::from_mut(&mut across),
        Across::Curves,
        zone,
        budget,
        stop,
    )?;
    let v_at = across.own.clone();
    let mut strands = forms
        .into_iter()
        .zip(&own)
        .map(|(rail, &s)| {
            Ok(Strand {
                work: unit(&homogeneous(&rail)?)?,
                rail,
                own: vec![s],
                point: false,
                given: None,
            })
        })
        .collect::<Result<Vec<_>, PatchError>>()?;
    // the curve across is constant along the sections, so a pace they share is none of it; weights
    // they share would scale its bulge
    run_by_length(&mut strands, over, zone, budget, stop)?;
    joints_met(&mut strands, budget, stop)?;
    let accuracy = accuracy_of(strands.iter().chain([&across]), doc)?;
    let u0 = lone_mean(&strands);
    // The sections' parameters that matter: their ends and the crossing, where it is inside.
    let ends_at = |x: f64| {
        if x > 0.0 && x < 1.0 {
            vec![0.0, x, 1.0]
        } else {
            vec![0.0, 1.0]
        }
    };
    let at = ends_at(u0);
    let exact = strands
        .iter()
        .zip(&v_at)
        .map(|(c, &v)| Ok(c.point(u0)?.distance(across.point(v)?) <= zone))
        .collect::<Result<Vec<bool>, PatchError>>()?
        .into_iter()
        .all(|x| x);
    let maps = strands
        .iter()
        .map(|c| Monotone::new(&at, &ends_at(c.own.first().copied().unwrap_or(u0))))
        .collect::<Result<Vec<_>, _>>();
    // The surface with the sections at `v_at`, the curve across on its `way` there: its own
    // parameter, where that is none.
    let placed = |v_at: &[f64], way: Option<&Monotone>, budget: &mut Budget| {
        on_their_knots(budget, stop, |beside, budget| {
            let mut per_span = REFIT_FIRST;
            let mut reached = SpanBound::Unbounded;
            // the curve across on its way is refitted on a mesh of its own, as in [`refit`]
            let mut mesh = Mesh::new(v_at, REFIT_FIRST)?;
            loop {
                if !exact && !refit_room(per_span, at.len()) {
                    return Err(PatchError::Refused(PatchRefusal::PastTolerance {
                        bound: reached,
                    }));
                }
                let mut crossed = Vec::with_capacity(m);
                let (rows, sites) = if exact {
                    for c in &strands {
                        crossed.push(c.point(u0)?);
                    }
                    let rows: Vec<NurbsCurve<4>> = strands.iter().map(|c| c.work.clone()).collect();
                    (rows, None)
                } else {
                    let maps = maps.as_ref().map_err(Clone::clone)?;
                    let sites = samples(&at, per_span);
                    let mut rows = Vec::with_capacity(m);
                    for ((c, map), &v) in strands.iter().zip(maps).zip(&across.own) {
                        let [start, end] = super::ends(&c.rail)?;
                        let crossing = c.point(c.own.first().copied().unwrap_or(u0))?;
                        let middle = crossing.lerp(across.point(v)?, 0.5);
                        let points = if at.len() == 3 {
                            vec![start, middle, end]
                        } else {
                            vec![start, end]
                        };
                        let placed = Placed::new(c, map, &at, |i: usize| points.get(i).copied())?;
                        crossed.push(placed.point(u0)?);
                        rows.push(refitted(&placed, [None, None], &sites, ParamAxis::U)?);
                    }
                    (rows, Some(sites))
                };
                let one = match way {
                    None => None,
                    Some(map) => {
                        let placed = Placed::new(&across, map, v_at, |k| crossed.get(k).copied())?;
                        Some(loop {
                            // a point fitted and three looked at for each span
                            pace::pay(budget, stop, 4 * mesh.len())?;
                            let sites = mesh.breaks()?;
                            let c = refitted(&placed, [None, None], &sites, ParamAxis::V)?;
                            let mut cut = vec![false; mesh.len()];
                            placed.misses(&c, &sites, accuracy.length().mm(), &mut cut)?;
                            if !cut.contains(&true) {
                                break (map, sites, c);
                            }
                            refine(&mut mesh, &cut, reached)?;
                        })
                    }
                };
                let work = one.as_ref().map_or(&across.work, |(.., c)| c);
                // A side the curve across leaves uncrossed, where every section ends at one point, is
                // that point, as in a loft (#27655, solidcraft#17053: two sections that meet at one
                // end and the curve across their other ends). Left so, `V - T` carries the curve's sag
                // along the patch to it, and sections met only to rounding leave a side that long.
                let surface = met_ends(
                    across_one(&rows, work, v_at, u0, beside, budget, stop)?,
                    &strands,
                    [u0 != 0.0, u0 != 1.0],
                    zone,
                )?;
                let mut bounds = Vec::with_capacity(m + 1);
                reached = SpanBound::Bounded(Length::from_mm(0.0));
                for (k, (c, &v)) in strands.iter().zip(v_at).enumerate() {
                    let nodes = match (&sites, &maps) {
                        (Some(sites), Ok(maps)) => {
                            let map = maps.get(k).ok_or(defect("a section's map"))?;
                            mapped(map, sites, &surface, ParamAxis::U, c, budget, stop)?
                        }
                        _ => alongside(c, &at, surface.knots(ParamAxis::U), budget, stop)?,
                    };
                    let b = bound(&surface, c, &nodes, |x| [x, v], accuracy, budget, stop)?;
                    reached = worse(reached, b);
                    bounds.push(b);
                }
                let on = match &one {
                    Some((map, sites, _)) => {
                        mapped(map, sites, &surface, ParamAxis::V, &across, budget, stop)?
                    }
                    None => alongside(&across, v_at, surface.knots(ParamAxis::V), budget, stop)?,
                };
                let sections_met = within(&bounds, accuracy.length().mm());
                let b = bound(&surface, &across, &on, |x| [u0, x], accuracy, budget, stop)?;
                reached = worse(reached, b);
                bounds.push(b);
                if within(&bounds, accuracy.length().mm()) {
                    let points = if way.is_some() {
                        usize::try_from(mesh.finest()?).map_err(|_| defect("a span count"))?
                    } else {
                        0
                    };
                    let fit = if exact && way.is_none() {
                        GordonFit::Exact
                    } else {
                        GordonFit::Refitted {
                            points: points.max(if exact { 0 } else { per_span }),
                        }
                    };
                    return Ok((surface, (bounds, fit)));
                }
                if way.is_some() && sections_met {
                    let all = vec![true; mesh.len()];
                    refine(&mut mesh, &all, reached)?;
                } else if exact {
                    return Err(PatchError::Refused(PatchRefusal::PastTolerance {
                        bound: reached,
                    }));
                } else {
                    per_span *= 2;
                }
            }
        })
    };
    let (surface, (bounds, fit)) = placed(&v_at, None, budget)?;
    let (surface, (bounds, fit)) = match runs_on(&surface, turned, zone, budget, stop) {
        Err(e) if turns_back(&e) => {
            // perf: a network that turns back is fitted up to twice more
            let mut found = None;
            for way in again::Way::ALL {
                let one = core::slice::from_ref(&across);
                let made = way.place(one, &v_at, budget, stop).and_then(|placing| {
                    let Some(placing) = placing else {
                        return Ok(None);
                    };
                    let made = placed(&placing.at, placing.maps.first(), budget)?;
                    runs_on_open(&made.0, turned, zone, budget, stop).map(|()| Some(made))
                });
                found = or_next(made)?;
                if found.is_some() {
                    break;
                }
            }
            found.ok_or(e)?
        }
        other => other.map(|()| (surface, (bounds, fit)))?,
    };
    let one_bound = bounds
        .last()
        .copied()
        .ok_or(defect("the one curve's bound"))?;
    let section_bounds = bounds.get(..m).ok_or(defect("the sections' bounds"))?;
    let section_bounds = as_given(section_bounds, &order);
    let domain = surface.domain();
    let made = face(&held(surface), &Bound::Box(domain), cx)?;
    let (us, vs) = if swapped {
        (vec![one_bound], section_bounds)
    } else {
        (section_bounds, vec![one_bound])
    };
    Ok(Made {
        body: made.body,
        faces: GordonFaces {
            face: made.faces,
            us,
            vs,
            fit,
        },
    })
}

/// `S = L1 + V - T` for one curve across (module docs, "One curve across"): `L1` the
/// homogeneous `rows` skinned across `v_at`, `V` the curve `across` on `[0, 1]` and `T` the skin's
/// iso-curve at `u0`, both constant along `u`. Each row is scaled so its point at `u0` has the
/// weight of `across` at its `v`, so `V - T` vanishes there.
fn across_one(
    rows: &[NurbsCurve<4>],
    across: &NurbsCurve<4>,
    v_at: &[f64],
    u0: f64,
    beside: &mut BesideKnots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsSurface<3>, PatchError> {
    let mut scaled_rows = Vec::with_capacity(rows.len());
    for (c, &v) in rows.iter().zip(v_at) {
        let w = at4(c, u0)?[3];
        let want = at4(across, v)?[3];
        if !(w.is_finite() && want.is_finite() && w != 0.0) {
            return Err(defect("a crossing's weight"));
        }
        scaled_rows.push(scaled(c, want / w)?);
    }
    let q = CROSS_DEGREE.min(rows.len() - 1);
    let compatible = CompatibleCurves::from_curves(&scaled_rows).map_err(PatchError::Compatible)?;
    let kv = knots_beside(v_at, q, [0, 0], [across], beside, budget, stop)?;
    let l1 = interpolate_rows_on(&compatible, &kv, v_at, &Edge::Point, &Edge::Point)
        .map_err(PatchError::Fit)?;
    let t = l1.iso(ParamAxis::U, u0).map_err(PatchError::Surface)?;
    let flat = |c: &NurbsCurve<4>| -> Result<NurbsSurface<4>, PatchError> {
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(PatchError::Compatible)?;
        let row = c.points();
        let mut points = row.to_vec();
        points.extend_from_slice(row);
        let net = Net::new(2, row.len(), points).map_err(PatchError::Surface)?;
        NurbsSurface::new(ku, c.knot_vector().clone(), net, None).map_err(PatchError::Surface)
    };
    let parts = vec![l1, flat(across)?, flat(&t)?];
    summed(parts, budget, stop)
}

/// A Gordon surface held against the faces beside its first and last u-curve: the face, each
/// curve's proved bound, how it was built and what the continuity rests on.
#[derive(Debug, Clone, PartialEq)]
pub struct HeldGordonFaces {
    /// The face.
    pub face: scx_brep::FaceId,
    /// For each u-curve in the order given, the proved bound of its distance from the
    /// surface's iso-curve.
    pub us: Vec<SpanBound>,
    /// For each v-curve, likewise.
    pub vs: Vec<SpanBound>,
    /// How the surface was built.
    pub fit: GordonFit,
    /// `Some(Basis::Sampled { owed: Owed::BoundaryContinuity })` where a curve is held G1 or
    /// G2 (the fit's continuity); `None` for a network holding nothing.
    pub basis: Option<Basis>,
}

/// The Gordon surface through the network of `us` and `vs` ([`gordon`]), its first u-curve
/// held G1 or G2 against the faces of `across[0][0]` and its last against `across[0][1]`, its
/// first and last v-curve against `across[1][0]` and `across[1][1]` (row `PT37d`, the pin's
/// `network_surface` with an `EndCondition` on curves and cross curves). See the module docs
/// ("Held", "Held both ways").
///
/// # Errors
///
/// [`gordon`]'s; [`super::loft_curves_across`]'s for the held curves; where a curve meets a
/// held curve, [`PatchRefusal::CrossNotTangent`], [`PatchRefusal::TurnsBack`] and
/// [`PatchRefusal::CrossCurvature`] (the v-curves counted after the u-curves). Held both
/// ways: [`PatchUnsupported::CurvatureBothWays`] for G2, [`PatchRefusal::CreasedCorner`],
/// [`PatchUnsupported::CornerFit`].
pub fn gordon_across(
    us: &[PatchSide],
    vs: &[PatchSide],
    across: [[Option<AcrossFace<'_>>; 2]; 2],
    cx: &mut Cx<'_>,
) -> Result<Made<HeldGordonFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = gordon_across_within(us, vs, across, Turned::Refused, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`gordon_across`], but a surface planar to the resolution's zone is returned though it turns
/// back on itself. The caller has to unfold it or refuse it, as with [`gordon_or_flat`].
///
/// # Errors
///
/// [`gordon_across`]'s, [`PatchRefusal::SurfaceTurnsBack`] and [`PatchRefusal::SurfaceCrossesItself`] only for a
/// surface that is not planar.
pub fn gordon_across_or_flat(
    us: &[PatchSide],
    vs: &[PatchSide],
    across: [[Option<AcrossFace<'_>>; 2]; 2],
    cx: &mut Cx<'_>,
) -> Result<Made<HeldGordonFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = gordon_across_within(us, vs, across, Turned::FlatKept, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`gordon_across`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn gordon_across_within(
    us: &[PatchSide],
    vs: &[PatchSide],
    across: [[Option<AcrossFace<'_>>; 2]; 2],
    turned: Turned,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<HeldGordonFaces>, PatchError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let mut across = across.map(|f| f.map(|a| a.filter(|a| a.order != EndOrder::G0)));
    let (m, n) = (us.len(), vs.len());
    // A family of one u-curve: its one curve is first and last, held at its start (the pin's
    // `end_order` with `nu < 2`), whichever end names it.
    if m == 1 {
        let [first, last] = across[0];
        across[0] = [first.or(last), None];
    }
    let all = || across.iter().flatten().flatten();
    if all().any(|a| a.order == EndOrder::G3) {
        return Err(PatchError::Unsupported(PatchUnsupported::AcrossOrder));
    }
    let both = across.iter().all(|f| f.iter().any(Option::is_some));
    if both && all().any(|a| a.order == EndOrder::G2) {
        return Err(PatchError::Unsupported(PatchUnsupported::CurvatureBothWays));
    }
    let held = all().next().is_some();
    // A family of one curve (row PF1825, the pin's `build` with one curve a way): only where
    // the u-curves are held and the v-curves not (held both ways needs two each way, the pin's
    // `ConditionsBothWays`), and one u-curve only where it is the held one.
    let held_u = across[0].iter().any(Option::is_some);
    let held_v = across[1].iter().any(Option::is_some);
    let one_u = m == 1 && across[0][0].is_some();
    if (m < MIN_CURVES || n < MIN_CURVES) && (held_v || !held_u || (m == 1 && !one_u)) {
        return Err(PatchError::Refused(PatchRefusal::Curves { us: m, vs: n }));
    }
    for (family, ends) in across.iter().enumerate() {
        for (e, a) in ends.iter().enumerate() {
            if let Some(a) = a {
                strength_out_of_range(a, held_curve(family, e, m, n))?;
            }
        }
    }
    let (net, accuracy) = network_of(us, vs, [1, 1], *doc, budget, stop)?;
    // Each face goes with its curve to the end the curve is placed at.
    let across = placed_across(&net, across)?;
    let (made, fit) = held_face(&net, accuracy, across, held, turned, cx, budget, stop)
        .map_err(|e| as_numbered(e, &net.order))?;
    Ok(Made {
        body: made.body,
        faces: HeldGordonFaces {
            face: made.faces.0,
            us: made.faces.1,
            vs: made.faces.2,
            fit,
            basis: held.then_some(Basis::Sampled {
                owed: Owed::BoundaryContinuity,
            }),
        },
    })
}

/// The faces `across` holds the first and last curves given of each family against, at the
/// ends `net` places those curves: a held curve is the first or last of its family there too (the
/// pin's `ConditionInside`), refused as [`PatchRefusal::Order`] otherwise.
fn placed_across<'a>(
    net: &Network,
    across: [[Option<AcrossFace<'a>>; 2]; 2],
) -> Result<[[Option<AcrossFace<'a>>; 2]; 2], PatchError> {
    let mut out = [[None, None], [None, None]];
    let (m, n) = (net.us.len(), net.vs.len());
    for (family, ((ends, order), slots)) in
        across.into_iter().zip(&net.order).zip(&mut out).enumerate()
    {
        let last = order.len().saturating_sub(1);
        for (e, (a, i)) in ends.into_iter().zip([0, last]).enumerate() {
            let Some(a) = a else { continue };
            let slot = if order.first() == Some(&i) {
                slots.first_mut()
            } else if order.last() == Some(&i) {
                slots.last_mut()
            } else {
                None
            };
            let refused = || PatchError::Refused(PatchRefusal::Order(held_curve(family, e, m, n)));
            *slot.ok_or_else(refused)? = Some(a);
        }
    }
    Ok(out)
}

/// `e`, raised on a network's curves numbered as they are placed, naming them as they were
/// given (`order` of each family; the u-curves counted first).
fn as_numbered(e: PatchError, order: &[Vec<usize>; 2]) -> PatchError {
    let [us, vs] = order;
    let given = |i: usize| match i.checked_sub(us.len()) {
        None => us.get(i).copied().unwrap_or(i),
        Some(l) => us.len() + vs.get(l).copied().unwrap_or(l),
    };
    match e {
        PatchError::Refused(r) => PatchError::Refused(match r {
            PatchRefusal::PointHeld(i) => PatchRefusal::PointHeld(given(i)),
            PatchRefusal::NotEdge { curve } => PatchRefusal::NotEdge {
                curve: given(curve),
            },
            PatchRefusal::NotOpen { curve } => PatchRefusal::NotOpen {
                curve: given(curve),
            },
            PatchRefusal::OffFace { curve } => PatchRefusal::OffFace {
                curve: given(curve),
            },
            PatchRefusal::NoSide { curve } => PatchRefusal::NoSide {
                curve: given(curve),
            },
            PatchRefusal::TurnsBack { curve } => PatchRefusal::TurnsBack {
                curve: given(curve),
            },
            PatchRefusal::CrossNotTangent { curve } => PatchRefusal::CrossNotTangent {
                curve: given(curve),
            },
            PatchRefusal::CrossCurvature { curve } => PatchRefusal::CrossCurvature {
                curve: given(curve),
            },
            PatchRefusal::CreasedCorner { u, v, degrees } => PatchRefusal::CreasedCorner {
                u: given(u),
                v: given(v),
                degrees,
            },
            PatchRefusal::StrengthFolds {
                curve,
                strength,
                largest,
            } => PatchRefusal::StrengthFolds {
                curve: given(curve),
                strength,
                largest,
            },
            // Listed one by one, so that a new refusal with a number is looked at here. These
            // name no curve, or are found before the curves are placed and name them as given,
            // or are never raised on a network held against faces.
            r @ (PatchRefusal::Gap { .. }
            | PatchRefusal::Interval(_)
            | PatchRefusal::Closed(_)
            | PatchRefusal::Open(_)
            | PatchRefusal::Count { .. }
            | PatchRefusal::Curves { .. }
            | PatchRefusal::Crossings { .. }
            | PatchRefusal::Touching { .. }
            | PatchRefusal::Order(_)
            | PatchRefusal::CrossEndAndPartway
            | PatchRefusal::CrossOppositeEnds { .. }
            | PatchRefusal::MustStartOn { .. }
            | PatchRefusal::PointMisplaced
            | PatchRefusal::PointInside(_)
            | PatchRefusal::Neighbours { .. }
            | PatchRefusal::Neighbour(_)
            | PatchRefusal::StrengthOutOfRange { .. }
            | PatchRefusal::SurfaceTurnsBack { .. }
            | PatchRefusal::SurfaceCrossesItself { .. }
            | PatchRefusal::PastTolerance { .. }
            | PatchRefusal::Domain(_)
            | PatchRefusal::CornerDerivative { .. }
            | PatchRefusal::Twist { .. }
            | PatchRefusal::NoTangent { .. }
            | PatchRefusal::ZeroAcross { .. }
            | PatchRefusal::EndKnot { .. }
            | PatchRefusal::AcrossAngle
            | PatchRefusal::MatchSpec
            | PatchRefusal::MatchPoints { .. }
            | PatchRefusal::PointOutside(_)
            | PatchRefusal::CrownMissesPoints { .. }) => r,
        }),
        PatchError::Unsupported(r) => PatchError::Unsupported(match r {
            PatchUnsupported::AcrossFit { curve } => PatchUnsupported::AcrossFit {
                curve: given(curve),
            },
            PatchUnsupported::CornerFit { u, v } => PatchUnsupported::CornerFit {
                u: given(u),
                v: given(v),
            },
            PatchUnsupported::StrengthNotProved {
                curve,
                strength,
                largest,
            } => PatchUnsupported::StrengthNotProved {
                curve: given(curve),
                strength,
                largest,
            },
            // as above
            r @ (PatchUnsupported::Weights
            | PatchUnsupported::Centre
            | PatchUnsupported::CentrePlane
            | PatchUnsupported::Lead(_)
            | PatchUnsupported::CurvedNeighbour(_)
            | PatchUnsupported::CurvedSide(_)
            | PatchUnsupported::BallSide(_)
            | PatchUnsupported::ConeApex(_)
            | PatchUnsupported::AcrossOrder
            | PatchUnsupported::HeldWeights { .. }
            | PatchUnsupported::HeldSpeed { .. }
            | PatchUnsupported::CurvatureBothWays
            | PatchUnsupported::Rational(_)
            | PatchUnsupported::RationalAcross
            | PatchUnsupported::Kinked
            | PatchUnsupported::NotHeightField
            | PatchUnsupported::StandsAlong
            | PatchUnsupported::MatchShort { .. }
            | PatchUnsupported::InwardCorner { .. }
            | PatchUnsupported::PointsOff { .. }
            | PatchUnsupported::IsoShort { .. }
            | PatchUnsupported::IsoRimCorner { .. }
            | PatchUnsupported::IsoStrays { .. }
            | PatchUnsupported::IsoSingular
            | PatchUnsupported::IsoLayout { .. }
            | PatchUnsupported::CrownRoom
            | PatchUnsupported::CrownLoop { .. }
            | PatchUnsupported::Creased { .. }) => r,
        }),
        e @ (PatchError::Compatible(_)
        | PatchError::Surface(_)
        | PatchError::Fit(_)
        | PatchError::Certificate(_)
        | PatchError::Exhausted(_)
        | PatchError::Stopped
        | PatchError::Make(_)
        | PatchError::Defect { .. }) => e,
    }
}

/// The face of the network held against `across` (each family's faces at the ends its curves are
/// placed at), as [`surface_face`] makes it; its refusals number the curves as placed.
#[allow(clippy::type_complexity)]
fn held_face(
    net: &Network,
    accuracy: Accuracy,
    across: [[Option<AcrossFace<'_>>; 2]; 2],
    held: bool,
    turned: Turned,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<
    (
        Made<(scx_brep::FaceId, Vec<SpanBound>, Vec<SpanBound>)>,
        GordonFit,
    ),
    PatchError,
> {
    // A point has no edge to hold against (the pin's `PointConditioned`).
    for (family, (strands, first)) in [(&net.us, 0), (&net.vs, net.us.len())]
        .into_iter()
        .enumerate()
    {
        let last = strands.len().saturating_sub(1);
        for (e, i) in [0, last].into_iter().enumerate() {
            let held = across
                .get(family)
                .and_then(|f| f.get(e))
                .is_some_and(Option::is_some);
            if held && strands.get(i).is_some_and(|s| s.point) {
                return Err(PatchError::Refused(PatchRefusal::PointHeld(first + i)));
            }
        }
    }
    let holds = Holds {
        places: places(net, &across)?,
        across,
        size: net.size()?,
        zone: cx.doc.resolution().zone().mm(),
    };
    surface_face(
        net,
        accuracy,
        held.then_some(&holds),
        turned,
        cx,
        budget,
        stop,
    )
}

/// What a held network holds: the faces beside the first and last curve of each family
/// (`across[0]` the u-curves'), its size, and the zone the weighted fit is held to.
struct Holds<'a> {
    across: [[Option<AcrossFace<'a>>; 2]; 2],
    size: f64,
    zone: f64,
    /// For each held family and end, each cross curve's placement there (`across::Place`):
    /// `Some` only where the held curve's strength is not 1.
    places: [[Vec<Option<Place>>; 2]; 2],
}

impl Holds<'_> {
    /// The strength of family `family`'s held curve at end `e`: 1 where not held.
    fn strength(&self, family: usize, e: usize) -> f64 {
        self.across
            .get(family)
            .and_then(|f| f.get(e))
            .copied()
            .flatten()
            .map_or(1.0, |a| a.factor())
    }

    /// Family `family`'s held curve at end `e`: `Some(true)` held to G2, `Some(false)` to
    /// G1, `None` not held.
    fn held(&self, family: usize, e: usize) -> Option<bool> {
        self.across
            .get(family)
            .and_then(|f| f.get(e))
            .copied()
            .flatten()
            .map(|a| a.order == EndOrder::G2)
    }

    /// Whether a strength is not 1: the network is then refitted, never exact.
    fn strengthened(&self) -> bool {
        (0..2).any(|f| (0..2).any(|e| self.strength(f, e) != 1.0))
    }

    /// The end factors of a strand of family `family`: the strengths of the other family's
    /// held curves it ends on (the pin's placements, #24168).
    fn factors(&self, family: usize) -> [f64; 2] {
        [self.strength(1 - family, 0), self.strength(1 - family, 1)]
    }

    /// The same holds with every strength 1 (the pin's `at_strength_one`).
    fn at_one(&self) -> Self {
        let mut across = self.across;
        for a in across.iter_mut().flatten().flatten() {
            a.strength = Some(1.0);
        }
        Self {
            across,
            size: self.size,
            zone: self.zone,
            places: self
                .places
                .clone()
                .map(|f| f.map(|p| p.iter().map(|_| None).collect())),
        }
    }

    /// The fold checks of the held curves whose strength is above 1, numbered for `m`
    /// u-curves and `n` v-curves, with the tolerances their fields were fitted to.
    fn fold_checks(
        &self,
        tols: &[[Option<f64>; 2]; 2],
        m: usize,
        n: usize,
    ) -> Result<Vec<FoldCheck>, PatchError> {
        let mut out = Vec::new();
        for family in 0..2 {
            for e in 0..2 {
                let strength = self.strength(family, e);
                if strength <= 1.0 {
                    continue;
                }
                let tol = tols
                    .get(family)
                    .and_then(|t| t.get(e))
                    .copied()
                    .flatten()
                    .ok_or(defect("a held field's tolerance"))?;
                out.push(FoldCheck {
                    curve: held_curve(family, e, m, n),
                    strength,
                    along_u: family == 0,
                    end: e,
                    tol,
                });
            }
        }
        Ok(out)
    }
}

/// The number of family `family`'s held curve at end `e` of `m` u-curves and `n` v-curves (the
/// v-curves count after the u-curves).
const fn held_curve(family: usize, e: usize, m: usize, n: usize) -> usize {
    match (family, e) {
        (0, 0) => 0,
        (0, _) => m - 1,
        (_, 0) => m,
        _ => m + n - 1,
    }
}

/// The placement of each strand of the family across `family`'s held curves (`strands`
/// placed by `at`), at each end held at a strength other than 1: [`Place`], its derivatives
/// at that strength and at 1.
fn places_of(
    strands: &[Strand],
    at: &[f64],
    strengths: [f64; 2],
) -> Result<[Vec<Option<Place>>; 2], PatchError> {
    let mut out = [Vec::new(), Vec::new()];
    let at = &nodes(at);
    for s in strands {
        let own = &s.nodes(at.len());
        let (at_sigma, at_one) = (
            Monotone::with_end_factors(at, own, strengths)?,
            Monotone::new(at, own)?,
        );
        for (e, slot) in out.iter_mut().enumerate() {
            let x = if e == 0 { at.first() } else { at.last() };
            let x = *x.ok_or(defect("a common parameter"))?;
            let place = strengths.get(e).is_some_and(|f| *f != 1.0).then(|| {
                let ([_, s1, s2], [_, o1, o2]) = (at_sigma.jet(x), at_one.jet(x));
                [[s1, s2], [o1, o2]]
            });
            slot.push(place);
        }
    }
    Ok(out)
}

/// [`places_of`] for both held families: the u-curves' cross strands are the v-curves.
fn places(
    net: &Network,
    across: &[[Option<AcrossFace<'_>>; 2]; 2],
) -> Result<[[Vec<Option<Place>>; 2]; 2], PatchError> {
    let strength = |f: usize, e: usize| {
        across
            .get(f)
            .and_then(|x| x.get(e))
            .copied()
            .flatten()
            .map_or(1.0, |a| a.factor())
    };
    Ok([
        places_of(&net.vs, &net.v_at, [strength(0, 0), strength(0, 1)])?,
        places_of(&net.us, &net.u_at, [strength(1, 0), strength(1, 1)])?,
    ])
}

/// The network of `us` and `vs` (sizes checked, at least `fewest[0]` u-curves and `fewest[1]`
/// v-curves, forms taken, crossings found) and the accuracy its curves are certified to.
fn network_of(
    us: &[PatchSide],
    vs: &[PatchSide],
    fewest: [usize; 2],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Network, Accuracy), PatchError> {
    let (m, n) = (us.len(), vs.len());
    let [fu, fv] = fewest;
    if !((fu..=MAX_CURVES).contains(&m) && (fv..=MAX_CURVES).contains(&n)) {
        return Err(PatchError::Refused(PatchRefusal::Curves { us: m, vs: n }));
    }
    let zone = doc.resolution().zone().mm();
    let mut cu = Vec::with_capacity(m);
    for (k, s) in us.iter().enumerate() {
        cu.push(form_of(k, s, zone, true, ArcForm::Exact)?);
    }
    let mut dv = Vec::with_capacity(n);
    for (l, s) in vs.iter().enumerate() {
        dv.push(form_of(m + l, s, zone, true, ArcForm::Exact)?);
    }
    let net = network(&cu, &dv, zone, budget, stop)?;
    let accuracy = accuracy_of(net.us.iter().chain(&net.vs), doc)?;
    Ok((net, accuracy))
}

/// The face of the network's surface, exact where the crossings allow and refitted otherwise,
/// held where `holds` says: the body, the face with the u-curves' and v-curves' bounds, and the
/// fit.
#[allow(clippy::type_complexity)]
fn surface_face(
    net: &Network,
    accuracy: Accuracy,
    holds: Option<&Holds<'_>>,
    turned: Turned,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<
    (
        Made<(scx_brep::FaceId, Vec<SpanBound>, Vec<SpanBound>)>,
        GordonFit,
    ),
    PatchError,
> {
    let (m, n) = (net.us.len(), net.vs.len());
    let (surface, bounds, fit, tols) = build(net, accuracy, holds, budget, stop)?;
    if let Some(h) = holds {
        let checks = h.fold_checks(&tols, m, n)?;
        if !checks.is_empty() {
            let one = h.at_one();
            let mut at_one = || build(net, accuracy, Some(&one), budget, stop).map(|(s, ..)| s);
            check_folds(&surface, &checks, &mut at_one, FOLD_EXTRA_CELLS, stop)?;
        }
    }
    let zone = cx.doc.resolution().zone().mm();
    let (surface, bounds, fit) = match runs_on(&surface, turned, zone, budget, stop) {
        Err(e) if turns_back(&e) && holds.is_none() && net.round.is_none() => {
            placed_again(net, accuracy, turned, zone, budget, stop)?.ok_or(e)?
        }
        other => other.map(|()| (surface, bounds, fit))?,
    };
    let [u_order, v_order] = &net.order;
    let vs_bounds = bounds.get(m..).ok_or(defect("the v-curves' bounds"))?;
    let vs_bounds = as_given(vs_bounds, v_order);
    let us_bounds = bounds.get(..m).ok_or(defect("the u-curves' bounds"))?;
    let us_bounds = as_given(us_bounds, u_order);
    let domain = surface.domain();
    let made = face(&held(surface), &Bound::Box(domain), cx)?;
    Ok((
        Made {
            body: made.body,
            faces: (made.faces, us_bounds, vs_bounds),
        },
        fit,
    ))
}

/// Refuses a surface that turns back on itself ([`surface_turns_back`]) or is proved to run through
/// itself ([`NurbsSurface::crosses_itself_anywhere`]): it runs through every curve and is no sheet a
/// part can have. A flat one is not asked where the caller unfolds it ([`Turned::FlatKept`]).
fn runs_on(
    surface: &NurbsSurface<3>,
    turned: Turned,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PatchError> {
    if flat_kept(surface, turned, zone, budget, stop)? {
        return Ok(());
    }
    clear_of_itself(surface, zone, budget, stop)
}

/// [`runs_on`] for a surface placed again, which no curve asked for: one that bends sharply back is
/// refused too ([`open::bends`]).
fn runs_on_open(
    surface: &NurbsSurface<3>,
    turned: Turned,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PatchError> {
    if flat_kept(surface, turned, zone, budget, stop)? {
        return Ok(());
    }
    clear_of_itself(surface, zone, budget, stop)?;
    match open::bends(surface, budget, stop)? {
        Some(uv) => Err(PatchError::Refused(PatchRefusal::SurfaceTurnsBack { uv })),
        None => Ok(()),
    }
}

/// Whether `surface` is flat and the caller unfolds it.
fn flat_kept(
    surface: &NurbsSurface<3>,
    turned: Turned,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    if turned != Turned::FlatKept {
        return Ok(false);
    }
    // its weights, its points twice and its thickness over them, and its knots' ends
    pace::pay(budget, stop, 4 * surface.points().points().len())?;
    Ok(surface.is_planar(zone))
}

/// The two questions of [`runs_on`].
fn clear_of_itself(
    surface: &NurbsSurface<3>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PatchError> {
    if let Some(uv) = surface_turns_back(surface, budget, stop)? {
        return Err(PatchError::Refused(PatchRefusal::SurfaceTurnsBack { uv }));
    }
    // perf: 3 to 4 % of the op over whole sets of networks, 43 % at most (#4531): the search's mesh has
    // up to 512 lines each way, whatever the op took
    let crossing = surface
        .crosses_itself_anywhere(zone, budget, stop)
        .map_err(|e| match e {
            NurbsSurfaceError::Exhausted(e) => PatchError::Exhausted(e),
            NurbsSurfaceError::Stopped(_) => PatchError::Stopped,
            e => PatchError::Surface(e),
        })?;
    match crossing {
        Some(found) => Err(PatchError::Refused(PatchRefusal::SurfaceCrossesItself {
            at: found.at,
            by: found.by,
        })),
        None => Ok(()),
    }
}

/// Whether `e` is [`runs_on`]'s refusal.
const fn turns_back(e: &PatchError) -> bool {
    matches!(
        e,
        PatchError::Refused(PatchRefusal::SurfaceTurnsBack { .. })
    )
}

/// What a place of [`again`] gave: `None` where no surface can be made from it, and the network then
/// stays what it was, one that turns back on itself. The stop, a budget that ended and a defect are no
/// answer about the place and come out as themselves.
fn or_next<T>(made: Result<Option<T>, PatchError>) -> Result<Option<T>, PatchError> {
    match made {
        Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => Ok(None),
        other => other,
    }
}

/// The surface of `net`, whose own place turns it back on itself, from the first place of
/// [`again`] that does not: each way for the curves of `v`, then for those of `u`. `None` where
/// every one turns back or can't be built within the accuracy.
fn placed_again(
    net: &Network,
    accuracy: Accuracy,
    turned: Turned,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsSurface<3>, Vec<SpanBound>, GordonFit)>, PatchError> {
    for way in again::Way::ALL {
        for family in [1, 0] {
            // perf: a network that turns back is fitted up to four times more
            pace::pay(budget, stop, net.numbers())?;
            let mut next = net.clone();
            let (strands, at) = if family == 1 {
                (&mut next.vs, &mut next.v_at)
            } else {
                (&mut next.us, &mut next.u_at)
            };
            let Some(placing) = or_next(way.place(strands, at, budget, stop))? else {
                continue;
            };
            // a point has no crossings of its own: it takes the common ones
            for s in strands.iter_mut().filter(|s| s.point) {
                s.own.clone_from(&placing.at);
            }
            *at = placing.at;
            if let Some(maps) = next.maps.get_mut(family) {
                *maps = Some(placing.maps);
            }
            let made =
                build(&next, accuracy, None, budget, stop).and_then(|(s, bounds, fit, _)| {
                    runs_on_open(&s, turned, zone, budget, stop).map(|()| Some((s, bounds, fit)))
                });
            if let Some(made) = or_next(made)? {
                return Ok(Some(made));
            }
        }
    }
    Ok(None)
}

/// The network's surface, exact where the crossings allow and no strength is other than 1
/// (a strength moves the cross curves off their own parameters), refitted otherwise: the
/// surface, each curve's bound, the fit and the tolerances the held fields were fitted to. On the
/// curves' knots where that is nearly the same surface ([`on_their_knots`]).
#[allow(clippy::type_complexity)]
fn build(
    net: &Network,
    accuracy: Accuracy,
    holds: Option<&Holds<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsSurface<3>, Vec<SpanBound>, GordonFit, Tols), PatchError> {
    let (surface, (bounds, fit, tols)) = on_their_knots(budget, stop, |beside, budget| {
        let (surface, bounds, fit, tols) = build_on(net, accuracy, holds, beside, budget, stop)?;
        Ok((surface, (bounds, fit, tols)))
    })?;
    Ok((surface, bounds, fit, tols))
}

/// [`build`] with the operators' knots where `beside` says.
#[allow(clippy::type_complexity)]
fn build_on(
    net: &Network,
    accuracy: Accuracy,
    holds: Option<&Holds<'_>>,
    beside: &mut BesideKnots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsSurface<3>, Vec<SpanBound>, GordonFit, Tols), PatchError> {
    let zone = accuracy.length().mm();
    let uneven =
        net.round.as_ref().is_some_and(|r| !r.paced) || net.maps.iter().any(Option::is_some);
    let exact_surface = if uneven || holds.is_some_and(Holds::strengthened) {
        None
    } else {
        match exact(net, zone)? {
            Some((us, vs, grid)) => Some(blend(
                &us,
                &vs,
                &grid,
                &net.u_at,
                &net.v_at,
                net.round.is_some(),
                holds,
                beside,
                budget,
                stop,
            )?),
            None => None,
        }
    };
    match exact_surface {
        Some((surface, tols)) => {
            let bounds = net.certify_exact(&surface, accuracy, budget, stop)?;
            if within(&bounds, zone) {
                Ok((surface, bounds, GordonFit::Exact, tols))
            } else {
                refit(net, accuracy, holds, beside, budget, stop)
            }
        }
        None => refit(net, accuracy, holds, beside, budget, stop),
    }
}

/// The tolerance each held field was fitted to, by family and end (`None` where not held).
type Tols = [[Option<f64>; 2]; 2];

/// A skin through curves in one direction and the proved bound of each curve's distance from it.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftCurvesFaces {
    /// The face.
    pub face: scx_brep::FaceId,
    /// For each curve in the order given, the proved bound of its distance from the surface's
    /// iso-curve.
    pub curves: Vec<SpanBound>,
}

/// Unit samples a curve's distance to its neighbour is averaged over.
const LOFT_SAMPLES: usize = 16;

/// The surface through the curves `sides` in one direction, in order (the pin's
/// `network_surface` with curves one way: `S = P_u`, Gordon's sum without the cross family).
/// Each curve takes its exact NURBS form on `[0, 1]`, turned if it runs against the one before
/// (its ends nearer the other way round), and runs by its length: where the curves are not at equal
/// shares of their lengths at equal parameters they are refitted so ([`pace`]). The parameters across are the running mean distance
/// between neighbours (chord length across, The NURBS Book §9.2.1), so the surface is the
/// curves skinned across `v` with its `v = 0` side the first curve and its `v = 1` side the
/// last, of degree `min(3, count - 1)`. The iso-curve at each curve's parameter is the curve
/// itself, in homogeneous coordinates, or its refit; the proved bound of each curve given from the
/// surface is returned, the refit's error in it.
///
/// # Errors
///
/// [`PatchError::Refused`] for fewer than [`MIN_CURVES`] or more than [`MAX_CURVES`] curves, a
/// curve whose ends meet or an interval not finite, two neighbours whose mean distance is not
/// above the zone; [`PatchError::Unsupported`] for a curve with no exact form;
/// [`PatchError::Compatible`] where the forms cannot be made compatible; the certificates'.
pub fn loft_curves(
    sides: &[PatchSide],
    cx: &mut Cx<'_>,
) -> Result<Made<LoftCurvesFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = loft_curves_within(sides, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_curves`] under the caller's `budget`.
pub(super) fn loft_curves_within(
    sides: &[PatchSide],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftCurvesFaces>, PatchError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let (strands, v_at) = loft_strands(sides, *doc, budget, stop)?;
    let works: Vec<NurbsCurve<4>> = strands.iter().map(|s| s.work.clone()).collect();
    let rows = CompatibleCurves::from_curves(&works).map_err(PatchError::Compatible)?;
    let q = CROSS_DEGREE.min(strands.len() - 1);
    let skin =
        interpolate_rows(&rows, &v_at, q, &Edge::Point, &Edge::Point).map_err(PatchError::Fit)?;
    let surface = met_ends(
        skin_surface(&skin)?,
        &strands,
        [true; 2],
        doc.resolution().zone().mm(),
    )?;
    loft_face_of(surface, &strands, &v_at, None, cx, budget, stop)
}

/// `surface`, a loft's skin through `strands`, with each side where every curve ends at one
/// point made that point (the pin's `Network::meet`, #25336): the collapsed side of a
/// three-sided patch, the first curve's end standing for it, stored once in every control
/// point of the side.
///
/// Each curve is fitted from its own end, and curves that end in one point computed apart end
/// a rounding apart (solidcraft#24714: one sketch point read through two sketch planes, 9e-13
/// on a body 7000 long). Left so, the net has a side of that length pointing where the
/// rounding left it: the surface turns through an angle along it, its normal there is not the
/// patch's, and no offset of the face is regular. The ends meet within the zone of the first
/// (the side the face's vertex stands for); the curves' bounds from the surface are taken
/// after, so they carry the move. Only the sides `free` names (the start, the end) are looked
/// at: one crossed by a curve across stays as the curve takes it.
pub(super) fn met_ends(
    surface: NurbsSurface<3>,
    strands: &[Strand],
    free: [bool; 2],
    zone: f64,
) -> Result<NurbsSurface<3>, PatchError> {
    let net = surface.points();
    let (nu, nv) = (net.nrows(), net.ncols());
    let mut points = net.points().to_vec();
    let mut moved = false;
    for ((s, row), _) in [(0.0, 0), (1.0, nu.saturating_sub(1))]
        .into_iter()
        .zip(free)
        .filter(|(_, f)| *f)
    {
        let ends: Vec<Point3> = strands
            .iter()
            .map(|c| c.point(s))
            .collect::<Result<_, _>>()?;
        let Some((&first, rest)) = ends.split_first() else {
            continue;
        };
        if rest.is_empty() || rest.iter().any(|p| p.distance(first) > zone) {
            continue;
        }
        for slot in points.iter_mut().skip(row * nv).take(nv) {
            *slot = [first.x, first.y, first.z];
        }
        moved = true;
    }
    if !moved {
        return Ok(surface);
    }
    let net = Net::new(nu, nv, points).map_err(PatchError::Surface)?;
    surface.with_points(net).map_err(PatchError::Surface)
}

/// A loft's curves in their exact forms, each turned to run as the one before, and the
/// parameters across (the running mean distance between neighbours at equal shares of their
/// lengths, over 1).
pub(super) fn loft_strands(
    sides: &[PatchSide],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Strand>, Vec<f64>), PatchError> {
    let m = sides.len();
    if !(MIN_CURVES..=MAX_CURVES).contains(&m) {
        return Err(PatchError::Refused(PatchRefusal::Curves { us: m, vs: 0 }));
    }
    let zone = doc.resolution().zone().mm();
    let mut rails: Vec<NurbsCurve<3>> = Vec::with_capacity(m);
    for (k, side) in sides.iter().enumerate() {
        let mut form = form_of(k, side, zone, false, ArcForm::Exact)?;
        if let Some(before) = rails.last() {
            let [a0, a1] = super::ends(before)?;
            let [b0, b1] = super::ends(&form)?;
            if b0.distance(a0) + b1.distance(a1) > b1.distance(a0) + b0.distance(a1) {
                form = form.reversed();
            }
        }
        rails.push(form);
    }
    let mut strands: Vec<Strand> = rails
        .into_iter()
        .map(|rail| {
            let work = unit(&homogeneous(&rail)?)?;
            Ok(Strand {
                rail,
                work,
                own: vec![0.0, 1.0],
                point: false,
                given: None,
            })
        })
        .collect::<Result<_, PatchError>>()?;
    run_by_length(&mut strands, Across::Lines, zone, budget, stop)?;
    joints_met(&mut strands, budget, stop)?;
    let shares: Vec<f64> = (0..=LOFT_SAMPLES)
        .map(|i| i as f64 / LOFT_SAMPLES as f64)
        .collect();
    let mut points = Vec::with_capacity(m);
    for s in &strands {
        let own = if s.given.is_some() {
            shares.clone()
        } else {
            pace::own_at(&s.rail, &shares, zone, budget, stop)?
        };
        points.push(
            own.iter()
                .map(|&x| s.point(x))
                .collect::<Result<Vec<_>, _>>()?,
        );
    }
    let mut v_at = vec![0.0];
    for w in points.windows(2) {
        let [a, b] = w else {
            return Err(defect("a pair of curves"));
        };
        let mut sum = 0.0;
        for (p, q) in a.iter().zip(b) {
            sum += p.distance(*q);
        }
        let step = sum / (LOFT_SAMPLES + 1) as f64;
        if step.is_nan() || step <= zone {
            return Err(PatchError::Refused(PatchRefusal::Touching {
                u: v_at.len() - 1,
                v: v_at.len(),
            }));
        }
        v_at.push(v_at.last().copied().unwrap_or(0.0) + step);
    }
    let total = v_at.last().copied().unwrap_or(1.0);
    for v in &mut v_at {
        *v /= total;
    }
    if let Some(l) = v_at.last_mut() {
        *l = 1.0;
    }
    Ok((strands, v_at))
}

/// The surface of a loft's skin (homogeneous, polynomial in four dimensions).
pub(super) fn skin_surface(skin: &NurbsSurface<4>) -> Result<NurbsSurface<3>, PatchError> {
    let (nu, nv) = (skin.points().nrows(), skin.points().ncols());
    from_net(
        skin.knot_vector(ParamAxis::U).clone(),
        skin.knot_vector(ParamAxis::V).clone(),
        nu,
        nv,
        skin.points().points(),
    )
}

/// The face of a loft's skin surface and each curve's proved bound from its iso-curve.
///
/// A curve is bounded between the nodes `(x, s)` of `placed`, the surface's parameter and the
/// curve's, where a maker changed the curves before the skin and says where they went. Then
/// nothing else holds the surface to the curves as given, so each has to be proved within the
/// zone.
///
/// # Errors
///
/// [`PatchRefusal::PastTolerance`] where a curve of `placed` isn't.
#[allow(clippy::too_many_arguments)]
pub(super) fn loft_face_of(
    surface: NurbsSurface<3>,
    strands: &[Strand],
    v_at: &[f64],
    placed: Option<&[Vec<(f64, f64)>]>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<LoftCurvesFaces>, PatchError> {
    let doc = *cx.doc;
    let accuracy = accuracy_of(strands, doc)?;
    let mut curves = Vec::with_capacity(strands.len());
    let eighths: Vec<(f64, f64)> = (0..=LOFT_NODES)
        .map(|i| i as f64 / LOFT_NODES as f64)
        .map(|x| (x, x))
        .collect();
    let knots = surface.knots(ParamAxis::U);
    for (k, (c, &v)) in strands.iter().zip(v_at).enumerate() {
        let at = match placed {
            Some(placed) => placed.get(k).ok_or(defect("a loft's nodes"))?,
            None => &eighths,
        };
        let nodes = if c.given.is_some() {
            paced_through(c, at, knots, budget, stop)?
        } else {
            at.clone()
        };
        let on = |x| [x, v];
        let reached = bound(&surface, c, &nodes, on, accuracy, budget, stop)?;
        if placed.is_some() && !within(&[reached], accuracy.length().mm()) {
            let refused = PatchRefusal::PastTolerance { bound: reached };
            return Err(PatchError::Refused(refused));
        }
        curves.push(reached);
    }
    if strands.iter().any(|c| c.given.is_some()) && !within(&curves, accuracy.length().mm()) {
        let zero = SpanBound::Bounded(Length::from_mm(0.0));
        return Err(PatchError::Refused(PatchRefusal::PastTolerance {
            bound: curves.iter().fold(zero, |a, b| worse(a, *b)),
        }));
    }
    let domain = surface.domain();
    let made = face(&held(surface), &Bound::Box(domain), cx)?;
    Ok(Made {
        body: made.body,
        faces: LoftCurvesFaces {
            face: made.faces,
            curves,
        },
    })
}

/// Nodes a loft's curve is bounded between.
pub(super) const LOFT_NODES: usize = 8;

/// One curve of the network, turned so its crossings rise.
#[derive(Clone)]
pub(super) struct Strand {
    /// The given form, turned.
    rail: NurbsCurve<3>,
    /// Its homogeneous form on `[0, 1]`.
    pub(super) work: NurbsCurve<4>,
    /// Its own crossing parameters on `[0, 1]`, one for each curve of the other family, the
    /// ends exactly 0 and 1 (a point's are the common parameters).
    own: Vec<f64>,
    /// A side collapsed to a point.
    point: bool,
    /// Where the rail is a refit that runs by its length, the curve as given it is of
    /// ([`pace`]): the one the surface is proved against.
    given: Option<Arc<Paced>>,
}

impl Strand {
    /// A side collapsed to a point: its parameters are set to the common ones once known.
    fn collapsed(rail: NurbsCurve<3>) -> Result<Self, PatchError> {
        let work = pace::point_on(&rail, None)?;
        Ok(Self {
            rail,
            work,
            own: Vec::new(),
            point: true,
            given: None,
        })
    }

    /// The rail's parameter at the unit parameter `s`.
    fn rail_at(&self, s: f64) -> f64 {
        let d = self.rail.domain();
        if s >= 1.0 {
            d.max()
        } else {
            d.min() + (d.max() - d.min()) * s
        }
    }

    /// The unit parameters the strand is placed through (the pin's `place_nodes`): its own
    /// crossings, or with one crossing its ends, so it runs whole, and the crossing between
    /// where it is partway. `count`: the length of the family's [`nodes`].
    fn nodes(&self, count: usize) -> Vec<f64> {
        match (count, self.own.as_slice()) {
            (c, own) if c == own.len() => own.to_vec(),
            (3, &[s]) => vec![0.0, s, 1.0],
            _ => vec![0.0, 1.0],
        }
    }

    /// The rail's point at the unit parameter `s`.
    pub(super) fn point(&self, s: f64) -> Result<Point3, PatchError> {
        super::at(&self.rail, self.rail_at(s))
    }

    /// The first and second derivatives by the unit parameter at `s`, from inside the strand
    /// at its end `e`.
    fn derivatives(&self, s: f64, e: usize) -> Result<[[f64; 3]; 2], PatchError> {
        let d = self.rail.domain();
        let w = d.max() - d.min();
        let side = if e == 0 {
            Approach::Above
        } else {
            Approach::Below
        };
        let [_, r1, r2] = self
            .rail
            .derivs::<3>(self.rail_at(s), side)
            .map_err(|_| defect("a strand's derivatives"))?;
        Ok([r1.map(|x| x * w), r2.map(|x| x * w * w)])
    }
}

/// The `family`'s strands run by their lengths, each crossing at its share of the length; those
/// that make the same surface as they are stay ([`pace::by_length`], which says what `across`
/// is), scaled to a first weight of 1.
///
/// perf: every curve is measured (32 steps a span between its knots, nine speeds a step and six for each halving); an
/// uneven one is refitted.
fn run_by_length(
    family: &mut [Strand],
    across: Across,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PatchError> {
    let members: Vec<_> = family.iter().map(|s| (&s.rail, &s.work)).collect();
    let runs = pace::by_length(&members, across, zone, budget, stop)?;
    for (s, run) in family.iter_mut().zip(runs) {
        match run {
            Run::Kept => {}
            Run::Point(work) => s.work = work,
            Run::Refit(paced) => {
                for x in s.own.iter_mut().filter(|x| **x > 0.0 && **x < 1.0) {
                    *x = paced.share_of(*x)?;
                }
                s.rail = paced.curve.clone();
                s.work = homogeneous(&s.rail)?;
                s.given = Some(Arc::from(paced));
            }
        }
        if let Some(first) = s.work.points().first() {
            s.work = scaled(&s.work, 1.0 / first[3])?;
        }
    }
    Ok(())
}

/// [`scx_nurbs::one_knot_for_one_place`] on curves that run by their length, for [`BREAK_GAP`] as a
/// share of the curve: a share is a length over the whole length, each with the rounding of the
/// coordinates it is summed from (a few `1e-15` of an edge 147 long, 200 from the origin). That is
/// 1e-10 on a curve 100 long, so two joints drawn apart stay two.
///
/// Only the form that is blended changes. A curve that runs by its length moves by no more than its
/// knot, as a share of its length: 1e-7 on a curve 1e5 long, and that for each curve after the first
/// in a chain. The sheet is proved against the curves as given, so its bounds hold the move.
pub(super) fn one_knot_for_one_place(
    family: &mut [&mut NurbsCurve<4>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PatchError> {
    scx_nurbs::one_knot_for_one_place(family, BREAK_GAP, &mut |n| pace::pay(budget, stop, n))
}

/// [`one_knot_for_one_place`] on the forms of `family` that are blended.
fn joints_met(family: &mut [Strand], budget: &mut Budget, stop: &Stop) -> Result<(), PatchError> {
    let mut works: Vec<_> = family.iter_mut().map(|s| &mut s.work).collect();
    one_knot_for_one_place(&mut works, budget, stop)
}

/// What a sheet through `strands` is certified to: the zone, half of it with one that is a refit.
fn accuracy_of<'s>(
    strands: impl IntoIterator<Item = &'s Strand>,
    doc: Document,
) -> Result<Accuracy, PatchError> {
    if strands.into_iter().any(|s| s.given.is_some()) {
        super::target_by_length(doc)
    } else {
        target(doc)
    }
}

/// What a family is blended across `others`, the strands across it: [`Across::Lines`] where each of
/// them is a line or a point.
fn across_of(
    others: &[Strand],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Across, PatchError> {
    let lines = pace::all_lines(others.iter().map(|s| &s.rail), zone, budget, stop)?;
    Ok(match (lines, others.len()) {
        (true, _) => Across::Lines,
        (false, 1) => Across::One,
        (false, _) => Across::Curves,
    })
}

/// The common parameters a family's strands are placed through (the pin's `place_nodes`): the
/// common parameters `at` of its crossings where there are two or more; crossing one curve,
/// the whole of `[0, 1]` with that crossing between where it is partway (at an end it stands
/// for that end).
fn nodes(at: &[f64]) -> Vec<f64> {
    match *at {
        [x] if x > 0.0 && x < 1.0 => vec![0.0, x, 1.0],
        [_] | [] => vec![0.0, 1.0],
        _ => at.to_vec(),
    }
}

/// The crossing (its index in `at`) at each of [`nodes`]`(at)`, `None` at a node no curve
/// crosses (an end of a strand across one curve).
fn crossed_at(at: &[f64]) -> Vec<Option<usize>> {
    nodes(at)
        .iter()
        .map(|x| at.iter().position(|y| y == x))
        .collect()
}

/// The network: both families turned, their crossings and common parameters.
#[derive(Clone)]
struct Network {
    us: Vec<Strand>,
    vs: Vec<Strand>,
    /// The common parameters along `u`, one for each v-curve.
    u_at: Vec<f64>,
    /// The common parameters along `v`, one for each u-curve.
    v_at: Vec<f64>,
    /// The crossing points, `cross[k][l]` the middle of u-curve `k`'s and v-curve `l`'s
    /// points there.
    cross: Vec<Vec<Point3>>,
    /// Which of the curves given each strand of the two families is.
    order: [Vec<usize>; 2],
    /// The u-curves are rings round a tube ([`rings`]).
    round: Option<rings::Round>,
    /// How the curves of a family run where the network is placed again ([`again`]): `[u, v]`.
    maps: [Option<Vec<Monotone>>; 2],
}

/// The network of the forms: crossings found, curves turned, ends checked (module docs).
fn network(
    cu: &[NurbsCurve<3>],
    dv: &[NurbsCurve<3>],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Network, PatchError> {
    let (m, n) = (cu.len(), dv.len());
    // A side collapsed to a point (the pin's `PointCurve`): one at most, the first or last of
    // its family; the curves the other way run from it.
    let pu: Vec<bool> = cu.iter().map(|c| collapsed(c, zone)).collect();
    let pv: Vec<bool> = dv.iter().map(|c| collapsed(c, zone)).collect();
    let point = match (
        pu.iter().position(|p| *p),
        pv.iter().position(|p| *p),
        pu.iter().chain(&pv).filter(|p| **p).count(),
    ) {
        (_, _, 0) => None,
        (Some(k), None, 1) => Some((0, k, m)),
        (None, Some(l), 1) => Some((1, l, n)),
        _ => return Err(PatchError::Refused(PatchRefusal::PointMisplaced)),
    };
    // A family of one curve: a point is no side of it (the pin's `PointMisplaced`, a point
    // beside another curve of its own family, or with curves across from it to the far side).
    if (m == 1 || n == 1) && point.is_some() {
        return Err(PatchError::Refused(PatchRefusal::PointMisplaced));
    }
    if let Some((family, i, count)) = point
        && i != 0
        && i + 1 != count
    {
        let id = if family == 0 { i } else { m + i };
        return Err(PatchError::Refused(PatchRefusal::PointInside(id)));
    }
    // pairs[k][l]: the unit parameters on u-curve k and v-curve l. Where one is a point, the
    // crossing is the point itself, at the other's end there (its parameter along the point is
    // the common one, set below).
    let mut pairs = vec![vec![(0.0, 0.0); n]; m];
    for (k, c) in cu.iter().enumerate() {
        for (l, d) in dv.iter().enumerate() {
            let pair = match (pu.get(k).copied(), pv.get(l).copied()) {
                (Some(true), _) => (
                    0.0,
                    end_at(d, super::at(c, c.domain().min())?, zone)
                        .ok_or(PatchError::Refused(PatchRefusal::Touching { u: k, v: l }))?,
                ),
                (_, Some(true)) => (
                    end_at(c, super::at(d, d.domain().min())?, zone)
                        .ok_or(PatchError::Refused(PatchRefusal::Touching { u: k, v: l }))?,
                    0.0,
                ),
                _ => {
                    let found = crossings(c, d, zone, budget, stop)?
                        .ok_or(PatchError::Refused(PatchRefusal::Touching { u: k, v: l }))?;
                    let &[(s, t)] = found.as_slice() else {
                        return Err(PatchError::Refused(PatchRefusal::Crossings {
                            u: k,
                            v: l,
                            count: found.len(),
                        }));
                    };
                    (unit_of(c, s), unit_of(d, t))
                }
            };
            let slot = pairs
                .get_mut(k)
                .and_then(|r| r.get_mut(l))
                .ok_or(defect("a crossing's slot"))?;
            *slot = pair;
        }
    }
    let [u_order, v_order] = placed(&pairs, &pu, &pv);
    let (cu, dv) = (reordered(cu, &u_order), reordered(dv, &v_order));
    let (pu, pv) = (reordered(&pu, &u_order), reordered(&pv, &v_order));
    let pairs: Vec<Vec<(f64, f64)>> = reordered(&pairs, &u_order)
        .iter()
        .map(|r| reordered(r, &v_order))
        .collect();
    let given = |order: &[usize], k: usize| order.get(k).copied().unwrap_or(k);
    let mut us = Vec::with_capacity(m);
    // Across one v-curve (the pin's `build` with one curve across): no order along the
    // u-curves, so each runs as the one before, whole; the common parameter is the mean of
    // their crossings (`lone_mean`).
    if n == 1 {
        let mut forms: Vec<NurbsCurve<3>> = Vec::with_capacity(m);
        let mut own = Vec::with_capacity(m);
        for (k, c) in cu.iter().enumerate() {
            let &(mut s, _) = pairs
                .get(k)
                .and_then(|r| r.first())
                .ok_or(defect("a u-curve's crossing"))?;
            let mut form = c.clone();
            if let Some(before) = forms.last() {
                let [a0, a1] = super::ends(before)?;
                let [b0, b1] = super::ends(&form)?;
                if b0.distance(a0) + b1.distance(a1) > b1.distance(a0) + b0.distance(a1) {
                    form = form.reversed();
                    s = 1.0 - s;
                }
            }
            forms.push(form);
            own.push(s);
        }
        crossed_once(&forms, &mut own, m, zone)?;
        for (rail, s) in forms.into_iter().zip(own) {
            us.push(Strand {
                work: unit(&homogeneous(&rail)?)?,
                rail,
                own: vec![s],
                point: false,
                given: None,
            });
        }
    }
    for (k, c) in cu.into_iter().enumerate().filter(|_| n != 1) {
        let own: Vec<f64> = pairs
            .get(k)
            .ok_or(defect("a u-curve's crossings"))?
            .iter()
            .map(|p| p.0)
            .collect();
        us.push(if pu.get(k).copied().unwrap_or(false) {
            Strand::collapsed(c)?
        } else {
            strand(c, own, given(&u_order, k), zone)?
        });
    }
    let mut vs = Vec::with_capacity(n);
    for (l, d) in dv.into_iter().enumerate() {
        if m == 1 {
            let &(_, t) = pairs
                .first()
                .and_then(|r| r.get(l))
                .ok_or(defect("a v-curve's crossing"))?;
            vs.push(from_held(d, t, m + given(&v_order, l), zone)?);
            continue;
        }
        let own: Vec<f64> = pairs
            .iter()
            .map(|row| row.get(l).map(|p| p.1))
            .collect::<Option<_>>()
            .ok_or(defect("a v-curve's crossings"))?;
        vs.push(if pv.get(l).copied().unwrap_or(false) {
            Strand::collapsed(d)?
        } else {
            strand(d, own, m + given(&v_order, l), zone)?
        });
    }
    // Each curve by its length, but in a net of one curve carried along another, which is one
    // surface at any pace. The curves across are none of how a family runs where they are lines;
    // across one curve, the family's shared pace never is.
    let mut moved = |family: &[Strand]| {
        let rails: Vec<&NurbsCurve<3>> = family.iter().map(|s| &s.rail).collect();
        pace::translates(&rails, zone, budget, stop)
    };
    if !(m > 1 && n > 1 && moved(&us)? && moved(&vs)?) {
        let over_u = across_of(&vs, zone, budget, stop)?;
        let over_v = across_of(&us, zone, budget, stop)?;
        run_by_length(&mut us, over_u, zone, budget, stop)?;
        run_by_length(&mut vs, over_v, zone, budget, stop)?;
    }
    joints_met(&mut us, budget, stop)?;
    joints_met(&mut vs, budget, stop)?;
    // A point has no positions along it to average: it takes the common ones.
    let u_at = if n == 1 {
        vec![lone_mean(&us)]
    } else {
        common(us.iter().filter(|s| !s.point).map(|s| s.own.as_slice()), n)?
    };
    // Crossing one held u-curve, every v-curve starts on it: its common parameter is 0.
    let v_at = if m == 1 {
        vec![0.0]
    } else {
        common(vs.iter().filter(|s| !s.point).map(|s| s.own.as_slice()), m)?
    };
    for s in &mut us {
        if s.point {
            s.own.clone_from(&u_at);
        }
    }
    for s in &mut vs {
        if s.point {
            s.own.clone_from(&v_at);
        }
    }
    let mut cross = Vec::with_capacity(m);
    for c in &us {
        let mut row = Vec::with_capacity(n);
        for (l, d) in vs.iter().enumerate() {
            let k = cross.len();
            let (Some(&s), Some(&t)) = (c.own.get(l), d.own.get(k)) else {
                return Err(defect("a crossing's parameters"));
            };
            // at a point, the point itself, so the side stays collapsed
            row.push(if c.point {
                c.point(s)?
            } else if d.point {
                d.point(t)?
            } else {
                c.point(s)?.lerp(d.point(t)?, 0.5)
            });
        }
        cross.push(row);
    }
    Ok(Network {
        us,
        vs,
        u_at,
        v_at,
        cross,
        order: [u_order, v_order],
        round: None,
        maps: [None, None],
    })
}

/// The order each family is placed in (module docs, "Its side"; the pin's `build`): the u-curves
/// rising along the first v-curve given, as it is drawn, then the v-curves rising along the
/// first of the u-curves so placed, as that is drawn. `pairs[k][l]` holds where u-curve `k` and
/// v-curve `l` cross, on each; a curve collapsed to a point (`pu`, `pv`) has no order along it
/// and is passed over.
fn placed(pairs: &[Vec<(f64, f64)>], pu: &[bool], pv: &[bool]) -> [Vec<usize>; 2] {
    let along_v = pv.iter().position(|p| !p).map_or_else(Vec::new, |l| {
        pairs.iter().filter_map(|r| r.get(l).map(|p| p.1)).collect()
    });
    let u_order = rising(&along_v);
    let along_u = u_order
        .iter()
        .find(|k| pu.get(**k) == Some(&false))
        .and_then(|k| pairs.get(*k))
        .map_or_else(Vec::new, |r| r.iter().map(|p| p.0).collect());
    let v_order = rising(&along_u);
    [u_order, v_order]
}

/// The curves that cross another at `along` in their order along it.
fn rising(along: &[f64]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..along.len()).collect();
    let at = |k: &usize| along.get(*k).copied().unwrap_or(0.0);
    order.sort_by(|a, b| at(a).total_cmp(&at(b)));
    order
}

/// `items` in `order`.
fn reordered<T: Clone>(items: &[T], order: &[usize]) -> Vec<T> {
    order
        .iter()
        .filter_map(|&k| items.get(k).cloned())
        .collect()
}

/// `items`, one for each of `order`, back in the order given.
fn as_given<T: Clone>(items: &[T], order: &[usize]) -> Vec<T> {
    let mut at: Vec<(usize, &T)> = order.iter().copied().zip(items).collect();
    at.sort_by_key(|x| x.0);
    at.into_iter().map(|x| x.1.clone()).collect()
}

/// The strand of v-curve `index` across one held u-curve (the pin's `build` with one
/// conditioned u-curve): turned to run from its crossing, at unit parameter `t` on it, and
/// refused as [`PatchRefusal::MustStartOn`] where that is not its start (the crossing further
/// than the zone from it); it runs whole, its one crossing at 0.
fn from_held(rail: NurbsCurve<3>, t: f64, index: usize, zone: f64) -> Result<Strand, PatchError> {
    let d = rail.domain();
    let crossing = super::at(&rail, d.min() + (d.max() - d.min()) * t)?;
    let rail = if t > 0.5 { rail.reversed() } else { rail };
    let [start, _] = super::ends(&rail)?;
    if crossing.distance(start) > zone {
        return Err(PatchError::Refused(PatchRefusal::MustStartOn {
            v: index,
            u: 0,
        }));
    }
    Ok(Strand {
        work: unit(&homogeneous(&rail)?)?,
        rail,
        own: vec![0.0],
        point: false,
        given: None,
    })
}

/// Whether `c` is one point: every control point within `zone` of its start (`form_of`'s
/// test).
pub(super) fn collapsed(c: &NurbsCurve<3>, zone: f64) -> bool {
    let Some(a) = c.points().first() else {
        return false;
    };
    c.points().iter().all(|q| {
        let d = [q[0] - a[0], q[1] - a[1], q[2] - a[2]];
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() <= zone
    })
}

/// The unit parameter of the end of `c` within `zone` of `p`, the nearer where both are.
fn end_at(c: &NurbsCurve<3>, p: Point3, zone: f64) -> Option<f64> {
    let d = c.domain();
    let a = super::at(c, d.min()).ok()?.distance(p);
    let b = super::at(c, d.max()).ok()?.distance(p);
    if a <= zone && a <= b {
        Some(0.0)
    } else if b <= zone {
        Some(1.0)
    } else {
        None
    }
}

/// The unit parameter of `c`'s parameter `t`.
pub(super) fn unit_of(c: &NurbsCurve<3>, t: f64) -> f64 {
    let d = c.domain();
    ((t - d.min()) / (d.max() - d.min())).clamp(0.0, 1.0)
}

/// Curve `index`'s strand: turned so its crossings `own` rise (refused if they neither rise
/// nor fall), cut to run from its first crossing to its last where it runs on past either by
/// more than the zone (the pin's `network_params`: each curve runs from its first to its last
/// crossing, #24482), and its outer crossings set to 0 and 1.
fn strand(
    rail: NurbsCurve<3>,
    mut own: Vec<f64>,
    index: usize,
    zone: f64,
) -> Result<Strand, PatchError> {
    let rising = own.windows(2).all(|w| matches!(w, [a, b] if a < b));
    let falling = own.windows(2).all(|w| matches!(w, [a, b] if a > b));
    let rail = if rising {
        rail
    } else if falling {
        for s in &mut own {
            *s = 1.0 - *s;
        }
        rail.reversed()
    } else {
        return Err(PatchError::Refused(PatchRefusal::Order(index)));
    };
    let (Some(&first), Some(&last)) = (own.first(), own.last()) else {
        return Err(defect("a curve without crossings"));
    };
    let whole = Strand {
        work: unit(&homogeneous(&rail)?)?,
        rail,
        own,
        point: false,
        given: None,
    };
    let [start, end] = super::ends(&whole.rail)?;
    let past = |s: f64, e: Point3| Ok::<_, PatchError>(whole.point(s)?.distance(e) > zone);
    let (lo, hi) = (
        if past(first, start)? { first } else { 0.0 },
        if past(last, end)? { last } else { 1.0 },
    );
    let mut out = if lo == 0.0 && hi == 1.0 {
        whole
    } else {
        let range = Extent1d::new(whole.rail_at(lo), whole.rail_at(hi))
            .ok_or(defect("a strand's outer crossings in order"))?;
        let rail = whole.rail.trimmed(range).map_err(PatchError::Compatible)?;
        Strand {
            work: unit(&homogeneous(&rail)?)?,
            rail,
            own: whole.own.iter().map(|s| (s - lo) / (hi - lo)).collect(),
            point: false,
            given: None,
        }
    };
    if let Some(f) = out.own.first_mut() {
        *f = 0.0;
    }
    if let Some(l) = out.own.last_mut() {
        *l = 1.0;
    }
    Ok(out)
}

/// The means of the rows `own` (each of `count` rising parameters, the ends 0 and 1).
fn common<'a>(own: impl Iterator<Item = &'a [f64]>, count: usize) -> Result<Vec<f64>, PatchError> {
    let mut sum = vec![0.0; count];
    let mut rows = 0_usize;
    for row in own {
        if row.len() != count {
            return Err(defect("a row of crossings"));
        }
        for (s, x) in sum.iter_mut().zip(row) {
            *s += x;
        }
        rows += 1;
    }
    let mut at: Vec<f64> = sum.iter().map(|s| s / rows as f64).collect();
    if let Some(f) = at.first_mut() {
        *f = 0.0;
    }
    if let Some(l) = at.last_mut() {
        *l = 1.0;
    }
    if !at.windows(2).all(|w| matches!(w, [a, b] if a < b)) {
        return Err(defect("common parameters that do not rise"));
    }
    Ok(at)
}

/// An interval of a curve's parameter.
type Piece = (f64, f64);

/// A pair of pieces the search keeps: `convex` where the squared distance is proved convex
/// over it (one closest pair, found from anywhere in it), otherwise both pieces are within
/// the zone.
#[derive(Clone, Copy)]
struct Leaf {
    a: Piece,
    b: Piece,
    convex: bool,
}

/// The crossings of `a` and `b` within `zone`, as parameter pairs, or `None` past
/// [`MAX_LEAVES`] pieces (module docs).
fn crossings(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(f64, f64)>>, PatchError> {
    let span = |c: &NurbsCurve<3>| (c.domain().min(), c.domain().max());
    let mut leaves = Vec::new();
    if !search(a, b, zone, (span(a), span(b)), &mut leaves, budget, stop)? {
        return Ok(None);
    }
    let mut out = Vec::new();
    for run in runs(&leaves) {
        // Candidates: one closest pair a convex leaf, one a run of small leaves.
        let mut found: Vec<(f64, f64, f64)> = Vec::new();
        let small: Vec<Leaf> = run.iter().copied().filter(|l| !l.convex).collect();
        for leaf in run.iter().filter(|l| l.convex) {
            found.extend(closest(a, b, &[*leaf])?);
        }
        for part in runs(&small) {
            found.extend(closest(a, b, &part)?);
        }
        found.retain(|x| x.2 <= zone);
        // Candidates joined by points all within the zone are one crossing.
        let mut group: Vec<usize> = (0..found.len()).collect();
        for i in 0..found.len() {
            for j in i + 1..found.len() {
                let (Some(&x), Some(&y)) = (found.get(i), found.get(j)) else {
                    continue;
                };
                if joined(a, b, x, y, zone) {
                    union_find::join(&mut group, i, j);
                }
            }
        }
        for i in 0..found.len() {
            if union_find::root(&mut group, i) != i {
                continue;
            }
            let best = (0..found.len())
                .filter(|&j| union_find::root(&mut group, j) == i)
                .filter_map(|j| found.get(j).copied())
                .min_by(|x, y| x.2.total_cmp(&y.2));
            if let Some((s, t, _)) = best {
                out.push((s, t));
            }
        }
    }
    out.sort_by(|x, y| x.0.total_cmp(&y.0));
    Ok(Some(out))
}

/// Subdivides `start` (module docs): a pair of pieces further apart than the zone is
/// dropped, one whose squared distance is [`convex`] or whose pieces are both within the
/// zone is kept in `leaves`, the rest halved. `false` past [`MAX_LEAVES`].
fn search(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    zone: f64,
    start: (Piece, Piece),
    leaves: &mut Vec<Leaf>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    let boxed = |c: &NurbsCurve<3>, i: Piece| c.point_over(Ivl::new(i.0, i.1), Approach::Above);
    let mut stack = vec![start];
    while let Some((ia, ib)) = stack.pop() {
        budget.charge(1).map_err(PatchError::Exhausted)?;
        stop.check().map_err(|_| PatchError::Stopped)?;
        let (ba, bb) = (boxed(a, ia), boxed(b, ib));
        let mut gap = 0.0_f64;
        for (x, y) in ba.iter().zip(&bb) {
            let g = (x.lo - y.hi).max(y.lo - x.hi).max(0.0);
            gap += g * g;
        }
        // NaN (an enclosure not finite) keeps the pair.
        if gap.sqrt() > zone {
            continue;
        }
        let diag = |bx: &[Ivl; 3]| {
            let s: f64 = bx.iter().map(|i| (i.hi - i.lo) * (i.hi - i.lo)).sum();
            s.sqrt()
        };
        let mid = |i: Piece| 0.5 * (i.0 + i.1);
        let splits = |i: Piece| {
            let h = mid(i);
            h > i.0 && h < i.1
        };
        let (da, db) = (diag(&ba), diag(&bb));
        let small_a = da <= zone || !splits(ia);
        let small_b = db <= zone || !splits(ib);
        let keep = if small_a && small_b {
            Some(false)
        } else if convex(a, b, ia, ib) {
            Some(true)
        } else {
            None
        };
        if let Some(convex) = keep {
            leaves.push(Leaf {
                a: ia,
                b: ib,
                convex,
            });
            if leaves.len() > MAX_LEAVES {
                return Ok(false);
            }
        } else if !small_a && (small_b || db <= da) {
            let h = mid(ia);
            stack.push(((h, ia.1), ib));
            stack.push(((ia.0, h), ib));
        } else {
            let h = mid(ib);
            stack.push((ia, (h, ib.1)));
            stack.push((ia, (ib.0, h)));
        }
    }
    Ok(true)
}

/// Whether `g(s, t) = |a(s) - b(t)|^2 / 2` is proved strictly convex over `ia x ib`: both
/// curves once continuously differentiable there (no inner knot of multiplicity at their
/// degree) and the enclosure of its Hessian
/// `[[a'.a' + a''.F, -a'.b'], [-a'.b', b'.b' - b''.F]]`, `F = a - b`, positive definite for
/// every matrix in it. Then `g` has one minimum over the pair, the points within any distance
/// of each other are a convex set, and descent from anywhere in it finds the minimum.
fn convex(a: &NurbsCurve<3>, b: &NurbsCurve<3>, ia: Piece, ib: Piece) -> bool {
    let smooth = |c: &NurbsCurve<3>, i: Piece| {
        c.knot_vector()
            .breakpoints()
            .all(|(k, count)| k <= i.0 || k >= i.1 || count < c.degree())
    };
    if !(smooth(a, ia) && smooth(b, ib)) {
        return false;
    }
    let (pa, [a1, a2]) = a.jet_over::<Ivl, 2>(Ivl::new(ia.0, ia.1), Approach::Above);
    let (pb, [b1, b2]) = b.jet_over::<Ivl, 2>(Ivl::new(ib.0, ib.1), Approach::Above);
    let dot = |x: &[Ivl; 3], y: &[Ivl; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    let sq = |x: &[Ivl; 3]| x[0].sqr() + x[1].sqr() + x[2].sqr();
    let f = [pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]];
    let h11 = sq(&a1) + dot(&a2, &f);
    let h22 = sq(&b1) - dot(&b2, &f);
    let h12 = dot(&a1, &b1);
    if !(h11.lo > 0.0 && h22.lo > 0.0) {
        return false;
    }
    let det = Ivl::from(h11.lo) * Ivl::from(h22.lo) - h12.sqr();
    det.lo > 0.0
}

/// Whether every point between the candidates `x` and `y` (the box of their parameters) is
/// proved within `zone`: then they are one crossing.
fn joined(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    x: (f64, f64, f64),
    y: (f64, f64, f64),
    zone: f64,
) -> bool {
    let ivl = |p: f64, q: f64| Ivl::new(p.min(q), p.max(q));
    let pa = a.point_over(ivl(x.0, y.0), Approach::Above);
    let pb = b.point_over(ivl(x.1, y.1), Approach::Above);
    let far = (pa[0] - pb[0]).sqr() + (pa[1] - pb[1]).sqr() + (pa[2] - pb[2]).sqr();
    far.hi <= zone * zone
}

/// The runs of `leaves`: those touching on both curves, grouped.
fn runs(leaves: &[Leaf]) -> Vec<Vec<Leaf>> {
    let touch = |x: Piece, y: Piece| x.0 <= y.1 && y.0 <= x.1;
    let mut group: Vec<usize> = (0..leaves.len()).collect();
    for i in 0..leaves.len() {
        for j in i + 1..leaves.len() {
            let (Some(x), Some(y)) = (leaves.get(i), leaves.get(j)) else {
                continue;
            };
            if touch(x.a, y.a) && touch(x.b, y.b) {
                union_find::join(&mut group, i, j);
            }
        }
    }
    let mut runs: Vec<(usize, Vec<Leaf>)> = Vec::new();
    for (i, &leaf) in leaves.iter().enumerate() {
        let r = union_find::root(&mut group, i);
        match runs.iter_mut().find(|(g, _)| *g == r) {
            Some((_, v)) => v.push(leaf),
            None => runs.push((r, vec![leaf])),
        }
    }
    runs.into_iter().map(|(_, v)| v).collect()
}

/// The closest pair of points of `a` and `b` over a run of leaves: Gauss-Newton from the
/// leaf whose middles are closest, held within the run's box (a parameter at its end with
/// its step outward is held there and the other solved alone) and the step halved until the
/// distance falls; the parameters and the distance. Over one convex leaf this is its one
/// minimum.
fn closest(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    run: &[Leaf],
) -> Result<Option<(f64, f64, f64)>, PatchError> {
    let dist = |s: f64, t: f64| -> Result<f64, PatchError> {
        Ok(super::at(a, s)?.distance(super::at(b, t)?))
    };
    let mut best: Option<(f64, f64, f64)> = None;
    let (mut lo_a, mut hi_a, mut lo_b, mut hi_b) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for leaf in run {
        let (ia, ib) = (leaf.a, leaf.b);
        lo_a = lo_a.min(ia.0);
        hi_a = hi_a.max(ia.1);
        lo_b = lo_b.min(ib.0);
        hi_b = hi_b.max(ib.1);
        let (s, t) = (0.5 * (ia.0 + ia.1), 0.5 * (ib.0 + ib.1));
        let d = dist(s, t)?;
        if best.is_none_or(|x| d < x.2) {
            best = Some((s, t, d));
        }
    }
    let Some((mut s, mut t, mut d)) = best else {
        return Ok(None);
    };
    for _ in 0..CLOSEST_STEPS {
        let (pa, [da]) = a
            .jet::<1>(s, Approach::Above)
            .map_err(PatchError::Compatible)?;
        let (pb, [db]) = b
            .jet::<1>(t, Approach::Above)
            .map_err(PatchError::Compatible)?;
        let r = [pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]];
        // J = [da, -db]; solve (J^T J) x = -J^T r.
        let dot = |x: &[f64; 3], y: &[f64; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
        let (aa, ab, bb) = (dot(&da, &da), -dot(&da, &db), dot(&db, &db));
        let (ga, gb) = (dot(&da, &r), -dot(&db, &r));
        let det = aa * bb - ab * ab;
        if !(det.abs() > 0.0 && det.is_finite()) {
            break;
        }
        let (mut ds, mut dt) = (-(bb * ga - ab * gb) / det, -(aa * gb - ab * ga) / det);
        let held = |x: f64, step: f64, lo: f64, hi: f64| {
            (x <= lo && step < 0.0) || (x >= hi && step > 0.0)
        };
        match (held(s, ds, lo_a, hi_a), held(t, dt, lo_b, hi_b)) {
            (true, true) => break,
            (true, false) => (ds, dt) = (0.0, -gb / bb),
            (false, true) => (ds, dt) = (-ga / aa, 0.0),
            (false, false) => {}
        }
        let mut next = None;
        for _ in 0..CLOSEST_HALVINGS {
            let (ns, nt) = ((s + ds).clamp(lo_a, hi_a), (t + dt).clamp(lo_b, hi_b));
            let nd = dist(ns, nt)?;
            if nd < d {
                next = Some((ns, nt, nd));
                break;
            }
            (ds, dt) = (0.5 * ds, 0.5 * dt);
        }
        let Some(n) = next else {
            break;
        };
        (s, t, d) = n;
    }
    Ok(Some((s, t, d)))
}

/// The homogeneous curve `c` scaled by `f` (the same curve).
fn scaled(c: &NurbsCurve<4>, f: f64) -> Result<NurbsCurve<4>, PatchError> {
    if f == 1.0 {
        return Ok(c.clone());
    }
    let pts = c.points().iter().map(|p| p.map(|x| x * f)).collect();
    NurbsCurve::new(c.knot_vector().clone(), pts, None).map_err(PatchError::Compatible)
}

/// The homogeneous point of `c` at `s`.
fn at4(c: &NurbsCurve<4>, s: f64) -> Result<H, PatchError> {
    c.point(s, Approach::Above).map_err(PatchError::Compatible)
}

/// The curves of the exact surface where the crossings allow it (module docs): the u-curves
/// and v-curves scaled to agree in weight and the grid of crossings; `None` where they do not.
#[allow(clippy::type_complexity)]
fn exact(
    net: &Network,
    zone: f64,
) -> Result<Option<(Vec<NurbsCurve<4>>, Vec<NurbsCurve<4>>, Vec<H>)>, PatchError> {
    let (m, n) = (net.us.len(), net.vs.len());
    // wc[k][l], wd[k][l]: the weights at the common parameters.
    let mut wc = vec![vec![0.0; n]; m];
    let mut wd = vec![vec![0.0; n]; m];
    for (k, (c, &v)) in net.us.iter().zip(&net.v_at).enumerate() {
        for (l, (d, &u)) in net.vs.iter().zip(&net.u_at).enumerate() {
            let (hc, hd) = (at4(&c.work, u)?, at4(&d.work, v)?);
            if project(hc).distance(project(hd)) > zone {
                return Ok(None);
            }
            if let (Some(a), Some(b)) = (
                wc.get_mut(k).and_then(|r| r.get_mut(l)),
                wd.get_mut(k).and_then(|r| r.get_mut(l)),
            ) {
                *a = hc[3];
                *b = hd[3];
            }
        }
    }
    // a_k wc = b_l wd: a_0 = 1, b_l = wc[0][l] / wd[0][l], a_k = b_0 wd[k][0] / wc[k][0].
    let w = |t: &[Vec<f64>], k: usize, l: usize| t.get(k).and_then(|r| r.get(l)).copied();
    let mut b = Vec::with_capacity(n);
    for l in 0..n {
        let (Some(c), Some(d)) = (w(&wc, 0, l), w(&wd, 0, l)) else {
            return Err(defect("a crossing's weights"));
        };
        b.push(c / d);
    }
    let mut a = Vec::with_capacity(m);
    for k in 0..m {
        // a loft of rings: no curve across to agree with
        let Some(&b0) = b.first() else {
            a.push(1.0);
            continue;
        };
        let (Some(c), Some(d)) = (w(&wc, k, 0), w(&wd, k, 0)) else {
            return Err(defect("a crossing's weights"));
        };
        a.push(b0 * d / c);
    }
    for (k, &ak) in a.iter().enumerate() {
        for (l, &bl) in b.iter().enumerate() {
            let (Some(c), Some(d)) = (w(&wc, k, l), w(&wd, k, l)) else {
                return Err(defect("a crossing's weights"));
            };
            let (x, y) = (ak * c, bl * d);
            if (x - y).abs() > WEIGHT_AGREEMENT * x.abs().max(y.abs()) {
                return Ok(None);
            }
        }
    }
    let mut us = Vec::with_capacity(m);
    let mut grid = Vec::with_capacity(m * n);
    for (c, &ak) in net.us.iter().zip(&a) {
        let c = scaled(&c.work, ak)?;
        for &u in &net.u_at {
            grid.push(at4(&c, u)?);
        }
        us.push(c);
    }
    let mut vs = Vec::with_capacity(n);
    for (d, &bl) in net.vs.iter().zip(&b) {
        vs.push(scaled(&d.work, bl)?);
    }
    Ok(Some((us, vs, grid)))
}

/// `S = L1 + L2 - T` of the homogeneous u-curves `us` and v-curves `vs` on `[0, 1]`, crossing
/// at `grid` (`grid[k n + l]` u-curve `k`'s crossing with v-curve `l`) at the common
/// parameters `u_at` and `v_at` (module docs), held where `holds` says ("Held").
#[allow(clippy::too_many_arguments)]
fn blend(
    us: &[NurbsCurve<4>],
    vs: &[NurbsCurve<4>],
    grid: &[H],
    u_at: &[f64],
    v_at: &[f64],
    round: bool,
    holds: Option<&Holds<'_>>,
    beside: &mut BesideKnots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsSurface<3>, Tols), PatchError> {
    let (m, n) = (us.len(), vs.len());
    let mut tols = [[None; 2]; 2];
    if round {
        return Ok((
            blend_round(us, vs, grid, u_at, v_at, beside, budget, stop)?,
            tols,
        ));
    }
    let (l1, l2, t, e) = if let Some(h) = holds {
        let (parts, held) = held_parts(us, vs, grid, u_at, v_at, h, beside, budget, stop)?;
        tols = held;
        parts
    } else {
        let p = CROSS_DEGREE.min(n - 1);
        let cols = CompatibleCurves::from_curves(vs).map_err(PatchError::Compatible)?;
        let ku = knots_beside(u_at, p, [0, 0], us, beside, budget, stop)?;
        let l2 = interpolate_rows_on(&cols, &ku, u_at, &Edge::Point, &Edge::Point)
            .map_err(PatchError::Fit)?
            .swapped();
        let q = CROSS_DEGREE.min(m - 1);
        let rows = CompatibleCurves::from_curves(us).map_err(PatchError::Compatible)?;
        let kv = knots_beside(v_at, q, [0, 0], vs, beside, budget, stop)?;
        let l1 = interpolate_rows_on(&rows, &kv, v_at, &Edge::Point, &Edge::Point)
            .map_err(PatchError::Fit)?;
        // The tensor grid: row l along u, column k along v.
        let mut tensor = Vec::with_capacity(m * n);
        for l in 0..n {
            for k in 0..m {
                tensor.push(
                    *grid
                        .get(k * n + l)
                        .ok_or(defect("a crossing of the grid"))?,
                );
            }
        }
        let tensor = Net::new(n, m, tensor).map_err(PatchError::Surface)?;
        let t = interpolate_on(&tensor, &ku, &kv, u_at, v_at).map_err(PatchError::Fit)?;
        (l1, l2, t, None)
    };
    // L1 + L2 - T (+ E, the weighted residuals held both ways), in one space.
    let mut parts = vec![l1, l2, t];
    parts.extend(e);
    let surface = summed(parts, budget, stop)?;
    Ok((surface, tols))
}

/// [`blend`] round a tube ([`rings`]): the operator across the v-curves is periodic, the last
/// of them the first again, so the first and last columns of the surface's net are one.
fn blend_round(
    us: &[NurbsCurve<4>],
    vs: &[NurbsCurve<4>],
    grid: &[H],
    u_at: &[f64],
    v_at: &[f64],
    beside: &mut BesideKnots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsSurface<3>, PatchError> {
    let (m, n) = (us.len(), vs.len());
    let q = CROSS_DEGREE.min(m - 1);
    let rows = CompatibleCurves::from_curves(us).map_err(PatchError::Compatible)?;
    let kv = knots_beside(v_at, q, [0, 0], vs, beside, budget, stop)?;
    let l1 = interpolate_rows_on(&rows, &kv, v_at, &Edge::Point, &Edge::Point)
        .map_err(PatchError::Fit)?;
    let mut parts = vec![l1];
    if n > 0 {
        let cols = CompatibleCurves::from_curves(vs).map_err(PatchError::Compatible)?;
        let (knots, points, _) = cols.into_parts();
        parts.push(skin_round(&points, &knots, u_at)?);
        // the crossings along each u-curve, interpolated along v first
        let mut along = Vec::with_capacity(n);
        for l in 0..n {
            let column: Vec<H> = (0..m)
                .map(|k| grid.get(k * n + l).copied())
                .collect::<Option<_>>()
                .ok_or(defect("a crossing of the grid"))?;
            let c = fit::interpolate_on(&kv, &column, v_at, &End::Point, &End::Point)
                .map_err(|cause| {
                    PatchError::Fit(SurfaceFitError::Fit {
                        axis: ParamAxis::V,
                        cause,
                    })
                })?
                .into_curve()
                .map_err(PatchError::Compatible)?;
            along.push(c);
        }
        let along = CompatibleCurves::from_curves(&along).map_err(PatchError::Compatible)?;
        let (knots, points, _) = along.into_parts();
        parts.push(skin_round(&points, &knots, u_at)?);
    }
    let surface = match parts.as_slice() {
        [one] => skin_surface(one)?,
        _ => summed(parts, budget, stop)?,
    };
    let net = surface.points();
    let (nu, nv) = (net.nrows(), net.ncols());
    let mut points = net.points().to_vec();
    let first: Vec<[f64; 3]> = points.iter().take(nv).copied().collect();
    for (slot, p) in points.iter_mut().skip((nu - 1) * nv).zip(first) {
        *slot = p;
    }
    let net = Net::new(nu, nv, points).map_err(PatchError::Surface)?;
    surface.with_points(net).map_err(PatchError::Surface)
}

/// The curves on `along`, their control points `points` one curve after another, skinned round
/// `at` (0 to 1, the last curve the first again) by the periodic cubic; one curve and itself
/// again is constant round.
fn skin_round(points: &[H], along: &KnotVector, at: &[f64]) -> Result<NurbsSurface<4>, PatchError> {
    let per = along.point_count();
    let count = at.len().saturating_sub(1);
    let mut knots = None;
    let mut columns: Vec<Vec<H>> = Vec::with_capacity(per);
    for j in 0..per {
        let data: Vec<H> = points
            .iter()
            .skip(j)
            .step_by(per)
            .take(count)
            .copied()
            .collect();
        if let [one] = data.as_slice() {
            columns.push(vec![*one; CROSS_DEGREE + 1]);
            continue;
        }
        let c = fit::interpolate_periodic(&data, at, CROSS_DEGREE).map_err(|cause| {
            PatchError::Fit(SurfaceFitError::Fit {
                axis: ParamAxis::U,
                cause,
            })
        })?;
        columns.push(c.points().to_vec());
        if knots.is_none() {
            let c = c.into_curve().map_err(PatchError::Compatible)?;
            knots = Some(c.knot_vector().clone());
        }
    }
    let knots = match knots {
        Some(k) => k,
        None => KnotVector::new(CROSS_DEGREE, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0])
            .map_err(PatchError::Compatible)?,
    };
    let rows = knots.point_count();
    let mut net = Vec::with_capacity(rows * per);
    for i in 0..rows {
        for c in &columns {
            net.push(*c.get(i).ok_or(defect("a round skin's net"))?);
        }
    }
    let net = Net::new(rows, per, net).map_err(PatchError::Surface)?;
    NurbsSurface::new(knots, along.clone(), net, None).map_err(PatchError::Surface)
}

/// `parts` with the inner knots along `axis` that lie within [`KNOT_ROUNDING`] of one another
/// made the least of them. One part's own knots stay apart: a part that would lose one keeps all
/// of its knots.
///
/// The parts' knots are the curves' own and means of the common parameters, so one knot can come
/// a rounding apart from two parts. United as two, they leave a span no wider than that rounding,
/// whose normals mean nothing.
///
/// Paid before it is done: the knots read, and the points of a part whose knots move.
fn knots_met(
    parts: Vec<NurbsSurface<4>>,
    axis: ParamAxis,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<NurbsSurface<4>>, PatchError> {
    let count = parts.iter().map(|s| s.knots(axis).len()).sum();
    pace::pay(budget, stop, count)?;
    let mut all: Vec<f64> = parts
        .iter()
        .flat_map(|s| s.knot_vector(axis).interior_breakpoints().map(|(k, _)| k))
        .collect();
    all.sort_by(f64::total_cmp);
    all.dedup();
    let mut firsts: Vec<f64> = Vec::new();
    for x in all {
        if firsts.last().is_none_or(|f| x - f > KNOT_ROUNDING) {
            firsts.push(x);
        }
    }
    let met = |k: f64| {
        let first = firsts.partition_point(|f| *f <= k).checked_sub(1);
        match first.and_then(|i| firsts.get(i)) {
            Some(&f) if k < 1.0 && k - f <= KNOT_ROUNDING => f,
            _ => k,
        }
    };
    parts
        .into_iter()
        .map(|s| {
            let own = s.knot_vector(axis);
            let knots: Vec<f64> = own.knots().iter().map(|&k| met(k)).collect();
            let kept = own
                .knots()
                .windows(2)
                .zip(knots.windows(2))
                .all(|(a, b)| matches!((a, b), ([a, c], [b, d]) if a == c || b < d));
            if !kept || knots == own.knots() {
                return Ok(s);
            }
            pace::pay(budget, stop, s.points().points().len())?;
            let knots = KnotVector::new(own.degree(), knots).map_err(PatchError::Compatible)?;
            let (u, v) = match axis {
                ParamAxis::U => (knots, s.knot_vector(ParamAxis::V).clone()),
                ParamAxis::V => (s.knot_vector(ParamAxis::U).clone(), knots),
            };
            NurbsSurface::new(u, v, s.points().clone(), s.weights().cloned())
                .map_err(PatchError::Surface)
        })
        .collect()
}

/// `parts[0] + parts[1] - parts[2] + parts[3..]`, homogeneous and polynomial, made compatible
/// both ways: the rational surface of their sum.
fn summed(
    parts: Vec<NurbsSurface<4>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsSurface<3>, PatchError> {
    let parts = knots_met(parts, ParamAxis::U, budget, stop)?;
    let parts = knots_met(parts, ParamAxis::V, budget, stop)?;
    let all = CompatibleSurfaces::from_surfaces(ParamAxis::U, &parts)
        .map_err(PatchError::Surface)?
        .into_surfaces();
    let all = CompatibleSurfaces::from_surfaces(ParamAxis::V, &all)
        .map_err(PatchError::Surface)?
        .into_surfaces();
    let [l1, rest @ ..] = all.as_slice() else {
        return Err(defect("compatible surfaces"));
    };
    let size = (l1.points().nrows(), l1.points().ncols());
    if all
        .iter()
        .any(|x| (x.points().nrows(), x.points().ncols()) != size || x.is_rational())
    {
        return Err(defect("compatible nets of one size"));
    }
    let mut sum: Vec<H> = l1.points().points().to_vec();
    for (k, x) in rest.iter().enumerate() {
        // The third part is subtracted.
        let sign = if k == 1 { -1.0 } else { 1.0 };
        for (o, y) in sum.iter_mut().zip(x.points().points()) {
            for (a, b) in o.iter_mut().zip(y) {
                *a += sign * b;
            }
        }
    }
    from_net(
        l1.knot_vector(ParamAxis::U).clone(),
        l1.knot_vector(ParamAxis::V).clone(),
        size.0,
        size.1,
        &sum,
    )
}

/// The interpolant across `at` on `kv` (the operator `Pi` a skin is made with) of the
/// `values` at `at`, with the derivatives `ends[e]` (first, then second) held at end `e`: its
/// control points.
fn pi(kv: &KnotVector, at: &[f64], values: &[H], ends: [&[H]; 2]) -> Result<Vec<H>, PatchError> {
    let end = |d: &[H]| match *d {
        [] => End::Point,
        [d1] => End::Tangent { d1 },
        [d1, d2, ..] => End::Curvature { d1, d2 },
    };
    let [a, b] = ends;
    // One value held nowhere: the constant (`rows_across` of one curve).
    if let ([_], [value], [], []) = (at, values, a, b) {
        return Ok(vec![*value; kv.point_count()]);
    }
    fit::interpolate_on(kv, values, at, &end(a), &end(b))
        .map(|s| s.points().to_vec())
        .map_err(|cause| {
            PatchError::Fit(SurfaceFitError::Fit {
                axis: ParamAxis::U,
                cause,
            })
        })
}

/// The operator's knots across `at` at `degree`, with `ends[e]` derivatives held at end `e`;
/// across one held curve (`at` is `[0]`), one Bezier span on `[0, 1]` ([`rows_across`]).
fn across_knots(at: &[f64], degree: usize, ends: [usize; 2]) -> Result<KnotVector, PatchError> {
    if let [_] = at {
        let mut knots = vec![0.0; degree + 1];
        knots.extend(core::iter::repeat_n(1.0, degree + 1));
        return KnotVector::new(degree, knots).map_err(PatchError::Compatible);
    }
    fit::averaging(at, degree, ends[0], ends[1]).map_err(|cause| {
        PatchError::Fit(SurfaceFitError::Fit {
            axis: ParamAxis::U,
            cause,
        })
    })
}

/// The derivative curves of both ends.
fn derivatives(f: &Fields) -> impl Iterator<Item = &NurbsCurve<4>> {
    f.iter().flatten().flat_map(|(f, _)| f)
}

/// `curves` skinned across `at` on the operator's knots `kv`, the derivative curves `fields[e]`
/// held at end `e` (all made compatible with the curves first).
fn skin(
    curves: &[NurbsCurve<4>],
    fields: &[Option<Vec<NurbsCurve<4>>>; 2],
    at: &[f64],
    kv: &KnotVector,
) -> Result<NurbsSurface<4>, PatchError> {
    let count = curves.len();
    let mut all = curves.to_vec();
    let mut held = [None, None];
    for (f, slot) in fields.iter().zip(&mut held) {
        if let Some(f) = f {
            *slot = Some((f.len(), all.len()));
            all.extend(f.iter().cloned());
        }
    }
    let all = CompatibleCurves::from_curves(&all).map_err(PatchError::Compatible)?;
    let (knots, points, _) = all.into_parts();
    let per = knots.point_count();
    let rows = CompatibleCurves::new(
        knots,
        count,
        points
            .get(..count * per)
            .ok_or(defect("the rows"))?
            .to_vec(),
        None,
    )
    .map_err(PatchError::Compatible)?;
    let (edges, _) = held_edges(&points, per, held)?;
    let [start, end] = &edges;
    rows_across(&rows, at, kv, start, end)
}

/// `rows` interpolated across `at` on `kv` with the `start` and `end` edges held
/// (`interpolate_rows_on`). Across one held curve (`at` is `[0]`, the pin's `Across::new` of one
/// curve and its derivatives, whose lowest interpolant is their Taylor polynomial) it is the
/// polynomial of `degree` on `[0, 1]` with each control point's value and held derivatives at
/// 0: one Bezier span with `P1 = P0 + d1` (G1), or `P1 = P0 + d1 / 2`, `P2 = P0 + d1 + d2 / 2`
/// (G2). One curve held nowhere is constant across, at degree 1.
fn rows_across(
    rows: &CompatibleCurves<4>,
    at: &[f64],
    kv: &KnotVector,
    start: &Edge<4>,
    end: &Edge<4>,
) -> Result<NurbsSurface<4>, PatchError> {
    let [_] = at else {
        return interpolate_rows_on(rows, kv, at, start, end).map_err(PatchError::Fit);
    };
    let degree = kv.degree();
    let per = rows.knot_vector().point_count();
    // One curve held nowhere (a family of one curve across one held curve): the curve,
    // constant across, at degree 1.
    if let (Edge::Point, Edge::Point, 1) = (start, end, degree) {
        if rows.count() != 1 || rows.is_rational() {
            return Err(defect("one curve's rows"));
        }
        let mut net = Vec::with_capacity(per * 2);
        for p0 in rows.points() {
            net.extend([*p0, *p0]);
        }
        let kv = across_knots(at, 1, [0, 0])?;
        let net = Net::new(per, 2, net).map_err(PatchError::Surface)?;
        return NurbsSurface::new(rows.knot_vector().clone(), kv, net, None)
            .map_err(PatchError::Surface);
    }
    let (Edge::Held(ends), Edge::Point) = (start, end) else {
        return Err(defect("one held curve's edges"));
    };
    if rows.count() != 1 || ends.len() != per || rows.is_rational() {
        return Err(defect("one held curve's rows"));
    }
    let mut net = Vec::with_capacity(per * (degree + 1));
    for (p0, e) in rows.points().iter().zip(ends) {
        let add = |a: H, b: H, f: f64| -> H {
            let mut out = a;
            for (o, d) in out.iter_mut().zip(b) {
                *o += d * f;
            }
            out
        };
        match (e, degree) {
            (End::Tangent { d1 }, 1) => net.extend([*p0, add(*p0, *d1, 1.0)]),
            (End::Curvature { d1, d2 }, 2) => {
                net.extend([*p0, add(*p0, *d1, 0.5), add(add(*p0, *d1, 1.0), *d2, 0.5)]);
            }
            _ => return Err(defect("one held curve's order")),
        }
    }
    let kv = across_knots(at, degree, [degree, 0])?;
    let net = Net::new(per, degree + 1, net).map_err(PatchError::Surface)?;
    NurbsSurface::new(rows.knot_vector().clone(), kv, net, None).map_err(PatchError::Surface)
}

/// The order held at each end of a family.
fn orders(fields: &Fields) -> [usize; 2] {
    fields
        .each_ref()
        .map(|f| f.as_ref().map_or(0, |(f, _)| f.len()))
}

/// A field's value at each of `at`.
fn values_at(f: &NurbsCurve<4>, at: &[f64]) -> Result<Vec<H>, PatchError> {
    at.iter().map(|&x| at4(f, x)).collect()
}

/// A curve's first derivative at the end `e` of `[0, 1]`.
fn slope_at_end(f: &NurbsCurve<4>, e: usize) -> Result<H, PatchError> {
    let (x, side) = if e == 0 {
        (0.0, Approach::Above)
    } else {
        (1.0, Approach::Below)
    };
    let [_, d] = f.derivs::<2>(x, side).map_err(PatchError::Compatible)?;
    Ok(d)
}

/// A curve on `kv` with control points `ctrl`.
fn curve_on(kv: &KnotVector, ctrl: Vec<H>) -> Result<NurbsCurve<4>, PatchError> {
    NurbsCurve::new(kv.clone(), ctrl, None).map_err(PatchError::Compatible)
}

/// The held `L1`, `L2` and `T` ("Held" in the module docs), and with held curves of both
/// families the fitted weighted residuals `E` ("Held both ways"; the pin's `construct` from
/// its twists on, #23840): `L1` the u-curves skinned across `v` with the u-fields (their
/// coarse parts both ways) held, `L2` the v-curves likewise across `u`, `T` the rows `Pi_u` of
/// the grid (the v-fields' values there held at their ends) and of the u-fields' values at the
/// crossings (the twists held), skinned across `v` with the latter held. `Pi_u` and `Pi_v` are
/// the operators `L2` and `L1` are made with, so `L1 - T` vanishes on every v-curve and
/// `L2 - T` on every u-curve.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn held_parts(
    us: &[NurbsCurve<4>],
    vs: &[NurbsCurve<4>],
    grid: &[H],
    u_at: &[f64],
    v_at: &[f64],
    h: &Holds<'_>,
    beside: &mut BesideKnots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<
    (
        (
            NurbsSurface<4>,
            NurbsSurface<4>,
            NurbsSurface<4>,
            Option<NurbsSurface<4>>,
        ),
        Tols,
    ),
    PatchError,
> {
    let (m, n) = (us.len(), vs.len());
    let [hu, hv] = &h.across;
    let [pu, pv] = &h.places;
    // A corner where held curves of both families meet needs one tangent plane for the two
    // faces; checked before the cross curves are checked against each face, which would name
    // one of the two curves as leaving the other's face (the pin's order).
    for (eu, fu) in hu.iter().enumerate() {
        for (ev, fv) in hv.iter().enumerate() {
            let (Some(fu), Some(fv)) = (fu, fv) else {
                continue;
            };
            let (k, l) = (
                if eu == 0 { 0 } else { m - 1 },
                if ev == 0 { 0 } else { n - 1 },
            );
            let (Some(cu), Some(cv), Some(&x), Some(&y)) =
                (us.get(k), vs.get(l), u_at.get(l), v_at.get(k))
            else {
                return Err(defect("a held corner"));
            };
            creased_corner(cu, x, cv, y, [fu, fv], [k, m + l], budget, stop)?;
        }
    }
    let fu = network_holds(
        us,
        vs,
        u_at,
        v_at,
        hu,
        pu,
        [0, m],
        h.size,
        h.zone,
        beside,
        budget,
        stop,
    )?;
    let fv = network_holds(
        vs,
        us,
        v_at,
        u_at,
        hv,
        pv,
        [m, 0],
        h.size,
        h.zone,
        beside,
        budget,
        stop,
    )?;
    let tols = [
        [0, 1].map(|e| fu.get(e).and_then(|f| f.as_ref()).map(|f| f.1)),
        [0, 1].map(|e| fv.get(e).and_then(|f| f.as_ref()).map(|f| f.1)),
    ];
    let (ou, ov) = (orders(&fu), orders(&fv));
    let both = ou.iter().any(|o| *o > 0) && ov.iter().any(|o| *o > 0);
    // across one curve held nowhere, constant: degree 1 with its two rows the same
    let p = CROSS_DEGREE.min(n - 1 + ov.iter().sum::<usize>()).max(1);
    let q = CROSS_DEGREE.min(m - 1 + ou.iter().sum::<usize>());
    let ku = knots_beside(
        u_at,
        p,
        ov,
        us.iter().chain(derivatives(&fu)),
        beside,
        budget,
        stop,
    )?;
    let kv = knots_beside(
        v_at,
        q,
        ou,
        vs.iter().chain(derivatives(&fv)),
        beside,
        budget,
        stop,
    )?;
    // The twist at each corner both ways: the mean of the two fields' derivatives there.
    let mut twist = [[None::<H>; 2]; 2];
    if both {
        for (eu, a) in fu.iter().enumerate() {
            for (ev, b) in fv.iter().enumerate() {
                let (Some((a, _)), Some((b, _))) = (a, b) else {
                    continue;
                };
                let (Some(a), Some(b)) = (a.first(), b.first()) else {
                    return Err(defect("a field"));
                };
                let (du, dv) = (slope_at_end(a, ev)?, slope_at_end(b, eu)?);
                if let Some(slot) = twist.get_mut(eu).and_then(|r| r.get_mut(ev)) {
                    *slot = Some(core::array::from_fn(|i| {
                        f64::midpoint(
                            du.get(i).copied().unwrap_or(0.0),
                            dv.get(i).copied().unwrap_or(0.0),
                        )
                    }));
                }
            }
        }
    }
    // The twists at a field's two ends, as end derivatives across (none where not held).
    let twists = |own: usize, along_u: bool| -> [Vec<H>; 2] {
        core::array::from_fn(|e| {
            let t = if along_u {
                twist.get(own).and_then(|r| r.get(e))
            } else {
                twist.get(e).and_then(|r| r.get(own))
            };
            t.copied().flatten().into_iter().collect()
        })
    };
    // Each field's coarse part both ways: Pi of its values at the crossings and the twists.
    let coarse = |fields: &Fields, k: &KnotVector, at: &[f64], along_u: bool| {
        let mut out: [Option<Vec<NurbsCurve<4>>>; 2] = [None, None];
        for (e, (f, slot)) in fields.iter().zip(&mut out).enumerate() {
            let Some((f, _)) = f else { continue };
            let c = if both {
                let [a, b] = twists(e, along_u);
                let mut c = Vec::with_capacity(f.len());
                for g in f {
                    c.push(curve_on(k, pi(k, at, &values_at(g, at)?, [&a, &b])?)?);
                }
                c
            } else {
                f.clone()
            };
            *slot = Some(c);
        }
        Ok::<_, PatchError>(out)
    };
    let cu = coarse(&fu, &ku, u_at, true)?;
    let cv = coarse(&fv, &kv, v_at, false)?;
    let l1 = skin(us, &cu, v_at, &kv)?;
    let l2 = skin(vs, &cv, u_at, &ku)?.swapped();
    // T: Pi_u of each grid row with the v-fields' derivatives at its v held, then of each
    // u-field's values at the crossings with the twists held.
    let ends_at = |y: f64| -> Result<[Vec<H>; 2], PatchError> {
        let mut out = [Vec::new(), Vec::new()];
        for (f, slot) in fv.iter().zip(&mut out) {
            if let Some((f, _)) = f {
                *slot = f.iter().map(|g| at4(g, y)).collect::<Result<_, _>>()?;
            }
        }
        Ok(out)
    };
    let mut points = Vec::new();
    for (k, &y) in v_at.iter().enumerate() {
        let [a, b] = ends_at(y)?;
        points.extend(pi(
            &ku,
            u_at,
            grid.get(k * n..(k + 1) * n).ok_or(defect("a grid row"))?,
            [&a, &b],
        )?);
    }
    let mut held = [None, None];
    let per = ku.point_count();
    for (e, (f, slot)) in fu.iter().zip(&mut held).enumerate() {
        let Some((f, _)) = f else { continue };
        *slot = Some((f.len(), points.len() / per));
        let [a, b] = twists(e, true);
        for g in f {
            points.extend(pi(&ku, u_at, &values_at(g, u_at)?, [&a, &b])?);
        }
    }
    let t_rows = CompatibleCurves::new(
        ku.clone(),
        m,
        points
            .get(..m * per)
            .ok_or(defect("the rows of T"))?
            .to_vec(),
        None,
    )
    .map_err(PatchError::Compatible)?;
    let (t_edges, _) = held_edges(&points, per, held)?;
    let [start, end] = &t_edges;
    let t = rows_across(&t_rows, v_at, &kv, start, end)?;
    if !both {
        return Ok(((l1, l2, t, None), tols));
    }
    let e = weighted_part(
        &fu,
        &fv,
        &cu,
        &cv,
        (&ku, &kv),
        (u_at, v_at),
        (m, n),
        h.zone,
        stop,
    )?;
    Ok(((l1, l2, t, Some(e)), tols))
}

/// The weighted residuals held both ways, fitted (`weighted`, the pin's terms, corners and
/// `fit_weighted` call in `construct`).
#[allow(clippy::too_many_arguments)]
fn weighted_part(
    fu: &Fields,
    fv: &Fields,
    cu: &[Option<Vec<NurbsCurve<4>>>; 2],
    cv: &[Option<Vec<NurbsCurve<4>>>; 2],
    (ku, kv): (&KnotVector, &KnotVector),
    (u_at, v_at): (&[f64], &[f64]),
    (m, n): (usize, usize),
    zone: f64,
    stop: &Stop,
) -> Result<NurbsSurface<4>, PatchError> {
    let flag = |f: &Fields| f.each_ref().map(Option::is_some);
    let (hu, hv) = (flag(fu), flag(fv));
    // beta: the operator across's basis for the derivative at end `e`.
    let beta = |k: &KnotVector, at: &[f64], held: [bool; 2], e: usize| {
        let zero = vec![[0.0]; at.len()];
        let end = |x: usize| {
            if x == e {
                End::Tangent { d1: [1.0] }
            } else if held.get(x).copied().unwrap_or(false) {
                End::Tangent { d1: [0.0] }
            } else {
                End::Point
            }
        };
        fit::interpolate_on(k, &zero, at, &end(0), &end(1))
            .map_err(|_| defect("a weight across"))?
            .into_curve()
            .map_err(PatchError::Compatible)
    };
    let mut terms = Vec::new();
    let mut ub: Vec<f64> = vec![0.0, 1.0];
    let mut vb: Vec<f64> = vec![0.0, 1.0];
    let inner = |c: &NurbsCurve<4>| {
        let kv = c.knot_vector();
        let (lo, hi) = (kv.domain().min(), kv.domain().max());
        kv.knots()
            .iter()
            .copied()
            .filter(|&t| t > lo && t < hi)
            .collect::<Vec<_>>()
    };
    let mut tol_der = f64::INFINITY;
    for (along_u, fields, coarse, (k, at, held), (own, cross)) in [
        (true, fu, cu, (kv, v_at, hu), (hu, hv)),
        (false, fv, cv, (ku, u_at, hv), (hv, hu)),
    ] {
        for (e, (f, c)) in fields.iter().zip(coarse).enumerate() {
            let (Some((f, tol)), Some(c)) = (f, c) else {
                continue;
            };
            let (Some(field), Some(coarse)) = (f.first(), c.first()) else {
                return Err(defect("a field both ways"));
            };
            tol_der = tol_der.min(*tol);
            let b = beta(k, at, held, e)?;
            let (along, across) = if along_u {
                (&mut ub, &mut vb)
            } else {
                (&mut vb, &mut ub)
            };
            weighted::add_breaks(along, inner(field).into_iter().chain(inner(coarse)));
            weighted::add_breaks(across, b.knot_vector().knots().iter().copied());
            terms.push(Weighted {
                along_u,
                beta: b,
                field: field.clone(),
                coarse: coarse.clone(),
                family: own,
                crossing: cross,
            });
        }
    }
    weighted::add_breaks(&mut ub, u_at.iter().copied());
    weighted::add_breaks(&mut vb, v_at.iter().copied());
    // The corners, each with the width of its smallest cell: along each edge the fit's cross
    // derivative is off by at most CORNER_PEAK |rho'| times the cell, `rho'` the other field's
    // residual slope at the corner, kept within the fields' tolerance.
    let mut corners = Vec::new();
    for eu in (0..2).filter(|&e| hu.get(e).copied().unwrap_or(false)) {
        for ev in (0..2).filter(|&e| hv.get(e).copied().unwrap_or(false)) {
            let slope =
                |fields: &Fields, coarse: &[Option<Vec<NurbsCurve<4>>>; 2], e: usize, x: usize| {
                    let (Some(Some((f, _))), Some(Some(c))) = (fields.get(e), coarse.get(e)) else {
                        return Ok(0.0);
                    };
                    let (Some(f), Some(c)) = (f.first(), c.first()) else {
                        return Ok(0.0);
                    };
                    let (a, b) = (slope_at_end(f, x)?, slope_at_end(c, x)?);
                    Ok::<_, PatchError>(
                        a.iter()
                            .zip(&b)
                            .map(|(x, y)| (x - y) * (x - y))
                            .sum::<f64>()
                            .sqrt(),
                    )
                };
            let steep = slope(fu, cu, eu, ev)?.max(slope(fv, cv, ev, eu)?);
            corners.push(weighted::Corner {
                u: if eu == 0 { 0 } else { m - 1 },
                v: m + if ev == 0 { 0 } else { n - 1 },
                at: [ev as f64, eu as f64],
                cell: if steep > 0.0 {
                    tol_der / (weighted::CORNER_PEAK * steep)
                } else {
                    f64::INFINITY
                },
            });
        }
    }
    weighted::fit_weighted(&terms, &corners, ub, vb, [zone, tol_der], stop)
}

/// Whether every bound is within the zone.
fn within(bounds: &[SpanBound], zone: f64) -> bool {
    bounds
        .iter()
        .all(|b| matches!(b, SpanBound::Bounded(x) if x.mm() <= zone))
}

impl Network {
    /// How many numbers a copy of it reads, about: each strand's points twice and its crossings.
    fn numbers(&self) -> usize {
        let strands = self.us.iter().chain(&self.vs);
        strands
            .map(|s| 2 * s.work.points().len() + s.own.len())
            .sum::<usize>()
            + self.cross.iter().map(Vec::len).sum::<usize>()
    }

    /// The network's size: the diagonal of the box of its curves' points at 17 samples each
    /// (the pin's `size`, which `CURVATURE_TOL` is a share of for flat faces).
    fn size(&self) -> Result<f64, PatchError> {
        let mut hull = Hull3d::EMPTY;
        for s in self.us.iter().chain(&self.vs) {
            for i in 0..=SIZE_SAMPLES {
                hull.add(s.point(i as f64 / SIZE_SAMPLES as f64)?);
            }
        }
        Ok(hull.finish().map_or(f64::INFINITY, |b| b.size().length()))
    }

    /// Each curve's bound on the exact surface, between its crossings: u-curves first.
    fn certify_exact(
        &self,
        surface: &NurbsSurface<3>,
        accuracy: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<SpanBound>, PatchError> {
        let mut out = Vec::with_capacity(self.us.len() + self.vs.len());
        for (k, (c, &v)) in self.us.iter().zip(&self.v_at).enumerate() {
            // across one v-curve a u-curve runs whole, its own parameter the surface's
            let mut at = nodes(&self.u_at);
            if self.round.is_some() {
                // a ring has no straight correspondence to start from: a node at every knot
                let kv = c.rail.knot_vector();
                at.extend(kv.breakpoints().map(|(t, _)| unit_of(&c.rail, t)));
                at.extend(surface.knots(ParamAxis::U));
                at.sort_by(f64::total_cmp);
                at.dedup();
            }
            let nodes = alongside(c, &at, surface.knots(ParamAxis::U), budget, stop)?;
            out.push(self.bound_u(k, c, surface, &nodes, v, accuracy, budget, stop)?);
        }
        for (d, &u) in self.vs.iter().zip(&self.u_at) {
            // across one held u-curve a v-curve runs whole, its own parameter the surface's
            let nodes = alongside(
                d,
                &nodes(&self.v_at),
                surface.knots(ParamAxis::V),
                budget,
                stop,
            )?;
            out.push(bound(
                surface,
                d,
                &nodes,
                |x| [u, x],
                accuracy,
                budget,
                stop,
            )?);
        }
        Ok(out)
    }

    /// [`bound`] of the u-curve `k`, `c`, at the parameter `v`: a ring's is of the ring as it
    /// was given, not as it was cut ([`rings::Given`]).
    #[allow(clippy::too_many_arguments)]
    fn bound_u(
        &self,
        k: usize,
        c: &Strand,
        surface: &NurbsSurface<3>,
        nodes: &[(f64, f64)],
        v: f64,
        accuracy: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<SpanBound, PatchError> {
        match &self.round {
            Some(r) => r
                .given
                .get(k)
                .ok_or(defect("a ring as given"))?
                .bound(c, surface, nodes, v, accuracy, budget, stop),
            None => bound(surface, c, nodes, |x| [x, v], accuracy, budget, stop),
        }
    }
}

/// The proved bound of `strand`'s distance from `surface` over its nodes, each `(x, s)`: the
/// surface's parameter `x` along the curve (placed by `uv`) and the strand's unit parameter
/// `s`. A strand refitted to run by its length is bounded as it was given. Stops at the first piece past `accuracy` (its bound is returned).
fn bound(
    surface: &NurbsSurface<3>,
    strand: &Strand,
    nodes: &[(f64, f64)],
    uv: impl Fn(f64) -> [f64; 2],
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SpanBound, PatchError> {
    pace::pay(budget, stop, nodes.len())?;
    let (form, nodes): (_, Vec<(f64, f64)>) = match &strand.given {
        Some(paced) => (
            paced.form(),
            nodes
                .iter()
                .map(|&(x, s)| Ok((x, paced.given_at(s)?)))
                .collect::<Result<_, PatchError>>()?,
        ),
        None => (
            &strand.rail,
            nodes.iter().map(|&(x, s)| (x, strand.rail_at(s))).collect(),
        ),
    };
    let node = |(x, t): (f64, f64)| {
        let [u, v] = uv(x);
        Node {
            t,
            uv: Point2::new(u, v),
        }
    };
    let mut certificate = SpanCertificate::new(surface, form);
    let mut out = SpanBound::Bounded(Length::from_mm(0.0));
    for w in nodes.windows(2) {
        let [a, b] = w else {
            return Err(defect("a pair of nodes"));
        };
        let got = certificate.bound(node(*a), node(*b), accuracy, budget, stop)?;
        out = worse(out, got);
        if !matches!(out, SpanBound::Bounded(x) if x.mm() <= accuracy.length().mm()) {
            break;
        }
    }
    Ok(out)
}

/// The refitted surface (module docs): the surface, the bounds (u-curves first), the fit and
/// the held fields' tolerances. Each strand is placed by its monotone map, its ends run at the
/// strengths of the held curves they end on (`super::monotone`), and at a held curve the
/// strand's derivatives there are held exactly (G2 where that held curve is).
fn refit(
    net: &Network,
    accuracy: Accuracy,
    holds: Option<&Holds<'_>>,
    beside: &mut BesideKnots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsSurface<3>, Vec<SpanBound>, GordonFit, Tols), PatchError> {
    let zone = accuracy.length().mm();
    let factors = |family: usize| holds.map_or([1.0, 1.0], |h| h.factors(family));
    let held = |family: usize| {
        holds.map_or([None, None], |h| {
            [h.held(1 - family, 0), h.held(1 - family, 1)]
        })
    };
    let maps = |strands: &[Strand], at: &[f64], family: usize| {
        let at = nodes(at);
        strands
            .iter()
            .map(|s| Monotone::with_end_factors(&at, &s.nodes(at.len()), factors(family)))
            .collect::<Result<Vec<_>, _>>()
    };
    let [u_again, v_again] = &net.maps;
    let u_maps = match (&net.round, u_again) {
        (Some(r), _) => r.maps.clone(),
        (None, Some(maps)) => maps.clone(),
        (None, None) => maps(&net.us, &net.u_at, 0)?,
    };
    let v_maps = match v_again {
        Some(maps) => maps.clone(),
        None => maps(&net.vs, &net.v_at, 1)?,
    };
    let (u_crossed, v_crossed) = (crossed_at(&net.u_at), crossed_at(&net.v_at));
    let bases = [nodes(&net.u_at), nodes(&net.v_at)];
    let mut u_placed = Vec::with_capacity(net.us.len());
    for (k, (c, map)) in net.us.iter().zip(&u_maps).enumerate() {
        let at_cross = |j: usize| {
            let l = u_crossed.get(j).copied().flatten()?;
            net.cross.get(k).and_then(|r| r.get(l)).copied()
        };
        u_placed.push(Placed::new(c, map, &bases[0], at_cross)?);
    }
    let mut v_placed = Vec::with_capacity(net.vs.len());
    for (l, (d, map)) in net.vs.iter().zip(&v_maps).enumerate() {
        let at_cross = |j: usize| {
            let k = v_crossed.get(j).copied().flatten()?;
            net.cross.get(k).and_then(|r| r.get(l)).copied()
        };
        v_placed.push(Placed::new(d, map, &bases[1], at_cross)?);
    }
    let mut reached = SpanBound::Unbounded;
    // Each family's mesh (the pin's `fit_direction`, #24604): `REFIT_FIRST` equal spans an
    // interval between crossings, each span where a curve's refit misses its placement at the
    // quarter points or the midpoint split in half and the mesh graded, so only where a curve
    // needs it is it refitted finer; a family whose curve the certificate does not prove within
    // the zone is split whole (the other's curves stay as they are: the pin's fit refines each
    // direction's mesh on its own). More than `MAX_SPANS` spans a direction refuse.
    let [u_base, v_base] = &bases;
    let u_base = net.round.as_ref().map_or(u_base, |r| &r.base);
    let mut meshes = [
        Mesh::new(u_base, REFIT_FIRST)?,
        Mesh::new(v_base, REFIT_FIRST)?,
    ];
    loop {
        let [u_sites, v_sites] = [meshes[0].breaks()?, meshes[1].breaks()?];
        let mut cut = [vec![false; meshes[0].len()], vec![false; meshes[1].len()]];
        let [u_cut, v_cut] = &mut cut;
        let mut us = Vec::with_capacity(net.us.len());
        for p in &u_placed {
            let c = if net.round.is_some() {
                refitted_round(p, &u_sites)?
            } else {
                refitted(p, held(0), &u_sites, ParamAxis::U)?
            };
            p.misses(&c, &u_sites, zone, u_cut)?;
            us.push(c);
        }
        let mut vs = Vec::with_capacity(net.vs.len());
        for p in &v_placed {
            let c = refitted(p, held(1), &v_sites, ParamAxis::V)?;
            p.misses(&c, &v_sites, zone, v_cut)?;
            vs.push(c);
        }
        let mut split = false;
        for (mesh, cut) in meshes.iter_mut().zip(&cut) {
            if cut.contains(&true) {
                refine(mesh, cut, reached)?;
                split = true;
            }
        }
        if split {
            continue;
        }
        let mut grid = Vec::with_capacity(net.us.len() * net.vs.len());
        for row in &net.cross {
            grid.extend(row.iter().map(|&p| lift(p, 1.0)));
        }
        let (surface, tols) = blend(
            &us,
            &vs,
            &grid,
            &net.u_at,
            &net.v_at,
            net.round.is_some(),
            holds,
            beside,
            budget,
            stop,
        )?;
        let mut bounds = Vec::with_capacity(us.len() + vs.len());
        let mut failed = None;
        let mut round = SpanBound::Bounded(Length::from_mm(0.0));
        // perf: SD150. At a strength the placements bend, and the certificate halves each piece
        // between nodes until the linear correspondence is within the zone (about 64% of the
        // PF1822 coons op, 12.9x the pin, which checks by samples).
        for (k, ((c, map), &v)) in net.us.iter().zip(&u_maps).zip(&net.v_at).enumerate() {
            let nodes = mapped(map, &u_sites, &surface, ParamAxis::U, c, budget, stop)?;
            let b = net.bound_u(k, c, &surface, &nodes, v, accuracy, budget, stop)?;
            round = worse(round, b);
            bounds.push(b);
            if !within(&[b], zone) {
                failed = Some(0);
                break;
            }
        }
        if failed.is_none() {
            for ((d, map), &u) in net.vs.iter().zip(&v_maps).zip(&net.u_at) {
                let nodes = mapped(map, &v_sites, &surface, ParamAxis::V, d, budget, stop)?;
                let b = bound(&surface, d, &nodes, |x| [u, x], accuracy, budget, stop)?;
                round = worse(round, b);
                bounds.push(b);
                if !within(&[b], zone) {
                    failed = Some(1);
                    break;
                }
            }
        }
        reached = round;
        let Some(family) = failed else {
            let points = meshes[0].finest()?.max(meshes[1].finest()?);
            return Ok((
                surface,
                bounds,
                GordonFit::Refitted {
                    points: usize::try_from(points).map_err(|_| defect("a span count"))?,
                },
                tols,
            ));
        };
        let mesh = meshes.get_mut(family).ok_or(defect("a family's mesh"))?;
        let all = vec![true; mesh.len()];
        refine(mesh, &all, reached)?;
    }
}

/// `mesh` with the spans flagged in `cut` split and graded (the pin's `fit_direction` round):
/// [`PatchRefusal::PastTolerance`] at `reached` where a flagged span's half is below
/// `2 BREAK_GAP` (no finer break resolves anything) or the mesh passes [`MAX_SPANS`] spans.
fn refine(mesh: &mut Mesh<'_>, cut: &[bool], reached: SpanBound) -> Result<(), PatchError> {
    let past = PatchError::Refused(PatchRefusal::PastTolerance { bound: reached });
    let widths = mesh.widths()?;
    if widths
        .iter()
        .zip(cut)
        .any(|(w, c)| *c && w / 2.0 < 2.0 * BREAK_GAP)
    {
        return Err(past);
    }
    mesh.split(cut)?;
    mesh.grade(&[])?;
    if mesh.len() > MAX_SPANS {
        return Err(past);
    }
    Ok(())
}

/// Whether a refit of `per_span` points a span across `nodes` nodes stays within the pin's
/// [`MAX_SPANS`] a direction (the pin's `fit_direction`: more spans refuse).
fn refit_room(per_span: usize, nodes: usize) -> bool {
    per_span
        .checked_mul(nodes.saturating_sub(1).max(1))
        .is_some_and(|n| n <= MAX_SPANS)
}

/// `per_span` even steps across each span of `at`, every `at` itself (exactly), the last
/// included.
pub(super) fn samples(at: &[f64], per_span: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(at.len().saturating_sub(1) * per_span + 1);
    for w in at.windows(2) {
        if let [a, b] = w {
            for i in 0..per_span {
                let f = i as f64 / per_span as f64;
                out.push(if i == 0 { *a } else { a + (b - a) * f });
            }
        }
    }
    if let Some(&l) = at.last() {
        out.push(l);
    }
    out
}

/// The nodes `(x, phi(x))` of `strand` on `surface` along `axis`: `phi` the strand's monotone
/// map, at each site `x`, at each of the surface's knots along `axis` between the sites and at
/// the parameter where the strand reaches each of its rail's inner knots (the map's inverse).
///
/// The certificate cuts a segment where it crosses a knot line and places the cut by the line
/// between the nodes ([`SpanCertificate`]), which is exact only where the correspondence is
/// linear. A map at a strength is not, and a cut node is never moved again, so its error (the
/// map's bend over the node spacing, `h^2 phi'' |R'| / 8`) stood as the bound however far the
/// pieces beside it were halved. With a node on every knot line no segment is cut.
fn mapped(
    map: &Monotone,
    sites: &[f64],
    surface: &NurbsSurface<3>,
    axis: ParamAxis,
    strand: &Strand,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, PatchError> {
    let (Some(&lo), Some(&hi)) = (sites.first(), sites.last()) else {
        return Ok(Vec::new());
    };
    let d = strand.rail.domain();
    let width = d.max() - d.min();
    let mut xs: Vec<f64> = sites
        .iter()
        .copied()
        .chain(surface.knots(axis).iter().copied())
        .chain(
            strand
                .rail
                .knot_vector()
                .knots()
                .iter()
                .map(|&k| map.inverse((k - d.min()) / width)),
        )
        .filter(|&x| lo <= x && x <= hi)
        .collect();
    xs.sort_by(f64::total_cmp);
    xs.dedup();
    match &strand.given {
        Some(paced) => paced.nodes(&xs, |x| map.at(x), budget, stop),
        None => Ok(xs.into_iter().map(|x| (x, map.at(x))).collect()),
    }
}

/// The nodes of `strand` along a surface that runs as it does: at the parameters `at`, and for a
/// refitted one at its knots and the surface's `knots` too, cut as [`Paced::nodes`] says.
fn alongside(
    strand: &Strand,
    at: &[f64],
    knots: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, PatchError> {
    let at: Vec<(f64, f64)> = at.iter().map(|&x| (x, x)).collect();
    if strand.given.is_some() {
        paced_through(strand, &at, knots, budget, stop)
    } else {
        Ok(at)
    }
}

/// The nodes of the refitted `strand` along a surface it was moved on: between two of `at`, each
/// `(x, s)`, its parameter `s` runs straight in the surface's `x`. They stand at `at`, at the
/// surface's `knots` and at the strand's own, cut as [`Paced::nodes`] says.
fn paced_through(
    strand: &Strand,
    at: &[(f64, f64)],
    knots: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, PatchError> {
    let paced = strand.given.as_ref().ok_or(defect("a strand as given"))?;
    let (Some(&(lo, _)), Some(&(hi, _))) = (at.first(), at.last()) else {
        return Ok(Vec::new());
    };
    pace::pay(budget, stop, at.len() + paced.knots().len() + knots.len())?;
    let back: Vec<(f64, f64)> = at.iter().map(|&(x, s)| (s, x)).collect();
    let mut xs: Vec<f64> = at.iter().map(|n| n.0).collect();
    let own = paced.knots().iter().map(|&s| straight(&back, s));
    xs.extend(
        own.chain(knots.iter().copied())
            .filter(|x| lo < *x && *x < hi),
    );
    xs.sort_by(f64::total_cmp);
    xs.dedup();
    paced.nodes(&xs, |x| straight(at, x), budget, stop)
}

/// The second number at the first number `x`, straight between the pairs of `at`, which rise.
fn straight(at: &[(f64, f64)], x: f64) -> f64 {
    let i = at.partition_point(|n| n.0 <= x);
    match (i.checked_sub(1).and_then(|k| at.get(k)), at.get(i)) {
        // where the two are one parameter, to the bit: a break is looked up by it
        (Some(&(x0, s0)), Some(&(x1, s1))) if x0 == s0 && x1 == s1 => x,
        (Some(&(x0, s0)), Some(&(x1, s1))) => s0 + (x - x0) / (x1 - x0) * (s1 - s0),
        (Some(&(_, s)), None) | (None, Some(&(_, s))) => s,
        (None, None) => x,
    }
}

/// A refitted strand's ends: the curve it ends on held (`Some(true)` to G2) or not.
type Ends = [Option<bool>; 2];

/// A strand placed on the common parameter (module docs, "Refitted otherwise"): its monotone
/// map, and the shift that takes it onto each crossing point (the pin's `Placement::shift`):
/// the crossing less the strand's own point there, linear in the common parameter between
/// crossings, so the strand moves onto its crossings smoothly (a strand within the zone of
/// its crossings but not through them is moved, not kinked at each crossing). A node with no
/// crossing (an end of a strand across one curve) keeps the shift of the nearest crossing
/// (the pin's `lerp_between`: constant past the first and last crossings).
struct Placed<'s> {
    strand: &'s Strand,
    map: &'s Monotone,
    /// The nodes: the common parameters of the crossings and the ends.
    at: Vec<f64>,
    /// The crossing point at each node one crosses.
    cross: Vec<Option<Point3>>,
    /// The shift at each node.
    shift: Vec<Vec3>,
}

impl<'s> Placed<'s> {
    fn new(
        strand: &'s Strand,
        map: &'s Monotone,
        at: &[f64],
        at_cross: impl Fn(usize) -> Option<Point3>,
    ) -> Result<Self, PatchError> {
        let cross: Vec<Option<Point3>> = (0..at.len()).map(&at_cross).collect();
        let mut known: Vec<Option<Vec3>> = Vec::with_capacity(at.len());
        for (q, &x) in cross.iter().zip(at) {
            known.push(match q {
                Some(q) => Some(*q - strand.point(map.at(x))?),
                None => None,
            });
        }
        let first = known
            .iter()
            .flatten()
            .next()
            .copied()
            // a ring of a loft, crossed nowhere, stays where it is
            .unwrap_or(Vec3::new(0.0, 0.0, 0.0));
        let mut shift: Vec<Vec3> = Vec::with_capacity(at.len());
        for k in known {
            let s = k.unwrap_or_else(|| shift.last().copied().unwrap_or(first));
            shift.push(s);
        }
        Ok(Self {
            strand,
            map,
            at: at.to_vec(),
            cross,
            shift,
        })
    }

    /// The placed strand at the common parameter `x`: the crossing point at a node one
    /// crosses, else the strand at its map of `x` moved by the shift there.
    fn point(&self, x: f64) -> Result<Point3, PatchError> {
        if let Some(j) = self.at.iter().position(|&a| a == x) {
            if let Some(Some(q)) = self.cross.get(j) {
                return Ok(*q);
            }
            let s = self.shift.get(j).ok_or(defect("a node's shift"))?;
            return Ok(self.strand.point(self.map.at(x))? + *s);
        }
        let k = self
            .at
            .partition_point(|&a| a <= x)
            .saturating_sub(1)
            .min(self.at.len().saturating_sub(2));
        let (Some(&x0), Some(&x1), Some(&s0), Some(&s1)) = (
            self.at.get(k),
            self.at.get(k + 1),
            self.shift.get(k),
            self.shift.get(k + 1),
        ) else {
            return Err(defect("a span of crossings"));
        };
        let f = (x - x0) / (x1 - x0);
        Ok(self.strand.point(self.map.at(x))? + s0 * (1.0 - f) + s1 * f)
    }

    /// The shift's slope on the end span at end `e`: it adds to the strand's first derivative
    /// there (the pin's `Placement::ders_on`).
    fn slope(&self, e: usize) -> Vec3 {
        let k = if e == 0 {
            0
        } else {
            self.at.len().saturating_sub(2)
        };
        match (
            self.at.get(k),
            self.at.get(k + 1),
            self.shift.get(k),
            self.shift.get(k + 1),
        ) {
            (Some(&x0), Some(&x1), Some(&s0), Some(&s1)) if x1 > x0 => {
                (s1 - s0) * (1.0 / (x1 - x0))
            }
            _ => Vec3::new(0.0, 0.0, 0.0),
        }
    }

    /// Flags in `cut` each span between `sites` where `curve` (the strand's refit) is further
    /// than `zone` from the placed strand at one of the span's quarter points or its midpoint
    /// (the pin's `fit_direction` check at `SAMPLES`: a sampled check, not a bound; the
    /// certificate bounds the surface after).
    fn misses(
        &self,
        curve: &NurbsCurve<4>,
        sites: &[f64],
        zone: f64,
        cut: &mut [bool],
    ) -> Result<(), PatchError> {
        for (w, c) in sites.windows(2).zip(cut.iter_mut()) {
            let [a, b] = w else {
                return Err(defect("a span of sites"));
            };
            for f in SAMPLES {
                let x = a + (b - a) * f;
                if project(at4(curve, x)?).distance(self.point(x)?) > zone {
                    *c = true;
                    break;
                }
            }
        }
        Ok(())
    }
}

/// The strand refitted (module docs): its placed points (`placed`) at each site, the crossing
/// points at the common parameters, interpolated at its own degree; homogeneous with unit
/// weights. At an end on a held curve its derivatives there are held exactly, `R' phi'` (and
/// `R'' phi'^2 + R' phi''` for G2), `R` the strand on its unit parameter and `phi` its
/// placement at that curve's strength, at a degree that holds them: the held field is checked
/// against them and carries them (a fit through points only comes near them).
fn refitted(
    placed: &Placed<'_>,
    ends: Ends,
    sites: &[f64],
    axis: ParamAxis,
) -> Result<NurbsCurve<4>, PatchError> {
    let (strand, map) = (placed.strand, placed.map);
    let mut points = Vec::with_capacity(sites.len());
    for &x in sites {
        points.push(placed.point(x)?.to_array());
    }
    let mut held = [End::Point, End::Point];
    let mut order = 0;
    for (e, slot) in held.iter_mut().enumerate() {
        let Some(&Some(second)) = ends.get(e) else {
            continue;
        };
        let x = *(if e == 0 { sites.first() } else { sites.last() }).ok_or(defect("a site"))?;
        let [s, p1, p2] = map.jet(x);
        let [r1, r2] = strand.derivatives(s, e)?;
        let moved = placed.slope(e).to_array();
        let d1 = core::array::from_fn(|i| {
            r1.get(i).copied().unwrap_or(0.0) * p1 + moved.get(i).copied().unwrap_or(0.0)
        });
        *slot = if second {
            order = order.max(2);
            End::Curvature {
                d1,
                d2: core::array::from_fn(|i| {
                    let (a, b) = (
                        r1.get(i).copied().unwrap_or(0.0),
                        r2.get(i).copied().unwrap_or(0.0),
                    );
                    b * p1 * p1 + a * p2
                }),
            }
        } else {
            order = order.max(1);
            End::Tangent { d1 }
        };
    }
    // a placement at a strength is cubic on each interval (its end intervals at another
    // speed): a line placed so is a cubic, which a lower degree only comes near
    let placed_degree = if map.scaled() { 3 } else { 1 };
    let degree = strand
        .rail
        .degree()
        .max(placed_degree)
        .clamp(1, sites.len() - 1)
        .max(order + 1);
    let [start, end] = &held;
    let c = fit::interpolate(&points, sites, degree, start, end)
        .map_err(|cause| PatchError::Fit(SurfaceFitError::Fit { axis, cause }))?
        .into_curve()
        .map_err(PatchError::Compatible)?;
    homogeneous(&c)
}

/// A ring refitted: its placed points at the `sites` (the last the first again) by the
/// periodic cubic.
fn refitted_round(placed: &Placed<'_>, sites: &[f64]) -> Result<NurbsCurve<4>, PatchError> {
    let mut points = Vec::with_capacity(sites.len());
    for &x in sites.iter().take(sites.len().saturating_sub(1)) {
        points.push(placed.point(x)?.to_array());
    }
    let c = fit::interpolate_periodic(&points, sites, CROSS_DEGREE)
        .map_err(|cause| {
            PatchError::Fit(SurfaceFitError::Fit {
                axis: ParamAxis::U,
                cause,
            })
        })?
        .into_curve()
        .map_err(PatchError::Compatible)?;
    homogeneous(&c)
}

#[cfg(test)]
mod tests {
    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

    use super::{
        BREAK_GAP, KNOT_ROUNDING, PatchError, Strand, crossings, joints_met, samples, summed,
    };

    /// The Bezier curve of `points`.
    fn bezier(points: &[[f64; 3]]) -> NurbsCurve<3> {
        let p = points.len() - 1;
        let mut knots = vec![0.0; p + 1];
        knots.extend(vec![1.0; p + 1]);
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points.to_vec(), None).unwrap()
    }

    /// A cubic on `[0, 1]` with the inner `knots`, each held as often as it says.
    fn held_at(knots: &[(f64, usize)]) -> Strand {
        let mut all = vec![0.0; 4];
        for &(t, held) in knots {
            all.extend(core::iter::repeat_n(t, held));
        }
        all.extend([1.0; 4]);
        let kv = KnotVector::new(3, all).unwrap();
        let n = kv.point_count();
        let at = |i: usize| i as f64 / (n - 1) as f64;
        let points = (0..n).map(|i| [at(i), at(i) * at(i), 0.0]).collect();
        let rail = NurbsCurve::new(kv, points, None).unwrap();
        Strand {
            work: super::homogeneous(&rail).unwrap(),
            rail,
            own: vec![0.0, 1.0],
            point: false,
            given: None,
        }
    }

    /// The inner knots of each of `family` once they are one where they are one place.
    fn joined(family: &[&[(f64, usize)]]) -> Vec<Vec<(f64, usize)>> {
        let mut strands: Vec<Strand> = family.iter().map(|k| held_at(k)).collect();
        joints_met(&mut strands, &mut Budget::unlimited(), &Stop::new()).unwrap();
        for (s, given) in strands.iter().zip(family) {
            let rail: Vec<_> = s.rail.knot_vector().breakpoints().collect();
            assert_eq!(&rail[1..rail.len() - 1], *given, "the curve as given");
            assert_eq!(s.work.points().len(), s.rail.points().len());
        }
        let inner = |s: &Strand| {
            let all: Vec<_> = s.work.knot_vector().breakpoints().collect();
            all[1..all.len() - 1].to_vec()
        };
        strands.iter().map(inner).collect()
    }

    #[test]
    fn knots_a_rounding_apart_are_one_whatever_the_order_of_the_curves() {
        let (a, g) = (0.375, 0.8 * BREAK_GAP);
        // a chain: the first and the last lie further apart than a rounding
        let chain = [a, a + g, a + 2.0 * g];
        let held_of = |i: usize| if i == 1 { 3 } else { 1 };
        for o in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let knots = o.map(|i| [(chain[i], 2), (0.75, 1)]);
            let got = joined(&[&knots[0], &knots[1], &knots[2]]);
            assert_eq!(got, vec![vec![(a, 2), (0.75, 1)]; 3], "{o:?}");
            // the one held most often stays
            let held = o.map(|i| [(chain[i], held_of(i))]);
            let got = joined(&[&held[0], &held[1], &held[2]]);
            let want = o.map(|i| vec![(chain[1], held_of(i))]);
            assert_eq!(got, want, "{o:?}");
        }
    }

    #[test]
    fn knots_further_apart_or_of_one_curve_stay_as_they_are() {
        let a = 0.375;
        for (one, other) in [
            (vec![(a, 2)], vec![(a + 1.1 * BREAK_GAP, 2)]),
            // 1e-8 on a curve 100 long
            (vec![(a, 2)], vec![(a + 1e-10, 2)]),
            // a short piece of one curve, a knot of the other between its ends
            (
                vec![(a, 1), (a + BREAK_GAP, 1)],
                vec![(a + 0.5 * BREAK_GAP, 1)],
            ),
            // a piece so short that a rounding is much of it
            (
                vec![(a, 1), (a + 3.0 * BREAK_GAP, 1)],
                vec![(a - 0.9 * BREAK_GAP, 2)],
            ),
        ] {
            let want = vec![one.clone(), other.clone()];
            assert_eq!(joined(&[&one, &other]), want);
            let want = vec![other.clone(), one.clone()];
            assert_eq!(joined(&[&other, &one]), want);
        }
    }

    #[test]
    fn making_knots_one_is_paid_for_and_stopped() {
        let cost = |n: usize| {
            let at = |off: f64| -> Vec<_> {
                let t = |i: usize| (i as f64 / n as f64 + off, 2);
                (1..n).map(t).collect()
            };
            let (a, b) = (at(0.0), at(3e-15));
            let family = || vec![held_at(&a), held_at(&b)];
            let go = Stop::new();
            let mut budget = Budget::unlimited();
            joints_met(&mut family(), &mut budget, &go).unwrap();
            let cost = budget.used();
            let on =
                |grant: u64, stop: &Stop| joints_met(&mut family(), &mut Budget::new(grant), stop);
            assert!(on(cost, &go).is_ok());
            for less in [cost - 1, cost / 2, 0] {
                assert!(
                    matches!(on(less, &go), Err(PatchError::Exhausted(_))),
                    "{less} of {cost}"
                );
            }
            let stop = Stop::new();
            stop.set();
            assert!(matches!(on(u64::MAX, &stop), Err(PatchError::Stopped)));
            cost
        };
        let (one, four) = (cost(100), cost(400));
        assert!(3 * one < four && four < 5 * one, "{one}, {four}");
    }

    #[test]
    fn crossing_lines_are_one_convex_pair() {
        let a = bezier(&[[0.0, 0.0, 0.0], [2.0, 1.0, 1.0]]);
        let b = bezier(&[[0.0, 1.0, 0.0], [2.0, 0.0, 1.0]]);
        let mut budget = Budget::unlimited();
        let got = crossings(&a, &b, 1e-6, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        assert_eq!(budget.used(), 1);
        assert_eq!(got.len(), 1);
        assert!((got[0].0 - 0.5).abs() <= 1e-12 && (got[0].1 - 0.5).abs() <= 1e-12);
    }

    #[test]
    fn a_crossing_on_a_split_is_found_once() {
        // The parabola (2s - 1, (2s - 1)^2) is not convex against the line at the top level,
        // so the search halves both at 1/2, where they cross.
        let a = bezier(&[[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]]);
        let b = bezier(&[[0.0, -1.0, 0.0], [0.0, 1.0, 0.0]]);
        let mut budget = Budget::unlimited();
        let got = crossings(&a, &b, 1e-6, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        assert_eq!(got.len(), 1, "{got:?}");
        assert!((got[0].0 - 0.5).abs() <= 1e-9 && (got[0].1 - 0.5).abs() <= 1e-9);
        assert!(budget.used() < 100, "{}", budget.used());
    }

    #[test]
    fn overlapping_curves_run_past_the_leaves() {
        let a = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let b = bezier(&[[0.5, 0.0, 0.0], [1.5, 0.0, 0.0]]);
        let got = crossings(&a, &b, 1e-6, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(got.is_none());
    }

    /// A flat cubic by line patch whose cubic way has the inner `knots`.
    fn part(knots: &[f64]) -> NurbsSurface<4> {
        let ku = [&[0.0; 4], knots, &[1.0; 4]].concat();
        let ku = KnotVector::new(3, ku).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = ku.point_count();
        let points = ku
            .knots()
            .windows(3)
            .skip(1)
            .take(n)
            .flat_map(|w| {
                let x = w.iter().sum::<f64>() / 3.0;
                [[x, 0.0, 0.0, 1.0], [x, 1.0, 0.0, 1.0]]
            })
            .collect();
        NurbsSurface::new(ku, kv, Net::new(n, 2, points).unwrap(), None).unwrap()
    }

    /// The inner knots of the sum of `parts` and how often each is there.
    fn inner(parts: &[NurbsSurface<4>]) -> Vec<(f64, usize)> {
        let s = summed(parts.to_vec(), &mut Budget::unlimited(), &Stop::new()).unwrap();
        s.knot_vector(ParamAxis::U).interior_breakpoints().collect()
    }

    /// One knot that comes a rounding apart from two parts is one, as often as the part that has
    /// it most often has it.
    #[test]
    fn a_knot_a_rounding_apart_in_two_parts_is_one() {
        let half = 0.5_f64;
        let parts = [
            part(&[half.next_up()]),
            part(&[half, half]),
            part(&[half.next_down()]),
        ];
        assert_eq!(inner(&parts), [(half.next_down(), 2)]);
    }

    /// The knots of the parts and the points of a part that moves are paid before they are read:
    /// every smaller grant is exhausted, and a stop is a stop.
    #[test]
    fn the_sum_pays_for_the_knots_it_reads() {
        let half = 0.5_f64;
        let parts = vec![part(&[half]), part(&[half.next_up()]), part(&[])];
        let mut free = Budget::unlimited();
        summed(parts.clone(), &mut free, &Stop::new()).unwrap();
        let cost = free.used();
        assert!(cost > 0);
        let on = |grant| summed(parts.clone(), &mut Budget::new(grant), &Stop::new());
        on(cost).unwrap();
        for grant in 0..cost {
            assert!(
                matches!(on(grant), Err(PatchError::Exhausted(_))),
                "{grant}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let said = summed(parts.clone(), &mut Budget::unlimited(), &stop);
        assert!(matches!(said, Err(PatchError::Stopped)));
    }

    /// The same both ways, from either order of the parts, and never at the cost of an end knot:
    /// a knot a rounding inside an end stays where it is.
    #[test]
    fn knots_meet_both_ways_and_ends_stay() {
        let half = 0.5_f64;
        let parts = [part(&[half]), part(&[half.next_up()]), part(&[])];
        let across: Vec<_> = parts.iter().map(NurbsSurface::swapped).collect();
        let s = summed(across, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let knots: Vec<_> = s.knot_vector(ParamAxis::V).interior_breakpoints().collect();
        assert_eq!(knots, [(half, 1)]);
        let [a, b, c] = parts;
        assert_eq!(inner(&[c, b, a]), [(half, 1)]);
        let (first, last) = (f64::EPSILON, 1.0_f64.next_down());
        let ends = [part(&[first]), part(&[last]), part(&[])];
        assert_eq!(inner(&ends), [(first, 1), (last, 1)]);
    }

    /// Two knots of one part stay two however close, and so do knots of two parts that are close
    /// but further apart than roundings.
    #[test]
    fn close_knots_that_are_two_stay_two() {
        let half = 0.5_f64;
        let own = part(&[half, half.next_up()]);
        let line = part(&[]);
        assert_eq!(inner(&[own, line.clone(), line.clone()]).len(), 2);
        let near = half + 4.0 * KNOT_ROUNDING;
        let parts = [part(&[half]), part(&[near]), line];
        assert_eq!(inner(&parts), [(half, 1), (near, 1)]);
    }

    #[test]
    fn samples_hold_the_common_parameters_exactly() {
        let at = [0.0, 0.3, 1.0];
        let s = samples(&at, 8);
        assert_eq!(s.len(), 17);
        assert_eq!(s[0], 0.0);
        assert_eq!(s[8], 0.3);
        assert_eq!(s[16], 1.0);
    }
}
