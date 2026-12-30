// Written for solidcorex. Apache-2.0.
//! The sampled arms of stage 2's decision sites (row PF3627, research 105): the pin's seeds
//! and Newton for a vertex's foot on a NURBS face ([`DecisionSite::SurfaceFoot`]) and for the
//! middle foot of an edge's coincidence check against one
//! ([`DecisionSite::CoincidenceCheck`]), and (row PF3756) for where that edge meets the face
//! ([`DecisionSite::CurveSurfaceSeeds`]). Stage 4's piece read along a face's edge with no
//! closed form is read at the pin's coincidence samples ([`edge_coincides`],
//! [`DecisionSite::EdgeCoincidenceSampled`], row PF4447), and two touches of a fitted edge are one as
//! the curve is held ([`touch_as_held`], [`DecisionSite::OneTouchHeld`], row PF8742). Each takes the arm's licence, so none can be called
//! from a Prove arm. A refusal is the Prove arm's own ([`Refusal`]): the budget, the stop, a
//! surface's defect.
//!
//! [`DecisionSite::SurfaceFoot`]: scx_num::cert::DecisionSite::SurfaceFoot
//! [`DecisionSite::CoincidenceCheck`]: scx_num::cert::DecisionSite::CoincidenceCheck
//! [`DecisionSite::CurveSurfaceSeeds`]: scx_num::cert::DecisionSite::CurveSurfaceSeeds
//! [`DecisionSite::EdgeCoincidenceSampled`]: scx_num::cert::DecisionSite::EdgeCoincidenceSampled
//! [`DecisionSite::OneTouchHeld`]: scx_num::cert::DecisionSite::OneTouchHeld

use scx_brep::{EdgeId, Face};
use scx_curve::{Curve, CurveGapSamples, sampled_curve_curve_gap};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Licence, Mark, Proofs, Unproved};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_surface::{
    CurveSurfaceHit, Surface, SurfaceError, intersect_curve_ranged_sampled,
    intersect_curve_ranged_seeded,
};

use crate::classify::Reading;
use crate::contact::Refusal;
use crate::error::{BooleanDefect, BooleanError, NurbsSite};
use crate::geom::{FaceFoot, Side};

/// [`face_foot`](crate::geom::face_foot) in the sampled arm of `SurfaceFoot`: the foot on a
/// NURBS face is the pin's global point solve, seeds and Newton within `tol`
/// ([`Surface::invert_sampled`]), a local nearest only; any other kind's is the closed form
/// or certified search alike.
pub(crate) fn face_foot(
    licence: &Licence<'_>,
    face: Face<'_>,
    side: Side,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<FaceFoot>, Refusal> {
    budget.charge(1).map_err(|e| Refusal::of(e.into()))?;
    let operand = side.operand();
    let uv_box = face.uv_box().ok_or_else(|| {
        Refusal::of(BooleanError::Defect(BooleanDefect::NoUvBox {
            operand,
            face: face.id(),
        }))
    })?;
    let inv = face
        .surface()
        .invert_sampled(licence, p, None, Some(&uv_box), tol, budget, stop)
        .map_err(|e| {
            Refusal::of(BooleanError::of_surface(
                e,
                operand,
                face.id(),
                NurbsSite::SurfaceFoot,
            ))
        })?;
    Ok(inv.map(|inv| {
        let foot = inv.into_foot();
        FaceFoot {
            uv: foot.at,
            point: foot.point,
            distance: foot.distance,
            side: face.contains_uv(foot.at),
        }
    }))
}

/// The coincidence check of curve `c` over `ce` against surface `s` over `se` (`at`) in the
/// sampled arm of `CoincidenceCheck`: the certified range search with its middle foot by the
/// pin's seeds and Newton ([`intersect_curve_ranged_sampled`]); a surface's error is read by
/// `on_surface`.
pub(crate) fn coincidence(
    licence: &Licence<'_>,
    (c, ce, s, se): (&Curve, &Extent1d, &Surface, &Extent2d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    on_surface: impl FnOnce(SurfaceError) -> BooleanError,
) -> Result<Unproved<(Vec<CurveSurfaceHit>, bool)>, Refusal> {
    intersect_curve_ranged_sampled(licence, c, ce, s, se, res, budget, stop)
        .map_err(|e| Refusal::of(on_surface(e)))
}

/// A curve-surface search's meetings and whether they are the stretches of a curve read as
/// lying on the surface ([`scx_surface::intersect_curve_ranged`]'s flag).
type Found = (Vec<CurveSurfaceHit>, bool);

/// [`coincidence`] whose search, too, is in the sampled arm of `CurveSurfaceSeeds` (row
/// PF3756; `seeds` is that arm's licence, `licence` the coincidence check's): a curve the check
/// does not read as lying on a NURBS surface is met by the pin's seeds and Newton
/// ([`intersect_curve_ranged_seeded`]), not by the certified search. The value owes both
/// decisions, so it leaves only through both forks.
#[allow(clippy::too_many_arguments)]
pub(crate) fn seeded(
    licence: &Licence<'_>,
    seeds: &Licence<'_>,
    (c, ce, s, se): (&Curve, &Extent1d, &Surface, &Extent2d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    on_surface: impl FnOnce(SurfaceError) -> BooleanError,
) -> Result<Unproved<Unproved<Found>>, Refusal> {
    intersect_curve_ranged_seeded(licence, seeds, c, ce, s, se, res, budget, stop)
        .map(|found| found.map(|v| licence.unproved(v)))
        .map_err(|e| Refusal::of(on_surface(e)))
}

/// The sampled arm of the coincidence check on a NURBS surface (`licence` its licence), with
/// the search after it forked as the decision site `DecisionSite::CurveSurfaceSeeds` (row
/// PF3756) inside it, since that search reads the check's answer: [`coincidence`] under its
/// prove arm, [`seeded`] under its sampled arm. The seeds' mark, where that arm ran, rides out
/// with the value, for the caller to keep beside the check's. (The inner arm names its function
/// by the `sampled` path for the site lint's L7.)
#[allow(clippy::too_many_arguments, unused_qualifications)]
pub(crate) fn checked_then_seeded(
    proofs: Proofs,
    licence: &Licence<'_>,
    run: &mut (&mut Budget, &Stop),
    at: (&Curve, &Extent1d, &Surface, &Extent2d),
    res: Resolution,
    on_surface: impl Fn(SurfaceError) -> BooleanError + Copy,
) -> Result<Unproved<(Found, Option<Mark>)>, Refusal> {
    let mut seeds = None;
    let found = proofs
        .fork_decision(
            DecisionSite::CurveSurfaceSeeds,
            run,
            at,
            |run, at| coincidence(licence, at, res, run.0, run.1, on_surface),
            |run, li, at| crate::sampled::seeded(licence, li, at, res, run.0, run.1, on_surface),
        )?
        .settle_with(|mark| seeds = Some(mark));
    Ok(found.map(|v| (v, seeds)))
}

/// The sampled arm of stage 6's classification (row PF3304, `licence` its licence): every
/// piece's point read by the pin's ray fire ([`Reading::sampled`]), as the pin's Boolean
/// reads its rays' crossings with "Certify geometry" off (#25788).
pub(crate) fn classified(
    licence: &Licence<'_>,
    ops: crate::geom::Operands<'_>,
    ff: &crate::faceface::FaceFace,
    m: &crate::imprint::Imprint,
    run: &mut (&mut Budget, &Stop),
) -> Result<Unproved<crate::classify::Classes>, Refusal> {
    crate::classify::classify(ops, ff, m, Reading::sampled(licence), run.0, run.1)
        .map(|c| licence.unproved(c))
        .map_err(Refusal::of)
}

/// The sampled arm of `DecisionSite::OneTouchHeld` (row PF8742): yes. It is asked only where
/// [`crate::one_touch`] has shown that the curves as they are held touch once; that the true
/// curve of a fitted edge does too is what stays unproved.
#[allow(clippy::unnecessary_wraps)] // the fork's arm type
pub(crate) fn touch_as_held(licence: &Licence<'_>) -> Result<Unproved<bool>, Refusal> {
    Ok(licence.unproved(true))
}

/// The sampled arm of `DecisionSite::EdgeCoincidenceSampled` (row PF4447) beside the paired
/// path's proof in [`crate::faceface::runs_along`]: whether the piece of `curve` over `t`
/// runs along `side`'s edge `e` (`edge`) between `feet`, the feet of the piece's two ends, as
/// the pin's `global_coincidence_checker` reads a section against a face's edge in its edge
/// intersector (`intersect_edges_mut`): the piece's ends within `reach` of their drops on the
/// edge, then the gap between the drops by `curve_max_distance_between` at the larger degree
/// plus 3 even samples, `max_needed` the reach ([`sampled_curve_curve_gap`]; the pin's `this`
/// is the section, its `other` the edge, whose points are sampled). Nothing is proved.
///
/// Of two circles the places on the line of their centres are asked first, where circles in parallel planes
/// part most: farther there than the reach from the whole of the edge's circle, the piece does not run
/// along the edge, wherever the even samples fall (PF12533: two rims 1.006e-5 apart over a few degrees between them).
pub(crate) fn edge_coincides(
    licence: &Licence<'_>,
    (curve, t): (&Curve, Extent1d),
    (edge, feet, e, side): (&Curve, [f64; 2], EdgeId, Side),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<bool>, Refusal> {
    let no = |licence: &Licence<'_>| Ok(licence.unproved(false));
    let [s0, s1] = feet;
    let ends_on = [(t.min(), s0), (t.max(), s1)]
        .into_iter()
        .all(|(a, b)| curve.point(a).distance(edge.point(b)) <= reach);
    let Some(stretch) = Extent1d::new(s0.min(s1), s0.max(s1)) else {
        return no(licence);
    };
    if !ends_on {
        return no(licence);
    }
    if let (Curve::Circle(piece), Curve::Circle(other)) = (curve, edge)
        && let Some(gap) = crate::faceface::widest_bulge(piece, other, (curve, t), budget, stop)
            .map_err(|err| Refusal::of(crate::faceface::curve_failed(err, e, side)))?
        && gap > reach
    {
        return no(licence);
    }
    let gap = sampled_curve_curve_gap(
        licence,
        (edge, &stretch),
        (curve, &t),
        CurveGapSamples::coincidence(curve, edge),
        Some(reach),
        budget,
        stop,
    )
    .map_err(|err| Refusal::of(crate::faceface::curve_failed(err, e, side)))?;
    Ok(licence.unproved(gap.is_some_and(|g| g.mm() <= reach)))
}
