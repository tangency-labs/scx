// Written for solidcorex. Apache-2.0.
//! The intersection of two NURBS patches one of whose sides lies along the other, or touches
//! it (row PF693): the pin's answer from `find_boundary_start_points_under` and
//! `find_interior_curves`, for a pair the survey refuses.
//!
//! 1. [`rims`] finds the stretches of the sides that lie along the other patch, and the points
//!    where a side meets it.
//! 2. Each such point is a touch, the start of a curve, or a seam's closest approach to the
//!    other surface, which is neither ([`classify`]). The curves are
//!    marched from the starts first (the pin traces from its boundary start points before it
//!    searches the interior), except beside a shared region, where the march has no direction.
//!    A curve that runs into a stretch ends there at a node, and the stretch is split.
//! 3. The search of the rest is the survey's, over the parts of its pairs away from what is
//!    found ([`Candidates::leave_found`](super::Candidates::leave_found)). As in the pin it
//!    does not run after a stretch along which the surfaces coincide, unless a start is left.
//!    A pair the survey leaves undecided is searched as the pin searches its leaf pairs, by
//!    the local solve from its pieces' middles ([`interior`](super::interior)): a point that
//!    converges seeds the march, and a pair where none does is passed over.
//!
//! There is no answer, and the survey's refusal stands, when a side could not be decided, when
//! there is no stretch, touch or start, when a start is on no curve found, when a marched
//! curve runs along a stretch, and when the search of the rest refuses.
//!
//! Patches that share a region beside a stretch ([`region`](super::region)) have it in
//! [`Traced::coincident`], and the stretches round it are no curves.
//!
//! The answer is sampled, and owes `Owed::BoundaryCurve`, or `Owed::InteriorStart` where the
//! search of the rest left pairs undecided and searched them from their middles as the pin
//! does ([`interior`](super::interior), row PF1053 step 2), or `Owed::CoincidentPatches` with a
//! shared region: the stretches are ranges a search
//! gives, a stretch's kind is read at one point, a touch is told from a start by steps, and the
//! strip beside what is found is not searched.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Aim, Surface, point_curve_gap};

use super::loops::{Seed, Side, Site, Survey};
use super::march::{Along, Rule, march};
use super::net::{Net, up};
use super::pieces::PiecePair;
use super::region::{Region, SidesSay, foot, sides_say};
use super::rim_point::{Class, classify};
use super::rims::{
    ALL_SIDES, Cut, Kind, RimPoint, Rims, SideSet, Stretch, StretchEnd, are_parallel, in_contact,
    in_one_contact, is_an_end, is_within, normal, on_stretch, ordered, rims, rims_on, sides_touch,
};
use super::shared::{line_on, slope};
use super::touch_end::height_hessian;
use super::traced::{
    Branch, Certificate, CurveBound, End, Ends, Node, NodeKind, OnSurface, Rim, SharedRegion,
    Strip, Touch, Traced, WallSpans,
};
use super::{Known, before, settled};
use crate::error::SsiError;

/// A point the sides' search found where a curve of the intersection starts ([`Class::Start`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Start {
    pub(super) point: Point3,
    /// Whether the patches are compatible with a meeting there to rounding, a numerical check
    /// ([`RimPoint::meets`]). Otherwise the search
    /// stopped within the tolerance of the patch, where two nearly tangent patches are for a long
    /// way beside a curve's end, and nothing says that a curve of its own is there.
    pub(super) shown: bool,
    /// Its parameters on the two patches, in the pair's own order.
    pub(super) uv: [Point2; 2],
}

/// What the sides leave where they give no answer: every start found on them which is no part of
/// a stretch's contact ([`in_contact`]), in the order found (row PF7324).
pub(super) type Left = Vec<Start>;

/// The answer `t` held to the starts `left`: `None` where it has lost one (rows PF7324, PF7637).
/// A touch within `tol` of a start answers for it, and so does a curve through it ([`on_branch`]);
/// each answers for the starts it is at alone. A curve's end is no nearer a start for being within
/// the march's reach for a seed: a second crossing may start three tolerances on.
///
/// - An answer with no curve has lost every start none of its touches is at.
/// - An answer with a curve has lost a start the patches meet at ([`Start::shown`]) that is
///   decided to be on none of its curves, unless `joined` says that the start is in one contact
///   with the end of one ([`joined`]). Any other start it does not account for is neither shown to
///   be a meeting it lacks nor shown to be none: the answer stands and owes that
///   ([`Traced::start_unheld`]), beside whatever it owes already.
/// - A start in one contact with a curve's end owes the same. Tangent sides stay within the
///   tolerance for a way past a cusp and may go through the patch there more than once (the pin
///   reads one touch); that no second curve leaves the contact into the patches is not shown.
/// - An answer with a region is not asked: a start at the region's edge has no curve.
pub(super) fn held(
    mut t: Traced,
    left: &[Start],
    tol: f64,
    joined: impl Fn(&Start, &[Branch], &mut Budget) -> Result<bool, Cut>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    if !t.coincident.is_empty() {
        return Ok(Some(t));
    }
    for at in left {
        if t.touches
            .iter()
            .any(|x| (x.point - at.point).length() <= tol)
        {
            continue;
        }
        if t.branches.is_empty() {
            return Ok(None);
        }
        match on_branch(at.point, &t.branches, tol, budget, stop) {
            Ok(true) => {}
            Ok(false) if at.shown => match joined(at, &t.branches, budget) {
                Ok(true) => t.start_unheld = true,
                Ok(false) | Err(Cut::Undecided) => return Ok(None),
                Err(Cut::End(e)) => return Err(e),
            },
            Ok(false) | Err(Cut::Undecided) => t.start_unheld = true,
            Err(Cut::End(e)) => return Err(e),
        }
    }
    Ok(Some(t))
}

/// Whether `start` is in one contact with an end of one of `branches`, an answer of the pair: a
/// side that passes both is within `tol` of the other patch all the way between the two
/// ([`in_one_contact`]).
// perf: the closed forms' images again, and a pcurve for each end within `tol` of the side, for a
// start the patches meet at that is on no curve of an answer.
pub(super) fn joined(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    (res, tol): (Resolution, f64),
    start: &Start,
    branches: &[Branch],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let Sides { images, .. } = Sides::imaged([a, b], [ae, be]);
    let acc = [Accuracy::ZERO; 2];
    let pair = Pair::of([a, b], &images, [ae, be], acc, res, tol, Rule::CERTIFIED);
    let ends: Vec<(Point3, [Point2; 2])> = branches
        .iter()
        .flat_map(|b| {
            let (lo, hi) = b.curve.knot_vector().ends();
            let c = Curve::Nurbs(Arc::clone(&b.curve));
            let [pa, pb] = &b.pcurves;
            [lo, hi].map(|t| (c.point(t), pair.turned([pa.point(t), pb.point(t)])))
        })
        .collect();
    let tol = Length::from_mm(tol);
    in_one_contact(
        (pair.s, pair.e),
        (start.point, start.uv),
        &ends,
        res,
        tol,
        budget,
        stop,
    )
}

/// What the sides of the pair leave ([`Left`]) for an answer had without them, `kept` as in
/// [`trace`].
// perf: the sides' search and a classification of each point found, for an answer of a fitted
// form that holds a curve.
pub(super) fn starts(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    kept: Option<Sides>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Left, SsiError> {
    let tol = coincident(res, acc[0], acc[1]).mm();
    let Sides { images, found } = kept.unwrap_or_else(|| Sides::imaged([a, b], [ae, be]));
    let pair = Pair::of([a, b], &images, [ae, be], acc, res, tol, Rule::CERTIFIED);
    let found = match found {
        Found::Apart(f) | Found::Unsettled(f) => Some(f),
        Found::Read(f) => f,
        Found::Unread => pair.rims(budget, stop)?,
    };
    found.map_or_else(|| Ok(Left::new()), |f| pair.left(&f, budget, stop))
}

/// Where `s[0]` over `e[0]` meets `s[1]` over `e[1]`, from their sides first (module docs).
/// `gaps` is how far each stands from the surface it was fitted to, where it stands for one.
/// `Err` where this gives no answer, with what the sides leave ([`Left`]), unless the patches
/// are known to share a region: then they are refused at a point of it. Either order of the
/// operands gives the same bits.
///
/// `kept` is what [`rim_stretch`] read of the same pair, so the sides are not searched twice
/// (row PF3007); `None` reads them here.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set,
/// [`SsiError::Unresolved`] where a shared region's answer cannot be built.
pub(super) fn trace(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    gaps: Option<[f64; 2]>,
    res: Resolution,
    kept: Option<Sides>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<(Traced, Owed), Left>, SsiError> {
    let tol = coincident(res, acc[0], acc[1]).mm();
    let Sides { images, found } = kept.unwrap_or_else(|| Sides::imaged([a, b], [ae, be]));
    let pair = Pair::of([a, b], &images, [ae, be], acc, res, tol, Rule::CERTIFIED).fitted(gaps);
    let (found, apart) = match found {
        Found::Apart(found) => (Some(found), true),
        Found::Unsettled(found) => return pair.left(&found, budget, stop).map(Err),
        Found::Read(found) => (found, false),
        Found::Unread => (pair.rims(budget, stop)?, false),
    };
    let Some(found) = found else {
        return Ok(Err(Left::new()));
    };
    if !found.undecided.is_empty() {
        return pair.left(&found, budget, stop).map(Err);
    }
    let region = if apart {
        None
    } else {
        match pair.region(&found, budget, stop) {
            Ok(region) => region,
            Err(Cut::Undecided) => return pair.left(&found, budget, stop).map(Err),
            Err(Cut::End(e)) => return Err(e),
        }
    };
    let shared = region.as_ref().and_then(Region::witness);
    match (
        pair.answer_beside(found.clone(), region, budget, stop),
        shared,
    ) {
        (Ok((t, owed)), _) => Ok(Ok((widened(t, images.map(|i| i.map(|(_, d)| d))), owed))),
        // Known to share a region: no later search of the pair answers it.
        (Err(Cut::Undecided), Some(at)) => Err(SsiError::Unresolved {
            at,
            size: res.zone(),
        }),
        (Err(Cut::Undecided), None) => pair.left(&found, budget, stop).map(Err),
        (Err(Cut::End(e)), _) => Err(e),
    }
}

/// The stretches of the sides of `s[0]` over `e[0]` and of `s[1]` over `e[1]` that lie along
/// the other patch ([`rims`]), as curves over their ranges: the pin's boundary curves, which
/// its interior step finds before it searches the leaf pairs, and passes over the pairs near
/// them (`is_near_curve` in `find_interior_curves_from_node_pairs`). Unlike [`trace`], the
/// stretches are kept where a side is undecided: the pin keeps the boundary curves it found on
/// such a side too (row PF3638). Empty unless both have NURBS forms. The sides are met under
/// `rule`'s mode ([`Pair::proofs`], row PF4388).
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn rim_stretches(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Curve, Extent1d)>, SsiError> {
    let tol = coincident(res, acc[0], acc[1]).mm();
    let images = Sides::imaged([a, b], [ae, be]).images;
    let pair = Pair::of([a, b], &images, [ae, be], acc, res, tol, rule);
    let found = rims(
        pair.s,
        pair.e,
        res,
        Length::from_mm(tol),
        pair.rule,
        budget,
        stop,
    )?;
    Ok(found.map_or_else(Vec::new, |f| {
        f.stretches.into_iter().map(|s| (s.curve, s.over)).collect()
    }))
}

/// Whether [`Pair::touches_within`] holds the first touch along a side of the two nets to be
/// whole within `band`, or within the pair's coincidence where none is given, and whether
/// [`Pair::touches_alone`] holds it to be alone, the nets standing for no other surfaces; `None`
/// where the sides hold no touch.
#[cfg(test)]
pub(super) fn first_touch_is_whole(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    band: Option<f64>,
) -> Option<[bool; 2]> {
    let tol = coincident(res, acc[0], acc[1]).mm();
    let images = Sides::imaged([a, b], [ae, be]).images;
    let pair = Pair::of([a, b], &images, [ae, be], acc, res, tol, Rule::CERTIFIED);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let near = Length::from_mm(tol);
    let found = rims(pair.s, pair.e, res, near, pair.rule, &mut budget, &stop).ok()??;
    let touch = found.stretches.iter().find(|s| s.kind == Kind::Tangent)?;
    Some([
        pair.touches_within(touch, band.unwrap_or(tol)),
        pair.touches_alone(std::slice::from_ref(touch)),
    ])
}

/// The branch [`Pair::branch`] builds of the pair's one stretch, `None` where it has none or more.
#[cfg(test)]
pub(super) fn only_stretch(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    res: Resolution,
    rule: Rule,
) -> Option<Branch> {
    let acc = [Accuracy::ZERO; 2];
    let tol = coincident(res, acc[0], acc[1]).mm();
    let images = Sides::imaged([a, b], [ae, be]).images;
    let pair = Pair::of([a, b], &images, [ae, be], acc, res, tol, rule);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let near = Length::from_mm(tol);
    let found = rims(pair.s, pair.e, res, near, rule, &mut budget, &stop).ok()??;
    match &found.stretches[..] {
        [s] => pair.branch(s, [None, None]),
        _ => None,
    }
}

/// The along reading's answer (`Ok`), or the touch's point where it gives none (`Err`).
pub(super) type Reading = Result<(Traced, Owed), Point3>;

/// What [`rim_stretch`] read of a pair that holds no rim stretch, kept for [`trace`]: the
/// closed forms' images, and the sides where they were searched.
pub(super) struct Sides {
    images: [Option<(Surface, f64)>; 2],
    found: Found,
}

/// Whether the sides were searched ([`rims`]), and what that found (`None`: not both NURBS).
enum Found {
    Unread,
    Read(Option<Rims>),
    /// Searched, and whether they bound a region the patches share left undecided
    /// ([`Region::of`]): the sides give no answer.
    Unsettled(Rims),
    /// Searched, and decided to bound no region the patches share ([`Region::of`]).
    Apart(Rims),
}

impl Sides {
    /// The images of `s` over `e` ([`image`]), with the sides not searched yet.
    fn imaged([a, b]: [&Surface; 2], [ae, be]: [&Extent2d; 2]) -> Self {
        Self {
            images: [(a, ae), (b, be)].map(|(s, e)| image(s, e)),
            found: Found::Unread,
        }
    }

    /// What was `built` of the images, as an answer of the pair; `at` where that was left
    /// undecided.
    fn read(self, built: Result<(Traced, Owed), Cut>, at: Point3) -> Result<Reading, SsiError> {
        match built {
            Ok((t, owed)) => Ok(Ok((
                widened(t, self.images.map(|i| i.map(|(_, d)| d))),
                owed,
            ))),
            Err(Cut::Undecided) => Ok(Err(at)),
            Err(Cut::End(e)) => Err(e),
        }
    }
}

/// Whether `s[0]` over `e[0]` and `s[1]` over `e[1]` hold a rim stretch (row PF3007): a side
/// of one patch that lies along the other within the pair's coincidence and along a side of
/// the other too (two rims within the coincidence), along which the surfaces cross, and at
/// some point of which they touch: their normals parallel by the pin's limit
/// ([`are_parallel`](super::rims::are_parallel)) at a station, or their crossing turned over
/// between two stations ([`Pair::touching`]). The general survey and march trace such a pair
/// as crossing curves through the near-node the touch becomes once the rims stand a little
/// apart (a rod moved across a thread's rim by `1e-13..1e-9`), with bounds of millimetres;
/// the stretch is the curve there, and the pair is answered by the along reading instead,
/// decided before the survey runs. Two walls that cross along a shared rim at a small angle
/// all along it (a coil's wall and its start face extruded, sweeps case 561) touch nowhere,
/// and the survey answers them.
///
/// A certified test comes first ([`sides_touch`]): where no piece of a side of one patch has
/// a box within the coincidence of a piece of a side of the other with normal cones that may
/// hold parallel normals, the pair holds no rim stretch and its sides are not searched.
///
/// `Err` where the pair holds no rim stretch, or where the sides could not all be decided
/// (the general method then answers it, as without this step), with what was read for
/// [`trace`]; `Ok` with the along reading's answer, or with the touch's point where that
/// gives none.
///
/// The touch is read at stations along the stretch, and the stretch is a sampled range
/// ([`rims`]): the route is sampled, and so is the answer (`Owed::BoundaryCurve`). `rule` is
/// the march's, the arm of `DecisionSite::MarchCert` the pair is asked under: under its
/// sampled arm the curves from the starts are marched by the pin's span test and the rest of
/// the patches is searched by the pin's route ([`Pair::rest`], row PF4337).
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn rim_stretch(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    gaps: Option<[f64; 2]>,
    res: Resolution,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Reading, Sides>, SsiError> {
    // A closed-form surface is worked as its exact image over its extent, whose sides are
    // the iso curves the pin's surface gives as its boundary curves; the image's rounding is
    // added to what is found on it ([`widened`]).
    let tol = coincident(res, acc[0], acc[1]).mm();
    let mut sides = Sides::imaged([a, b], [ae, be]);
    let pair = Pair::of([a, b], &sides.images, [ae, be], acc, res, tol, rule).fitted(gaps);
    // Two patches that are one place over a region are asked for it before any search, as the
    // pin asks its `CoincidenceCheck` first (row PF6628): over the region the critical points
    // of the pair fill curves and areas, which the survey halves without end (a notch's top 1e-8
    // off a sheet's wall, cut by the wall's seam: over 60 s, or a refusal once it reached one it
    // could not decide). Chosen up front, by a side's point inside the other patch
    // ([`sides_say`]), for patches that are NURBS as given, whose region is proved
    // ([`Region::of`]); a closed form's image keeps the search first, which answers pairs of
    // spheres that the sides' answer leaves unresolved.
    //
    // The decision comes first and the building after it, each once: a region found is built
    // from, or the pair is refused at the region's own point, since the survey has no answer
    // for it; a pair decided to have none is answered from its rim stretch, or goes to the
    // survey with that decision kept for [`trace`].
    // perf: such a pair's sides are read here rather than after the survey, and are not read
    // again; one with no region (a side touching along the other to second order) pays them
    // before a survey that might have answered without.
    //
    // So are, under the sampled rule, two patches that touch along a side of both (row PF8168):
    // every point of it is a critical point of the pair, and the survey halves along all of it
    // only to refuse the pair, which the sides then answer. Not where a second line runs beside
    // the touch: that pair is the survey's.
    let first = pair.own
        && match sides_say(pair.s, pair.e, tol) {
            SidesSay::MayShare => true,
            SidesSay::Tangent => rule.samples(),
            SidesSay::Nothing => false,
        };
    if first {
        let found = match pair.rims(budget, stop)? {
            Some(found) if found.undecided.is_empty() => found,
            found => {
                sides.found = Found::Read(found);
                return Ok(Err(sides));
            }
        };
        let region = match pair.region(&found, budget, stop) {
            Ok(region) => region,
            Err(Cut::Undecided) => {
                // The sides give no answer: known here, so not asked again after the survey.
                let at = pair.touching(&found);
                sides.found = Found::Unsettled(found);
                return Ok(match at {
                    Some(at) => Ok(Err(at)),
                    None => Err(sides),
                });
            }
            Err(Cut::End(e)) => return Err(e),
        };
        let at = region
            .as_ref()
            .map_or_else(|| pair.touching(&found), Region::witness);
        let Some(at) = at else {
            // A side read tangent answers the pair here, before the survey, as the pin traces
            // its boundary start points before it searches the interior (`do_trace`; two pairs
            // of oval walls that meet along the line their seams share spent 1.3M units in the
            // survey). Only where nothing else meets beside the touch ([`Pair::touches_alone`],
            // row PF8455): the sides read a second line so near as a part of the touch, and it
            // would be lost without a word. Any other pair, and one with no answer, goes to the
            // survey as before.
            // perf: a pair the sides do not answer builds from them twice; the condition reads a
            // curvature enclosure at each station of the touch.
            if rule.samples() && pair.touches_alone(&found.stretches) {
                match pair.answer_beside(found.clone(), None, budget, stop) {
                    Ok((t, owed)) => {
                        let off = sides.images.map(|i| i.map(|(_, d)| d));
                        return Ok(Ok(Ok((widened(t, off), owed))));
                    }
                    Err(Cut::Undecided) => {}
                    Err(Cut::End(e)) => return Err(e),
                }
            }
            sides.found = Found::Apart(found);
            return Ok(Err(sides));
        };
        let built = pair.answer_beside(found, region, budget, stop);
        return Ok(Ok(sides.read(built, at)?));
    }
    let Some(on) = sides_touch(pair.s, pair.e, tol, budget, stop)? else {
        return Ok(Err(sides));
    };
    // Only the sides `sides_touch` leaves in may hold a rim stretch with a touch (a side left
    // out is proved in no pair that holds one): they are searched first, and where they hold
    // none the pair holds none; the rest are read by `trace` if it is reached. Where they
    // hold one, every side is read, as the along reading needs.
    // perf: the sides' search runs here, before the survey, on the sides `sides_touch` leaves
    // in, rim stretch or not; a pair that holds one searches those sides again with the rest
    // (row PF3007: run along a shared rim whose normals the cones cannot part, as a G1 or G2
    // join's, such pairs pay the search and then the survey as on main; a G2 round's rim on
    // its face about 2x main in pf1793, the slanted rods about 1.3x).
    let some = pair.rims_on(on, budget, stop)?;
    if decided(some.as_ref())
        .and_then(|f| pair.touching(f))
        .is_none()
    {
        if on == ALL_SIDES {
            sides.found = Found::Read(some);
        }
        return Ok(Err(sides));
    }
    let found = if on == ALL_SIDES {
        some
    } else {
        pair.rims(budget, stop)?
    };
    let Some(at) = decided(found.as_ref()).and_then(|f| pair.touching(f)) else {
        sides.found = Found::Read(found);
        return Ok(Err(sides));
    };
    let Some(found) = found else {
        return Ok(Ok(Err(at)));
    };
    let built = pair.answer(found, budget, stop);
    Ok(Ok(sides.read(built, at)?))
}

/// A closed-form surface over `e` as its exact NURBS image in the same uv
/// ([`Surface::to_nurbs`]), with a bound of the distance between the image's point and the
/// surface's at every uv of `e` (the largest `delta` of [`Net::of`] over the image's spans);
/// `None` for a procedural surface, for a net over a part of its own domain, which needs none, and
/// where either cannot be had.
///
/// A net with a period over an `e` past its own domain, the box of a face that runs on past the
/// net's seam, has an image too: the net itself has no line at a side there, nor one along a side
/// that crosses the seam, and the pair would be left undecided for it (row `PF5973`). The bound
/// is then the shift's rounding, and the net's gap at its ends for each direction, where the
/// image is one line for the two.
// perf: a net's image only where `e` is past its domain.
fn image(s: &Surface, e: &Extent2d) -> Option<(Surface, f64)> {
    let ends = match s {
        Surface::Procedural(_) => return None,
        Surface::Nurbs(n) => {
            if e.is_contained_by(&n.domain(), 0.0) {
                return None;
            }
            let gap = |axis| n.period(axis).map_or(Some(0.0), |_| n.cut_gap(axis));
            up(gap(ParamAxis::U)? + gap(ParamAxis::V)?)
        }
        _ => 0.0,
    };
    let n = s.to_nurbs(e).ok()?;
    let cuts = |axis: ParamAxis| {
        let mut k: Vec<f64> = n.knots(axis).to_vec();
        k.dedup();
        k
    };
    let (us, vs) = (cuts(ParamAxis::U), cuts(ParamAxis::V));
    let mut delta = 0.0_f64;
    for u in us.windows(2) {
        for v in vs.windows(2) {
            let (&[u0, u1], &[v0, v1]) = (u, v) else {
                return None;
            };
            let span = Extent2d::from_bounds(u0, v0, u1, v1)?;
            delta = delta.max(Net::of(s, &span)?.delta);
        }
    }
    if ends > 0.0 {
        delta = up(delta + ends);
    }
    Some((Surface::Nurbs(Arc::new(n)), delta))
}

/// `t`, found on the closed forms' images, as it holds of the surfaces: each branch's curve bound,
/// and its pcurve's on a closed form, grown by that image's `delta` (in the caller's order).
fn widened(mut t: Traced, delta: [Option<f64>; 2]) -> Traced {
    let far = delta.iter().flatten().fold(0.0_f64, |m, d| m.max(*d));
    if far == 0.0 {
        return t;
    }
    let grow = |l: Length, d: f64| Length::from_mm(up(l.mm() + d));
    for b in &mut t.branches {
        let c = &mut b.certificate;
        c.curve = match c.curve {
            CurveBound::ToIntersection(l) => CurveBound::ToIntersection(grow(l, far)),
            CurveBound::ToSurfaces(l) => CurveBound::ToSurfaces(grow(l, far)),
        };
        c.away = c.away.map(|a| a.map(|l| grow(l, far)));
        // A gap of the image moves a crossing by more than the gap where the surfaces meet
        // at a small angle (row PF2656): no bound of the definitions' crossing is carried.
        c.definitions = None;
        for (on, d) in c.on_surface.iter_mut().zip(delta) {
            if let Some(d) = d {
                *on = OnSurface::Within(match *on {
                    OnSurface::Within(l) => grow(l, d),
                    OnSurface::Exact => Length::from_mm(up(d)),
                });
            }
        }
    }
    t
}

/// `starts` with those on a side of the other patch too after the rest, each part in its
/// order: the pin's `find_boundary_start_points_under` adds its edge crossings last. Such a
/// start is at a corner of where the curve may run, on a side of each patch, so the way into
/// both is read at the corner; a curve that also has a start inside the other patch is
/// marched from there and ends at the corner on the side, as the pin traces it.
pub(super) fn edge_crossings_last(starts: &mut [RimPoint]) {
    starts.sort_by_key(|p| p.on_both);
}

/// The stations along a stretch at which [`Pair::touching`] reads the normals: its ends and
/// this many parts between (a choice of the sampling, as the pin reads a stretch's kind at
/// its fixed fractions).
const TOUCH_AT: u16 = 64;

/// The steps between two knot crossings found on either wall in which a touch is read ([`Pair::touches_within`]):
/// the walls' gap across the side is one rational piece there, of a degree well below this.
const TOUCH_STEPS: u16 = 16;

/// The most times [`Pair::reach`] halves the way from a start to a stretch's end: each halving
/// quarters the walls' gap at a touch of order two, so 16 take the coincidence below any fit's
/// stated error worth telling from none.
const HALVINGS: usize = 16;

/// The steps across a wall in which its side of the other is read beside a stretch
/// ([`Pair::crossed_again`]), and how many times the first of them is halved towards the stretch:
/// the last is a millionth of the wall's width, where walls that agree to the second order stand
/// far within the coincidence.
const ACROSS_STEPS: u16 = 16;
const ACROSS_HALVINGS: u16 = 16;

/// `found`, where every side could be decided on.
fn decided(found: Option<&Rims>) -> Option<&Rims> {
    found.filter(|r| r.undecided.is_empty())
}

/// The two patches in the one order they are worked in; `swap` when it is not the caller's.
struct Pair<'s> {
    s: [&'s Surface; 2],
    e: [&'s Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    /// The pair's coincidence: a side within it of the other patch lies on it.
    tol: f64,
    swap: bool,
    /// The march's rule: the arm of `DecisionSite::MarchCert` the pair is asked under.
    rule: Rule,
    /// Both surfaces were NURBS as given, before any closed form became its image: a region
    /// they share is asked by the certified proof ([`Region::of`], row PF4990). Read from the
    /// kinds given, so the same in either order.
    own: bool,
    /// How far, together, the two nets may stand from the surfaces they were fitted to, as the
    /// caller states each (`gaps`, row PF2656); 0 for two surfaces read as themselves.
    fit: f64,
}

impl<'s> Pair<'s> {
    /// The pair of nets that stand within `gaps` of the surfaces they were fitted to.
    fn fitted(mut self, gaps: Option<[f64; 2]>) -> Self {
        self.fit = gaps.map_or(0.0, |[a, b]| up(a + b));
        self
    }

    /// `s[0]` over `e[0]` and `s[1]` over `e[1]`, each as its image where it has one, in the
    /// order they are worked in.
    fn of(
        [a, b]: [&'s Surface; 2],
        images: &'s [Option<(Surface, f64)>; 2],
        [ae, be]: [&'s Extent2d; 2],
        acc: [Accuracy; 2],
        res: Resolution,
        tol: f64,
        rule: Rule,
    ) -> Self {
        let own = matches!((a, b), (Surface::Nurbs(_), Surface::Nurbs(_)));
        let [a, b] =
            [(a, &images[0]), (b, &images[1])].map(|(s, i)| i.as_ref().map_or(s, |(n, _)| n));
        let swap = before(b, be, a, ae);
        let order = usize::from(swap);
        Pair {
            s: ordered(order, [a, b]),
            e: ordered(order, [ae, be]),
            acc: ordered(order, acc),
            res,
            tol,
            swap,
            rule,
            own,
            fit: 0.0,
        }
    }
}

impl Pair<'_> {
    /// The mode the sides' meetings are asked under ([`rims`]): the one the pair's march is
    /// asked under ([`Rule::proofs`]), [`Proofs::Prove`] for a pair asked outside the fork of
    /// `DecisionSite::MarchCert`.
    const fn proofs(&self) -> Proofs {
        self.rule.proofs()
    }

    /// The sides' search ([`rims`]); `None` where the pair is not both NURBS. Sides may be
    /// left undecided ([`decided`]).
    fn rims(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<Rims>, SsiError> {
        rims(
            self.s,
            self.e,
            self.res,
            Length::from_mm(self.tol),
            self.rule,
            budget,
            stop,
        )
    }

    /// [`Pair::rims`] on the sides `on` only ([`rims_on`]).
    fn rims_on(
        &self,
        on: SideSet,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Rims>, SsiError> {
        rims_on(
            self.s,
            self.e,
            on,
            self.res,
            Length::from_mm(self.tol),
            self.rule,
            budget,
            stop,
        )
    }

    /// What the sides `found` leave where they give no answer ([`Left`]). A point whose kind
    /// cannot be decided is none: nothing says a curve starts there. One whose contact cannot
    /// be decided is left.
    // perf: each point of a pair the sides could not answer is classified again.
    fn left(&self, found: &Rims, budget: &mut Budget, stop: &Stop) -> Result<Left, SsiError> {
        let near = Length::from_mm(self.tol);
        let ends: Vec<_> = found
            .stretches
            .iter()
            .flat_map(|s| s.ends)
            .map(|e| (e, near))
            .collect();
        let mut left = Left::new();
        for p in &found.points {
            match classify(self.s, self.e, p, self.tol, budget, stop) {
                Ok(Class::Start) => {
                    let (at, tol) = ((self.s, self.e), Length::from_mm(self.tol));
                    match in_contact(at, p, &ends, self.res, tol, budget, stop) {
                        Ok(true) => {}
                        Ok(false) | Err(Cut::Undecided) => left.push(Start {
                            point: p.point,
                            shown: p.meets,
                            uv: p.uv,
                        }),
                        Err(Cut::End(e)) => return Err(e),
                    }
                }
                Ok(Class::Touch | Class::Beside) | Err(Cut::Undecided) => {}
                Err(Cut::End(e)) => return Err(e),
            }
        }
        // A line the walls cross again along beside a coincident stretch is lost by an answer
        // that has only one of the two (row PF8689).
        let again = self.crossed_again(&found.stretches, budget, stop)?;
        if !again.is_empty() {
            let alike = found
                .stretches
                .iter()
                .filter(|s| s.kind == Kind::Coincident);
            left.extend(alike.map(|s| {
                let t = s.over.mid();
                let [pa, pb] = &s.pcurves;
                Start {
                    point: s.curve.point(t),
                    shown: true,
                    uv: [pa.point(t), pb.point(t)],
                }
            }));
            left.extend(again);
        }
        Ok(left)
    }

    /// Points where the walls cross again beside a coincident one of `stretches` (row PF8689):
    /// the side's own wall stands off the other by more than the coincidence on one side of it at
    /// one place and on the other at the next, with a crossing between ([`Pair::between`]). Walls
    /// that part by no more than that between two crossings are in one contact there (docs/04
    /// 11-27) and give none.
    ///
    /// Read at the stations of [`Pair::touches_within`] along each stretch, and across the whole
    /// wall from each in [`ACROSS_STEPS`] steps, the first halved towards the stretch: sampled
    /// (`Owed::BoundaryCurve`), and a loop that passes between the places read is not seen.
    // perf: some hundreds of feet on the other wall for each knot span along a coincident stretch,
    // for every pair the sides answer that has one (and once more where they then refuse).
    // 4.5 ms of a pair's 230 ms where measured (two lofted walls, one knot span, 49 crossings).
    fn crossed_again(
        &self,
        stretches: &[Stretch],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Start>, SsiError> {
        let mut again = Vec::new();
        let near = (1..=ACROSS_HALVINGS)
            .rev()
            .map(|i| scx_num::fmath::powi(0.5, i32::from(i)));
        let steps: Vec<f64> = near
            .chain((1..=ACROSS_STEPS).map(f64::from))
            .map(|x| x / f64::from(ACROSS_STEPS))
            .collect();
        for s in stretches.iter().filter(|s| s.kind == Kind::Coincident) {
            let (own, side) = s.on;
            let [e, _] = ordered(own, self.e);
            let [own_pc, other_pc] = ordered(own, s.pcurves.each_ref());
            let stations = self.knots_along(s);
            let spans = stations.iter().zip(stations.iter().skip(1));
            let stations = spans.flat_map(|(&lo, &hi)| {
                let part = move |i| lo + (hi - lo) * f64::from(i) / f64::from(TOUCH_STEPS);
                (0..=TOUCH_STEPS).map(part)
            });
            // The last place read off the other wall at each step across, on the station before.
            let mut before: Vec<Option<Off>> = vec![None; steps.len()];
            for t in stations {
                budget.charge(steps.len() as u64)?;
                stop.check()?;
                let (foot, mut on) = (own_pc.point(t), other_pc.point(t));
                let far = match side {
                    Side::ULow => Point2::new(e.x_max(), foot.y),
                    Side::UHigh => Point2::new(e.x_min(), foot.y),
                    Side::VLow => Point2::new(foot.x, e.y_max()),
                    Side::VHigh => Point2::new(foot.x, e.y_min()),
                };
                let mut last: Option<Off> = None;
                for (x, before) in steps.iter().zip(&mut before) {
                    let here = self.off(own, foot + (far - foot) * *x, on);
                    let Some(here) = here else {
                        (last, *before) = (None, None);
                        continue;
                    };
                    on = here.on;
                    if here.by.abs() <= self.tol {
                        *before = None;
                        continue;
                    }
                    for from in [last, *before].into_iter().flatten() {
                        if (from.by < 0.0) != (here.by < 0.0)
                            && let Some(at) = self.between(own, from, here)
                        {
                            again.push(at);
                        }
                    }
                    (last, *before) = (Some(here), Some(here));
                }
            }
        }
        Ok(again)
    }

    /// Where `own`'s wall crosses the other between two places on opposite sides of it, by the
    /// false position between their parameters (the end that stays twice counts half), to a
    /// thousandth of the coincidence; `None` where it comes to no crossing (a foot that jumps).
    fn between(&self, own: usize, from: Off, to: Off) -> Option<Start> {
        let (mut from, mut to) = (from, to);
        let mut stayed = 0;
        for _ in 0..f64::MANTISSA_DIGITS {
            let part = from.by / (from.by - to.by);
            let mid = self.off(own, from.at + (to.at - from.at) * part, from.on)?;
            if mid.by.abs() <= 1e-3 * self.tol {
                let [wall, _] = ordered(own, self.s);
                return Some(Start {
                    point: wall.point(mid.at),
                    shown: true,
                    uv: ordered(own, [mid.at, mid.on]),
                });
            }
            if (mid.by < 0.0) == (from.by < 0.0) {
                from = mid;
                if stayed == 1 {
                    to.by *= 0.5;
                }
                stayed = 1;
            } else {
                to = mid;
                if stayed == 2 {
                    from.by *= 0.5;
                }
                stayed = 2;
            }
        }
        None
    }

    /// How far `own`'s wall at `at` stands off the other, along the other's normal at its foot,
    /// sought from `near`; `None` where it has no perpendicular foot inside the other's extent.
    fn off(&self, own: usize, at: Point2, near: Point2) -> Option<Off> {
        let ([wall, other], [_, e]) = (ordered(own, self.s), ordered(own, self.e));
        let p = wall.point(at);
        let f = foot(other, e, near, p).filter(|f| !f.held)?;
        let n = normal(other, f.uv)?;
        Some(Off {
            at,
            on: f.uv,
            by: (p - other.point(f.uv)).dot(n) / n.length(),
        })
    }

    /// Whether the start `p` is part of the contact along one of `stretches`, on a side the
    /// stretch ends at, and starts no curve of its own (row PF7882): [`in_contact`], each end
    /// with its own reach ([`Pair::reach`]). With it, whether a reach past the coincidence was
    /// read from the fits. The pin takes two such points for samples of one contact by three
    /// points between them (`SurfaceIntersector::is_same_tangent_cluster`).
    fn in_contact(
        &self,
        p: &RimPoint,
        stretches: &[Stretch],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, Cut> {
        let tol = Length::from_mm(self.tol);
        let mut held = |ends: &[(StretchEnd, Length)]| {
            in_contact((self.s, self.e), p, ends, self.res, tol, budget, stop)
        };
        let ends = || stretches.iter().flat_map(|s| s.ends.map(|e| (s, e)));
        // The proof is of the side beside the end alone. A second line may start within the
        // coincidence of the touch's end and leave it further along: where the samples along the
        // touch show one, the start is kept, whatever the side does.
        let near: Vec<_> = ends()
            .filter(|(s, _)| s.kind != Kind::Tangent || self.touches_within(s, self.tol))
            .map(|(_, e)| (e, tol))
            .collect();
        if !near.is_empty() && held(&near)? {
            return Ok(Some(false));
        }
        // Only what the coincidence does not prove is asked with the fits, so that the answer
        // owes for them only where they decide.
        let far: Vec<_> = ends()
            .map(|(s, e)| (e, self.reach(p, s, &e)))
            .filter(|(_, reach)| *reach > tol)
            .collect();
        Ok((!far.is_empty() && held(&far)?).then_some(true))
    }

    /// How far from the end `e` of the stretch `s` towards the start `p` a meeting of the walls
    /// is the stretch's own: the coincidence, and beside a stretch along which two fitted nets
    /// touch, as far as their fits' own errors explain it ([`Pair::is_of_the_fits`]). Two nets
    /// fitted to surfaces tangent along the stretch may cross there, where the fits' slopes
    /// differ; two nets that stand for nothing else are held to the coincidence.
    ///
    /// Read at points halving the way from `p`: sampled (`Owed::RimStripWidth`).
    fn reach(&self, p: &RimPoint, s: &Stretch, e: &StretchEnd) -> Length {
        let mut far = (p.point - e.point).length();
        let mut uv = p.uv;
        for _ in 0..HALVINGS {
            if self.fit <= 0.0 || far <= self.tol {
                break;
            }
            if self.is_of_the_fits(uv, s) {
                return Length::from_mm(far);
            }
            let ([ea, eb], [ua, ub]) = (e.uv, uv);
            uv = [ea + (ua - ea) * 0.5, eb + (ub - eb) * 0.5];
            let [own, _] = ordered(p.on.0, uv);
            let [wall, _] = ordered(p.on.0, self.s);
            far = (wall.point(own) - e.point).length();
        }
        Length::from_mm(self.tol)
    }

    /// Whether a meeting of two fitted nets at `uv` is explained by the fits' errors beside the
    /// touch `s`: the nets stand no further apart than those errors together all the way from
    /// the stretch to there ([`stands_in`]), and so they do beside the whole stretch
    /// ([`Pair::touches_within`]), so nothing tells the surfaces from ones that touch along
    /// the stretch alone. One end of a crossing says nothing of the rest of it: it may leave the
    /// touch further along.
    fn is_of_the_fits(&self, uv: [Point2; 2], s: &Stretch) -> bool {
        s.kind == Kind::Tangent
            && self.fit > 0.0
            && stands_in(self.s, self.fit, uv, s).is_some()
            && self.touches_within(s, self.fit)
    }

    /// Whether the walls stand no further apart than `band` between the stretch `s` and wherever
    /// they meet again beside it: sampled between the knot crossings found on both walls
    /// ([`Pair::knots_along`]), [`TOUCH_STEPS`] steps between every two. No proof that no line
    /// leaves the stretch: an estimate, at points, closing at `rate` and bending apart by `bend` they
    /// meet again `2 rate / bend` across, `rate^2 / (2 bend)` apart at the most between, beside
    /// the gap at the foot; `bend` is read over the coincidence about the foot, not all the way.
    // perf: a curvature enclosure at each station, for a start beside a touch. The first station
    // that parts the walls ends it.
    fn touches_within(&self, s: &Stretch, band: f64) -> bool {
        self.holds_along(s, |f, bend| f.gap + f.rate * f.rate / (2.0 * bend) <= band)
    }

    /// Whether `stretches` are touches, one at least, and no other line of the pair runs beside
    /// one of them (row PF8455): all along each, the walls meet again within the coincidence of
    /// it across, where the two lines are one, or so near that the fits' own errors explain it
    /// ([`Pair::touches_within`]). The depth between the lines tells nothing here: two nets that
    /// cross 2e-5 apart stand 1e-11 apart between.
    ///
    /// With the walls `gap` apart at the foot, closing at `rate` and bending apart by `bend` or
    /// more, they meet no further across than `(rate + sqrt(rate^2 + 2 bend gap)) / bend`. Read
    /// at the stations of [`Pair::touches_within`], so sampled as it is. It says nothing of
    /// the pair away from the touch, which is searched ([`Pair::rest`]).
    fn touches_alone(&self, stretches: &[Stretch]) -> bool {
        let across = |f: &SideFoot<'_>, bend: f64| {
            (f.rate + (f.rate * f.rate + 2.0 * bend * f.gap).sqrt()) / bend
        };
        !stretches.is_empty()
            && stretches.iter().all(|s| {
                s.kind == Kind::Tangent
                    && (self.holds_along(s, |f, bend| across(f, bend) <= self.tol)
                        || (self.fit > 0.0 && self.touches_within(s, self.fit)))
            })
    }

    /// Whether `holds` of the walls at every station of `s` ([`Pair::touches_within`]), given the
    /// foot there and the least the walls bend apart about it; not where they may not bend apart.
    fn holds_along(&self, s: &Stretch, holds: impl Fn(&SideFoot<'_>, f64) -> bool) -> bool {
        let (own, side) = s.on;
        let at = |t: f64| {
            let f = side_foot(self.s, own, side, &s.pcurves, t)?;
            let bend = f.bend(self.tol)?;
            let least = if bend.lo > 0.0 { bend.lo } else { -bend.hi };
            Some(least > 0.0 && holds(&f, least))
        };
        stations(&self.knots_along(s)).all(|t| at(t) == Some(true))
    }

    /// A point of every line of the walls' meeting that leaves the stretch `s` and comes back
    /// to it (row PF8220): both its ends are within the coincidence of the touch, so no side
    /// has a start of it, and the search passes over the pieces beside the touch once they are
    /// flat, with the line on them. Read at [`Pair::touches_within`]'s stations: over a run of
    /// them where the walls part by more than the coincidence before they meet again, beside
    /// one where they do not, the line is looked for across the side at the station where they
    /// part the most. With them, whether the side was read as one the walls touch along
    /// somewhere: a line that leaves between two stations is not seen
    /// ([`Owed::LineBesideTouch`]).
    // perf: a curvature enclosure at each station of every stretch, line or not; and for each
    // run some tens of feet on the other wall.
    fn leaving(
        &self,
        s: &Stretch,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Seed>, bool), Cut> {
        if s.kind == Kind::Coincident {
            return Ok((Vec::new(), false));
        }
        let (own, side) = s.on;
        // Whether the run is beside a station of the touch, and its deepest foot.
        let mut run: Option<(f64, SideFoot<'_>, f64)> = None;
        let (mut touched, mut beside) = (false, false);
        let mut along = s.kind == Kind::Tangent;
        let mut out = Vec::new();
        let mut close = |run: Option<(f64, SideFoot<'_>, f64)>, beside: bool| {
            if let Some((_, f, off)) = run.filter(|_| beside)
                && let Some(seed) = self.met_again(own, side, &f, off, budget, stop)?
            {
                out.push(seed);
            }
            Ok::<(), Cut>(())
        };
        for t in stations(&self.knots_along(s)) {
            stop.check().map_err(|e| Cut::End(e.into()))?;
            let read = side_foot(self.s, own, side, &s.pcurves, t)
                .and_then(|f| f.dip(self.tol).map(|(d, off)| (d, f, off)));
            match read {
                Some((d, f, off)) if d > self.tol => {
                    if run.is_none() {
                        beside = touched;
                    }
                    if run.as_ref().is_none_or(|(most, ..)| d > *most) {
                        run = Some((d, f, off));
                    }
                    touched = false;
                }
                read => {
                    touched = read.is_some();
                    along |= touched;
                    close(run.take(), beside || touched)?;
                }
            }
        }
        close(run, beside)?;
        Ok((out, along))
    }

    /// Where the walls meet again across `own`'s `side` from the foot `f`, `off` from which
    /// they part the most: the side's wall is followed across from there, twice as far each
    /// time, until it is through the other, and the point is found by halving; `None` where it
    /// ends first, and where the point is on a side of either.
    fn met_again(
        &self,
        own: usize,
        side: Side,
        f: &SideFoot<'_>,
        off: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Seed>, Cut> {
        let [e, far] = ordered(own, self.e);
        let [foot, _] = f.at;
        let (from, end) = match side {
            Side::ULow => (foot.x, e.x_max()),
            Side::UHigh => (foot.x, e.x_min()),
            Side::VLow => (foot.y, e.y_max()),
            Side::VHigh => (foot.y, e.y_min()),
        };
        let at = |c: f64| match side {
            Side::ULow | Side::UHigh => Point2::new(c, foot.y),
            Side::VLow | Side::VHigh => Point2::new(foot.x, c),
        };
        let [wall, other] = f.s;
        // The wall's point there, its foot on the other and how far over it stands.
        let mut over = |c: f64| -> Result<Option<(Point2, f64)>, Cut> {
            let p = wall.point(at(c));
            let there = other
                .invert(p, None, Some(far), budget, stop)?
                .into_foot()
                .at;
            Ok(normal(other, there).map(|n| (there, (p - other.point(there)).dot(n))))
        };
        let way = (end - from).signum();
        let mut step = off / f.into.length();
        let (mut near, mut past) = (from + way * step, None);
        if !(step > 0.0 && (end - near) * way > 0.0) {
            return Ok(None);
        }
        let Some((_, first)) = over(near)? else {
            return Ok(None);
        };
        while past.is_none() && near != end {
            step *= 2.0;
            let next = from + way * step;
            let next = if (end - next) * way > 0.0 { next } else { end };
            match over(next)? {
                None => return Ok(None),
                Some((_, h)) if h * first <= 0.0 => past = Some(next),
                Some(_) => near = next,
            }
        }
        let Some(mut past) = past else {
            return Ok(None);
        };
        loop {
            let mid = 0.5 * (near + past);
            if mid == near || mid == past {
                break;
            }
            match over(mid)? {
                None => return Ok(None),
                Some((_, h)) if h * first <= 0.0 => past = mid,
                Some(_) => near = mid,
            }
        }
        let Some((there, _)) = over(past)? else {
            return Ok(None);
        };
        let point = wall.point(at(past));
        // Past the other's own end the foot is on its side, and the wall goes by beside it.
        let meets = (point - other.point(there)).length() <= self.tol;
        // On a side, as where the run ends at a corner of the patch: the line has its start
        // there from the sides' own reading, and an interior one beside it is not marched.
        let on_side = |s: &Surface, e: &Extent2d, uv: Point2| {
            [
                Point2::new(e.x_min(), uv.y),
                Point2::new(e.x_max(), uv.y),
                Point2::new(uv.x, e.y_min()),
                Point2::new(uv.x, e.y_max()),
            ]
            .into_iter()
            .any(|q| s.point(q).distance(s.point(uv)) <= self.tol)
        };
        let sides = on_side(wall, e, at(past)) || on_side(other, far, there);
        Ok((meets && !sides)
            .then(|| Seed::found(point, ordered(own, [at(past), there]), Site::Interior)))
    }

    /// The parameters of `s` at its ends and wherever it passes a knot line of either wall, in
    /// order: each pcurve is followed from one of its own knots to the next, and a knot value it
    /// passes between is found by halving. One it passes and comes back over between two marks is
    /// not found.
    fn knots_along(&self, s: &Stretch) -> Vec<f64> {
        let (lo, hi) = (s.over.min(), s.over.max());
        let sorted = |mut at: Vec<f64>| {
            at.retain(|t| (lo..=hi).contains(t));
            at.sort_by(f64::total_cmp);
            at.dedup();
            at
        };
        let mut marks = vec![lo, hi];
        for c in &s.pcurves {
            if let Curve2::Nurbs(c) = c {
                marks.extend(c.knot_vector().breakpoints().map(|(k, _)| k));
            }
        }
        let marks = sorted(marks);
        let mut at = marks.clone();
        for (wall, c) in self.s.into_iter().zip(&s.pcurves) {
            let Surface::Nurbs(n) = wall else { continue };
            for axis in [ParamAxis::U, ParamAxis::V] {
                let along = |t: f64| match axis {
                    ParamAxis::U => c.point(t).x,
                    ParamAxis::V => c.point(t).y,
                };
                let values: Vec<f64> = marks.iter().map(|&t| along(t)).collect();
                let mut knots = n.knots(axis).to_vec();
                knots.dedup();
                for (w, v) in marks.windows(2).zip(values.windows(2)) {
                    let (&[mut a, mut b], &[va, vb]) = (w, v) else {
                        continue;
                    };
                    let (from, to) = (a, b);
                    for &k in knots.iter().filter(|&&k| k > va.min(vb) && k < va.max(vb)) {
                        (a, b) = (from, to);
                        loop {
                            let mid = 0.5 * (a + b);
                            if mid <= a || mid >= b {
                                break;
                            }
                            if (along(mid) < k) == (va < k) {
                                a = mid;
                            } else {
                                b = mid;
                            }
                        }
                        at.push(b);
                    }
                }
            }
        }
        sorted(at)
    }

    /// `pair`, given in this order, in the caller's, or the other way about.
    fn turned<T>(&self, pair: [T; 2]) -> [T; 2] {
        ordered(usize::from(self.swap), pair)
    }

    /// Where `found` holds a rim stretch ([`rim_stretch`]): the first station ([`TOUCH_AT`])
    /// of a crossing stretch on a side of the other patch too (its point there, and at the
    /// stretch's middle, on the other extent's boundary: two rims within the coincidence) at
    /// which the surfaces touch: their normals parallel by the pin's limit
    /// ([`are_parallel`]), or their crossing turned over since the station before (the
    /// normals' cross product, which lies along the stretch, reversed: parallel normals
    /// between), as a point of the stretch.
    fn touching(&self, found: &Rims) -> Option<Point3> {
        let [a, b] = self.s;
        let on_rim = |s: &Stretch, t: f64| {
            let other = 1 - s.on.0;
            let (Some(pc), Some(e)) = (s.pcurves.get(other), self.e.get(other)) else {
                return false;
            };
            e.is_point_on_boundary(pc.point(t), EFF_ZERO_SQRT * e.max_dimension())
                .0
        };
        found
            .stretches
            .iter()
            .filter(|s| s.kind == Kind::Crossing && on_rim(s, s.over.mid()))
            .find_map(|s| {
                let [pa, pb] = &s.pcurves;
                let mut before: Option<Vec3> = None;
                (0..=TOUCH_AT).find_map(|i| {
                    let t = s.over.evaluate(f64::from(i) / f64::from(TOUCH_AT));
                    let normals = normal(a, pa.point(t)).zip(normal(b, pb.point(t)));
                    let Some((na, nb)) = normals.filter(|_| on_rim(s, t)) else {
                        before = None;
                        return None;
                    };
                    let cross = na.cross(nb);
                    let over = before.is_some_and(|c| c.dot(cross) < 0.0);
                    before = Some(cross);
                    (are_parallel(na, nb) || over).then(|| s.curve.point(t))
                })
            })
    }

    /// The region the patches share beside `found`'s stretches ([`Region::of`]).
    fn region(
        &self,
        found: &Rims,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Region<'_>>, Cut> {
        Region::of(self.s, self.e, found, self.res, self.own, budget, stop)
    }

    /// The answer from the sides `found`, the region beside them decided here.
    fn answer(&self, found: Rims, budget: &mut Budget, stop: &Stop) -> Result<(Traced, Owed), Cut> {
        let region = self.region(&found, budget, stop)?;
        self.answer_beside(found, region, budget, stop)
    }

    /// The answer from the sides `found` and the `region` read beside them.
    fn answer_beside(
        &self,
        mut found: Rims,
        region: Option<Region<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Traced, Owed), Cut> {
        let tol = self.tol;
        // Every stretch is left out of the search; those round a shared region are no curves.
        let beside = found.stretches.clone();
        if let Some(r) = &region {
            found.stretches = r.others(found.stretches);
        }
        let films = region.as_ref().map_or(&[][..], Region::films);
        let (mut touches, mut starts) = (Vec::new(), Vec::new());
        // Whether a start was left out for the fits' errors ([`Pair::is_of_the_fits`]).
        let (mut by_fits, mut beside_read) = (false, false);
        for p in &found.points {
            match classify(self.s, self.e, p, tol, budget, stop)? {
                // A touch on a film is one place with it, on the film's own sheet.
                Class::Touch => {
                    let shared = match &region {
                        Some(r) => r.is_on_film(p.point, p.uv, tol, budget, stop)?,
                        None => false,
                    };
                    if !shared {
                        touches.push(self.touch(p));
                    }
                }
                // A side that leaves a stretch along which the two touch stays within the
                // tolerance for a way, and the search of it stops at the far end of that way
                // where both sides lie on one another's (two drafted walls on one plane, row
                // PF7882). Its side proved the stretch's contact there, and no line seen to leave
                // the stretch along it, it starts no curve.
                // perf: a pcurve and some tens to hundreds of enclosures for each start next to
                // a stretch, as [`in_contact`] says; none where no stretch ends on its side.
                Class::Start if !self.in_strip(p.uv, &found.stretches, true) => {
                    if let Some(read) = self.in_contact(p, &beside, budget, stop)? {
                        by_fits |= read;
                        continue;
                    }
                    if found.stretches.iter().any(|s| self.is_of_the_fits(p.uv, s)) {
                        by_fits = true;
                        continue;
                    }
                    // A side closing the shared region may pass through the other patch's
                    // reading of it: no curve leaves there ([`Region::reaches`]).
                    let shared = match &region {
                        Some(r) => r.reaches(p.uv, budget, stop)?,
                        None => false,
                    };
                    if !shared && !self.ends_one(p, &found.stretches, budget, stop)? {
                        starts.push(*p);
                    }
                }
                Class::Start | Class::Beside => {}
            }
        }
        edge_crossings_last(&mut starts);
        // The curves are marched from the starts first, as the pin traces from its boundary
        // start points before it searches the interior. Beside a shared region they are left to
        // the search, which keeps away from the region: a march has no direction where the
        // surfaces coincide.
        let lone = region.is_none() && found.stretches.is_empty() && touches.is_empty();
        if lone && starts.is_empty() {
            return Err(Cut::Undecided);
        }
        let (mut out, mut searched) = (Traced::default(), false);
        let mut seeds: Vec<Seed> = starts.iter().map(seed_of).collect();
        // Beside a shared region nothing is marched, as below.
        if region.is_none() {
            for s in &found.stretches {
                let (lines, along) = self.leaving(s, budget, stop)?;
                seeds.extend(lines);
                beside_read |= along;
            }
        }
        let ends_search = found.stretches.iter().any(|s| s.kind == Kind::Coincident);
        if region.is_some() || !ends_search || !seeds.is_empty() {
            let from = if region.is_none() {
                seeds.as_slice()
            } else {
                &[]
            };
            (out, searched) = self.rest(
                &found.stretches,
                &touches,
                from,
                region.as_ref(),
                budget,
                stop,
            )?;
        }
        // The search leaves the strip beside a coincident stretch out, and does not run where no
        // start is left: a line that crosses the walls again there is marched from where it is
        // seen (row PF8689). Where the march does not give it the pair has no answer.
        if region.is_none() {
            for at in self
                .crossed_again(&found.stretches, budget, stop)
                .map_err(Cut::End)?
            {
                if on_branch(at.point, &out.branches, tol, budget, stop)?
                    || on_stretch(at.point, &beside, tol, budget, stop)?
                    || self.in_strip(at.uv, &found.stretches, false)
                {
                    continue;
                }
                let seed = Seed::found(at.point, at.uv, Site::Interior);
                let survey = Survey::new(
                    self.s[0], self.e[0], self.s[1], self.e[1], self.acc, self.res, budget, stop,
                )
                .map_err(Cut::End)?;
                let line = self.marched(&survey, &found.stretches, &[seed], budget, stop)?;
                if !on_branch(at.point, &line.branches, tol, budget, stop)? {
                    return Err(Cut::Undecided);
                }
                joined_on(&mut out, line);
            }
        }
        out.by_fits = by_fits;
        if beside_read {
            out.owe(Owed::LineBesideTouch);
        }
        for b in &out.branches {
            let mid = b.curve_at_middle();
            if on_stretch(mid, &beside, tol, budget, stop)?
                || on_stretch(mid, films, tol, budget, stop)?
            {
                return Err(Cut::Undecided);
            }
        }
        for p in &seeds {
            if !on_branch(p.point, &out.branches, tol, budget, stop)? {
                return Err(Cut::Undecided);
            }
        }
        // A crossing the region's sides could not rule out is one of the curves found, or the
        // pair is refused there: a side of its own beside it is no answer to it.
        if let Some(r) = &region {
            let curves = out.branches.iter().filter_map(|b| {
                let (lo, hi) = b.curve.knot_vector().ends();
                Some((self.turned(b.pcurves.each_ref()), Extent1d::new(lo, hi)?))
            });
            if let Some(at) = r.unmet(&curves.collect::<Vec<_>>(), self.proofs(), budget, stop)? {
                return Err(Cut::End(SsiError::Unresolved {
                    at,
                    size: self.res.zone(),
                }));
            }
        }
        let mut kept = Vec::new();
        for t in out.touches {
            // On a film as the sides' own touches are: by the pair of parameters, in this
            // pair's order.
            let shared = is_within(t.point, &beside, tol, budget, stop)?
                || match &region {
                    Some(r) => r.is_on_film(t.point, self.turned(t.uv), tol, budget, stop)?,
                    None => false,
                };
            if !shared {
                kept.push(t);
            }
        }
        for t in touches {
            let again = kept.iter().any(|k| (k.point - t.point).length() <= tol);
            if !again && !on_branch(t.point, &out.branches, tol, budget, stop)? {
                kept.push(t);
            }
        }
        out.touches = kept;
        for s in &found.stretches {
            out.strips.extend(self.strip(s));
            let cuts = self.cuts(s, &out.nodes, budget, stop)?;
            for (piece, ends) in pieces(s, &cuts).ok_or(Cut::Undecided)? {
                out.branches
                    .push(self.branch(&piece, ends).ok_or(Cut::Undecided)?);
            }
        }
        let Some(r) = region else {
            let owed = if searched {
                Owed::InteriorStart
            } else {
                Owed::BoundaryCurve
            };
            return Ok((out, owed));
        };
        let at = r.at.into_iter().map(|uv| self.turned(uv)).collect();
        out.coincident.push(SharedRegion::InBothFaces(at));
        Ok((out, Owed::CoincidentPatches))
    }

    /// The survey's answer over the parts of its pairs away from what is found, after the
    /// curves marched from `starts` (the pin's trace from its boundary start points), which
    /// are found too.
    fn rest(
        &self,
        stretches: &[Stretch],
        touches: &[Touch],
        starts: &[Seed],
        region: Option<&Region<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Traced, bool), Cut> {
        let ([a, b], [ae, be]) = (self.s, self.e);
        let tol = self.tol;
        let mut survey =
            Survey::new(a, ae, b, be, self.acc, self.res, budget, stop).map_err(Cut::End)?;
        let traced = self.marched(&survey, stretches, starts, budget, stop)?;
        let lines: Vec<(Curve, Extent1d)> = traced
            .branches
            .iter()
            .filter_map(|b| {
                let (lo, hi) = b.curve.knot_vector().ends();
                Some((Curve::Nurbs(Arc::clone(&b.curve)), Extent1d::new(lo, hi)?))
            })
            .collect();
        if lines.len() != traced.branches.len() {
            return Err(Cut::Undecided);
        }
        let mut curves: Vec<(CurveBoxes<'_>, Extent1d)> = stretches
            .iter()
            .map(|s| (CurveBoxes::new(&s.curve), s.over))
            .chain(lines.iter().map(|(c, over)| (CurveBoxes::new(c), *over)))
            .collect();
        // The stretch of a curve that last met a pair, by the curve's index: the pairs are cut
        // depth first, so the next pair is most often a part of that one, near the same
        // stretch (row PF1763). It is looked at first; a miss there goes on to every curve
        // whole, in order, as without it. An order of the search, not a second try.
        let mut last: Option<(usize, (f64, f64))> = None;
        let mut met = |pair: &PiecePair, flat: bool, budget: &mut Budget, stop: &Stop| {
            let at = pair.region();
            if touches.iter().any(|t| at.contains_point(t.point, tol)) {
                return Ok(true);
            }
            if let Some((k, (lo, hi))) = last
                && let Some((c, _)) = curves.get_mut(k)
                && let Some(over) = Extent1d::new(lo, hi)
                && runs_near(c, over, &at, tol, budget, stop)?.is_some()
            {
                return Ok(true);
            }
            for (k, (c, over)) in curves.iter_mut().enumerate() {
                if let Some(near) = runs_near(c, *over, &at, tol, budget, stop)? {
                    last = Some((k, near));
                    return Ok(true);
                }
            }
            Ok(region.is_some_and(|r| !flat || r.is_shared(pair)))
        };
        survey
            .candidates_mut()
            .leave_found(&mut met, budget, stop)
            .map_err(Cut::End)?;
        // The Sample arm of `DecisionSite::MarchCert` takes the rest by the pin's route
        // (`find_interior_curves_from_node_pairs`, row PF4337): every pair left is searched
        // from its middles ([`settled`] under a sampled rule), and a start near a curve found
        // before is passed over, as the pin passes a start on its boundary curves
        // (`is_point_on_curve`): within the coincidence of a stretch, or of a branch marched
        // from the starts grown by its bound, or within the crossing's own band at the start
        // (where the walls near tangency cannot tell the start from a curve found,
        // [`stands_for`]), by the curves' boxes kept above (as the pin reads its curves' box
        // trees); or in a crossing stretch's strip, where the stretch stands for the crossing
        // ([`Pair::in_strip`], as for a start on a side). The Prove arm proves each pair's
        // plan, as before.
        let reach: Vec<f64> = stretches
            .iter()
            .map(|_| tol)
            .chain(
                traced
                    .branches
                    .iter()
                    .map(|b| tol + b.certificate.curve.to_surfaces().mm()),
            )
            .collect();
        let mut known = |p: Point3, uv: [Point2; 2], budget: &mut Budget, stop: &Stop| {
            let at = Extent3d::hull([p]).ok_or(Cut::Undecided)?;
            let band = band(self.s, tol, uv).unwrap_or(0.0);
            for ((c, over), &far) in curves.iter_mut().zip(&reach) {
                if runs_near(c, *over, &at, far.max(band), budget, stop)
                    .map_err(Cut::End)?
                    .is_some()
                {
                    return Ok(true);
                }
            }
            Ok(self.in_strip(uv, stretches, false))
        };
        let (mut out, searched) = settled(
            [a, b],
            [ae, be],
            &survey,
            self.swap,
            true,
            super::Near::default(),
            None,
            None,
            self.rule,
            &[],
            self.rule.samples().then_some(&mut known as &mut Known<'_>),
            budget,
            stop,
        )
        .map_err(|e| match e {
            SsiError::Budget(_) | SsiError::Stopped => Cut::End(e),
            _ => Cut::Undecided,
        })?;
        // A curve the search finds again beside one marched from a start is that curve.
        for b in &out.branches {
            if on_branch(b.curve_at_middle(), &traced.branches, tol, budget, stop)? {
                return Err(Cut::Undecided);
            }
        }
        joined_on(&mut out, traced);
        Ok((out, searched))
    }

    /// The curves marched from `seeds` over the whole patches, by the survey's coincidence
    /// and resolution, ending on `stretches` where they run into one; nothing without seeds.
    fn marched(
        &self,
        survey: &Survey<'_>,
        stretches: &[Stretch],
        seeds: &[Seed],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Traced, Cut> {
        if seeds.is_empty() {
            return Ok(Traced::default());
        }
        let found = survey.candidates();
        let along: Vec<Along<'_>> = stretches
            .iter()
            .map(|s| Along {
                curve: &s.curve,
                over: s.over,
                pcurves: &s.pcurves,
                strip: (s.kind == Kind::Crossing).then_some(s.on),
                // Inside a crossing strip the march aims at the bar its caller's refit keeps
                // strip spans within (`Resolution::approx`, ruling 12-12 "PF3006 slice 2 strip
                // spans above the refit bar", option (i)); outside it, its own bar (no aim).
                aim: (s.kind == Kind::Crossing).then(|| self.res.approx().mm()),
            })
            .collect();
        let m = march(
            self.s,
            self.e,
            seeds,
            &[],
            &along,
            &[],
            found.tolerance(),
            found.floor(),
            None,
            None,
            self.swap,
            // The march's rule (row PF4337): under the sampled arm of `DecisionSite::MarchCert`
            // the spans are taken by the pin's span test, as its `trace_curve` takes them;
            // proved otherwise.
            self.rule,
            budget,
            stop,
        )
        .map_err(|e| match e {
            SsiError::Budget(_) | SsiError::Stopped => Cut::End(e),
            _ => Cut::Undecided,
        })?;
        Ok(Traced {
            branches: m.branches,
            nodes: m.nodes,
            owed: m.owed,
            found_end: m.found_end,
            ..Traced::default()
        })
    }

    /// A touch: midway between the side's point and the other surface's.
    fn touch(&self, p: &RimPoint) -> Touch {
        let [a, b] = self.s;
        let [ua, ub] = p.uv;
        let (pa, pb) = (a.point(ua), b.point(ub));
        Touch {
            point: pa + (pb - pa) * 0.5,
            uv: self.turned(p.uv),
        }
    }

    /// Where the marched curves end on stretch `s` ([`NodeKind::Stretch`]): each node's
    /// index with the stretch's parameter there, in order.
    fn cuts(
        &self,
        s: &Stretch,
        nodes: &[Node],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(usize, f64)>, Cut> {
        let tol = self.res.zone().mm();
        let mut cuts = Vec::new();
        for (n, node) in nodes.iter().enumerate() {
            if node.kind != NodeKind::Stretch {
                continue;
            }
            let f = s
                .curve
                .invert_within(node.point, Some(&s.over), budget, stop)?
                .into_foot();
            // The march's own test (`NEAR`, four coincidences), with the node's parameters
            // on the stretch's.
            let near = 4.0 * tol;
            let uv = self.turned(node.uv);
            let own = s
                .pcurves
                .iter()
                .zip(uv)
                .zip(self.s)
                .all(|((pc, uv), surface)| {
                    (surface.point(pc.point(f.at)) - surface.point(uv)).length() <= near
                });
            if f.distance <= near && own && s.over.contains_value(f.at, 0.0) {
                cuts.push((n, f.at));
            }
        }
        cuts.sort_by(|a, b| a.1.total_cmp(&b.1));
        Ok(cuts)
    }

    /// A stretch as a curve of the answer, with `cut` in place of its own ends where set.
    fn branch(&self, s: &Stretch, cut: [Option<usize>; 2]) -> Option<Branch> {
        let Curve::Nurbs(curve) = &s.curve else {
            return None;
        };
        let mut curve = curve.as_ref().clone();
        let [a, b] = self.s;
        let [pa, pb] = &s.pcurves;
        let mut reach = s.reach;
        let mut drawn = Vec::with_capacity(2);
        let sides = self.s.into_iter().zip(self.e).zip(&s.pcurves);
        for (((s, e), pc), reach) in sides.zip(&mut reach) {
            drawn.push(match pc {
                Curve2::Nurbs(c) => c.as_ref().clone(),
                Curve2::Line(l) => {
                    let Surface::Nurbs(n) = s else {
                        return None;
                    };
                    let size = n
                        .points()
                        .points()
                        .iter()
                        .flatten()
                        .fold(0.0_f64, |m, c| m.max(c.abs()));
                    let round = gamma(64) * (size + slope(n, e)? * e.max_dimension());
                    *reach = Length::from_mm(up(reach.mm() + up(round)));
                    line_on(curve.knot_vector(), |t| l.point(t))?
                }
                _ => return None,
            });
        }
        let ends = [0, 1].map(|i| {
            let own = s.ends.get(i).map(|e| End::Rim(self.rim(s, e)));
            cut.get(i).copied().flatten().map(End::Node).or(own)
        });
        let [Some(e0), Some(e1)] = ends else {
            return None;
        };
        let mut ends = [e0, e1];
        let cross = s.kind == Kind::Crossing;
        if cross {
            // Along `n_a x n_b` in the caller's order.
            let t = s.over.mid();
            let (na, nb) = (normal(a, pa.point(t))?, normal(b, pb.point(t))?);
            let step = 1.0e-3 * s.over.length();
            let tangent = s.curve.point(t + step) - s.curve.point(t - step);
            if (tangent.dot(na.cross(nb)) < 0.0) != self.swap {
                curve = curve.reversed();
                drawn = drawn.iter().map(NurbsCurve::reversed).collect();
                ends.reverse();
            }
        }
        let drawn: [NurbsCurve<2>; 2] = drawn.try_into().ok()?;
        let [start, end] = ends;
        let far = reach[0].max(reach[1]);
        Some(Branch {
            curve: Arc::new(curve),
            pcurves: self.turned(drawn.map(|c| Curve2::Nurbs(Arc::new(c)))),
            ends: Ends::Open { start, end },
            certificate: Certificate {
                curve: if cross {
                    // The side's distance from the two walls, not from their crossing: where they
                    // cross at a small angle that is farther off by the angle's sine, or past
                    // the side's own patch (row PF7452).
                    CurveBound::ToSurfaces(far)
                } else {
                    CurveBound::ToSurfaces(far)
                },
                on_surface: self.turned(reach.map(OnSurface::Within)),
                away: None,
                definitions: None,
                // marks the crossing; no span of it is one the march proved
                walls: cross.then(|| WallSpans::from(Vec::new())),
                read: None,
                displaced: false,
                at_cut: false,
                stretch: cross.then(|| self.rule.sides()),
            },
        })
    }

    /// The sliver a crossing stretch stands in for ([`Strip`], row PF3006), where its walls
    /// stand apart at the side at some station ([`TOUCH_AT`]) by more than the rounding of the
    /// distance's own computation (no other cutoff); `None` where they meet on the side at
    /// every station, and for a stretch along which they do not cross.
    ///
    /// The surfaces cross beside the side, not on it: the side's distance `d` from the other
    /// surface, over the rate at which the walls close as one goes across the side into its
    /// own patch (the other surface's normal along the patch's derivative across the side), is
    /// how far into the patch they cross, at most the patch's own width there. Where the walls
    /// are proved to bend toward each other across the side ([`bent`]: a certified lower bound
    /// on their relative curvature there) the second-order root is taken where it is the
    /// smaller: at a station where the walls touch on the side, which close at no rate, it is
    /// `sqrt(2 d / kappa)`, not the patch's width. The bound is the side's length (by chords
    /// between the stations) times the widest station's width. Read at stations, and to first
    /// order where no curvature is proved: sampled, `Owed::RimStripWidth`.
    fn strip(&self, s: &Stretch) -> Option<Strip> {
        if s.kind != Kind::Crossing {
            return None;
        }
        let (own, side) = s.on;
        let other = 1 - own;
        let (Some(so), Some(sx), Some(e), Some(po), Some(px)) = (
            self.s.get(own),
            self.s.get(other),
            self.e.get(own),
            s.pcurves.get(own),
            s.pcurves.get(other),
        ) else {
            return None;
        };
        // Across the side: the held parameter's derivative, and the patch's span of it.
        let (across, span) = match side {
            Side::ULow | Side::UHigh => ((1, 0), e.x_interval().length()),
            Side::VLow | Side::VHigh => ((0, 1), e.y_interval().length()),
        };
        let (mut width, mut apart, mut length) = (0.0_f64, 0.0_f64, 0.0_f64);
        let mut before: Option<Point3> = None;
        for i in 0..=TOUCH_AT {
            let t = s.over.evaluate(f64::from(i) / f64::from(TOUCH_AT));
            let p = s.curve.point(t);
            if let Some(q) = before {
                length += (p - q).length();
            }
            before = Some(p);
            let (uo, ux) = (po.point(t), px.point(t));
            let Some(n) = normal(sx, ux) else {
                continue;
            };
            // A distance within the rounding of its own computation is no distance: there the
            // ratio below is rounding over rounding (at a touch, where the walls close at no
            // rate, it reads the whole patch).
            let q = sx.point(ux);
            let d = (p - q).dot(n).abs();
            let rounding = gamma(8) * (p.to_vec().length() + q.to_vec().length());
            if d <= rounding {
                continue;
            }
            apart = apart.max(d);
            let Some(dir) = so
                .jet::<1>(uo, [Approach::Above; 2])
                .get(across.0, across.1)
            else {
                continue;
            };
            let reach = dir.length() * span;
            let rate = dir.dot(n).abs() / dir.length();
            let first = if rate > 0.0 {
                (d / rate).min(reach)
            } else {
                reach
            };
            let into = if matches!(side, Side::ULow | Side::VLow) {
                dir
            } else {
                -dir
            };
            // The second order only narrows a station, so one no wider than the widest so far
            // by the first is not read again (the answer is the same).
            // perf: four interval Hessians per station read again, +0.8% on the rod's y+1e-7
            // boolean ops (row PF3006, wedge-open-5).
            let w = if first <= width {
                first
            } else {
                match bent(
                    [so, sx],
                    [uo, ux],
                    into,
                    n,
                    (p - q).dot(n),
                    (p - q).length(),
                ) {
                    Some(w) => w.min(first),
                    None => first,
                }
            };
            width = width.max(if w.is_nan() { reach } else { w });
        }
        if apart <= 0.0 || width.is_nan() || width <= 0.0 {
            return None;
        }
        let mid = s.over.mid();
        let [pa, pb] = &s.pcurves;
        Some(Strip {
            area: length * width,
            uv: self.turned([pa.point(mid), pb.point(mid)]),
        })
    }

    /// Whether a start at `uv` lies in the coincidence strip of a crossing stretch (row PF3006,
    /// slice 2): its foot on the stretch's side (the side's parameter held at the start's on
    /// the stretch's own patch) is inside the stretch, and the start stands across the side
    /// from it by at most `tol / rate`, `rate` the rate the walls close at there going across
    /// the side (as [`Pair::strip`] reads it): the walls stand within the coincidence all the
    /// way from the side to the start. The stretch, which the answer takes as the section
    /// there, stands in for the crossing that starts there (the wedge between them is thinner
    /// than the resolution, recorded by [`Pair::strip`]), so it is no start of its own. It stands
    /// in for it only where the start is within the coincidence of the side: a start is on a
    /// side, and the curve of the face across that side ends in it, which the stretch's end is
    /// one place with only to there (row PF7452: a cone's circle `8e-6` beside a loft's, their walls crossing `1.02e-5` up the
    /// loft's corner; ended at the corner's foot, the two faces' curves did not meet). `start`
    /// says whether the point is one on a side; one the interior search lands on
    /// (`known` in [`Pair::rest`]) ends no curve of another face.
    ///
    /// Read at the start's foot only, to first order: sampled, as the strip
    /// (`Owed::RimStripWidth`). Not the crossing's own width `d / rate`: the start is on the
    /// crossing, so that test would be a knife edge there.
    fn in_strip(&self, uv: [Point2; 2], stretches: &[Stretch], start: bool) -> bool {
        stretches.iter().any(|s| {
            s.kind == Kind::Crossing
                && stands_in(self.s, self.tol, uv, s).is_some_and(|off| !start || off <= self.tol)
        })
    }

    /// Whether the start `p` is where one of the crossing `stretches` leaves the other patch
    /// ([`is_an_end`], row PF7775).
    fn ends_one(
        &self,
        p: &RimPoint,
        stretches: &[Stretch],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Cut> {
        let (at, tol) = ((self.s, self.e), Length::from_mm(self.tol));
        for s in stretches {
            if is_an_end(at, p, s, (self.res, tol), budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whose extent a stretch's end leaves, in the caller's order: that of the patch whose
    /// side it is, and the other's where the end is on its boundary too.
    fn rim(&self, s: &Stretch, end: &StretchEnd) -> Rim {
        let on = self.e.iter().zip(end.uv).all(|(e, uv)| {
            e.is_point_on_boundary(uv, EFF_ZERO_SQRT * e.max_dimension())
                .0
        });
        if on {
            Rim::Both
        } else if (s.on.0 == 0) != self.swap {
            Rim::A
        } else {
            Rim::B
        }
    }
}

/// How far into its own patch (`so` about `uo`, going `into`) a side standing `gap` off the
/// other surface (`sx` about `ux`, normal `n`; signed along `n`) meets it, to second order
/// (row PF3006, coordinator 12-12 "strip width at a tangent touch"): over the plane normal to
/// `n` the walls' separation along the way in is `|gap| - r x - kappa x^2 / 2` at most, `r` the
/// rate they close at on the side and `kappa` a lower bound of how fast their slopes close,
/// `-sign(gap)` times the difference of their height Hessians along the way in, enclosed
/// ([`height_hessian`]) over balls about both feet holding every point within the answer's
/// own reach (the other's grown by the feet's distance `off` and its own slope). Where
/// `kappa > 0` the walls have met by the positive root, `2 |gap| / (r + sqrt(r^2 + 2 kappa
/// |gap|))`, whatever the sign of `r`: where they touch on the side (`r` about zero) it is
/// `sqrt(2 |gap| / kappa)`, where the first order's `|gap| / r` is the whole patch.
///
/// Where the walls are proved to bend apart instead (by at least `kappa`) and do not close
/// fast enough to meet in the ball (`r^2 < 2 kappa |gap|`), they do not cross beside the side
/// there for the gap's sign as read; a gap a few roundings of the points' own evaluation off
/// (at a touch the side meets the wall, ~1e-14 off) has no sign to trust, so the width is the
/// root for the other sign, `2 |gap| / (|r| + sqrt(r^2 + 2 kappa |gap|))`, the larger of the
/// two. `None` where the bend is not enclosed with one sign, or the root lies past the balls
/// the enclosure holds over.
///
/// The ball's reach is twice the width read over balls of `|gap|` about the feet, then
/// checked: the answer is kept only where it lies within it. One reading, no second try.
fn bent(
    [so, sx]: [&Surface; 2],
    [uo, ux]: [Point2; 2],
    into: Vec3,
    n: Vec3,
    gap: f64,
    off: f64,
) -> Option<f64> {
    let d = gap.abs();
    let sign = if gap < 0.0 { -1.0 } else { 1.0 };
    let frame = across_frame(into, n)?;
    let ahead = into.dot(frame[0]);
    if ahead.is_nan() || ahead <= 0.0 {
        return None;
    }
    // The slope of the own wall over the plane along the way in; the other's is nought at
    // its foot, whose normal `n` is.
    let r = -sign * into.dot(n) / ahead;
    // The positive root of `d - rate x - kappa x^2 / 2`.
    let root = |rate: f64, kappa: f64| 2.0 * d / (rate + (rate * rate + 2.0 * kappa * d).sqrt());
    // The width by the walls' bend over the ball of `reach`: toward each other, the root; away
    // from each other and not closing fast enough to meet in the ball before they part, the
    // root as if the gap's sign were the other (see the docs above).
    let at = |reach: f64| -> Option<f64> {
        let rel = relative_bend([so, sx], [uo, ux], frame, [reach, 2.0 * reach + off])?;
        let bend = rel * Ivl::from(sign);
        if bend.hi < 0.0 {
            Some(root(r, -bend.hi))
        } else if bend.lo > 0.0 && (r <= 0.0 || r * r < 2.0 * bend.lo * d) {
            Some(root(r.abs(), bend.lo))
        } else {
            None
        }
    };
    let guess = at(d)?;
    let reach = 2.0 * guess;
    let w = at(reach)?;
    (w.is_finite() && w > 0.0 && w * (1.0 + r.abs()) <= reach).then_some(w)
}

/// How far across itself the crossing of two walls at `uv` (caller's order), running along
/// `along`, can lie from a crossing of the walls each moved by a share of `gap` (in all, mm):
/// the half-width, about the crossing, of the strip where the walls stand within `gap` of each
/// other, to second order (row PF3006, coordinator 12-12 "`imprint::net_shift` at a section end
/// inside the touch"). Over the plane normal to the second wall's normal `n` the walls'
/// separation along the way across, `e1`, is `s(x) = r x + kappa x^2 / 2`, `r` the first
/// wall's slope there and `kappa` their relative bend ([`relative_bend`], enclosed with one
/// sign over balls about the feet holding the answer); the moved crossing stays in the part of
/// `|s| <= g` through the crossing (`g` the gap as a height, `gap sqrt(1 + r^2)`). On the side
/// where the walls part by both terms that part ends by `2 g / (r + sqrt(r^2 + 2 kappa g))`;
/// on the other, where the slope and the bend work against each other, by the first `x` past
/// `-g` (`2 g / (r + sqrt(r^2 - 2 kappa_max g))`, where `r^2 >= 2 kappa_max g`), else by
/// where the bend has turned them past `+g` again, `(r + sqrt(r^2 + 2 kappa_min g)) /
/// kappa_min`: the larger, the slow side's. Where the walls touch (`r` about zero) it is
/// `sqrt(2 g / kappa)`, where the first order's `g / r` is unbounded.
///
/// `r` is read at the feet (not enclosed): sampled, as the angle form it bounds
/// (`Owed::NetGap`). `None` where the bend is not enclosed with one sign, or the answer lies
/// past the balls the enclosure holds over. The ball's reach is twice the width read over
/// balls of `g`, then checked, as [`bent`] reads it. One reading, no second try.
#[must_use]
pub fn crossing_reach(
    [sa, sb]: [&Surface; 2],
    [ua, ub]: [Point2; 2],
    along: Vec3,
    gap: f64,
) -> Option<f64> {
    let n = normal(sb, ub)?;
    let na = normal(sa, ua)?;
    let frame = across_frame(n.cross(along), n)?;
    let up = na.dot(n);
    if up.is_nan() || up == 0.0 {
        return None;
    }
    let r = (na.dot(frame[0]) / up).abs();
    let g = gap * (1.0 + r * r).sqrt();
    let at = |reach: f64| -> Option<f64> {
        let rel = relative_bend([sa, sb], [ua, ub], frame, [reach, reach])?;
        // The separation's sign does not change the strip: read `-s` where the bend is
        // negative.
        let (lo, hi) = if rel.lo > 0.0 {
            (rel.lo, rel.hi)
        } else if rel.hi < 0.0 {
            (-rel.hi, -rel.lo)
        } else {
            return None;
        };
        let disc = r * r - 2.0 * hi * g;
        Some(if disc >= 0.0 {
            2.0 * g / (r + disc.sqrt())
        } else {
            (r + (r * r + 2.0 * lo * g).sqrt()) / lo
        })
    };
    let guess = at(g)?;
    let reach = 2.0 * guess;
    let w = at(reach)?;
    (w.is_finite() && w > 0.0 && w * (1.0 + r) <= reach).then_some(w)
}

/// How far across itself the crossing of two walls nearest a point of their strip can lie on
/// the point's own side of them: `uv` the point's feet on the walls (caller's order), `along`
/// the way the crossing runs there and `gap` the point's distances from the walls in all
/// (mm), the point a crossing of the walls each moved by a share of it (row PF3006, ruling
/// 12-12 "PF3006 strip samples", (a)). In the frame of [`crossing_reach`] the walls'
/// separation is `s(x) = s0 + r x + kappa x^2 / 2`, `s0` the first wall's tangent plane's
/// height over the second's foot, `|s0| <= g` (the gap as a height, `gap sqrt(1 + r^2)`): the
/// branch through the point is the crossing on the side where `s` falls towards zero, the
/// first root `2 g / (r + sqrt(r^2 - 2 kappa_s g))` with `kappa_s` the most the bend works
/// against the slope on that side (the bend's upper end where `s0 > 0`, less its lower end
/// where `s0 < 0`, the larger of the two where `s0` is within the rounding of the feet's
/// size and has no sign). Where the slope dominates that is about `g / r`, where
/// [`crossing_reach`]'s slow side, the other side's crossing, is about `2 r / kappa`.
///
/// `r` and `s0` are read at the feet (not enclosed): sampled, as [`crossing_reach`]
/// (`Owed::NetGap`). `None` where the bend is not enclosed with one sign, where it turns the
/// walls apart before they cross (`r^2 < 2 kappa_s g`: no crossing proved on that side), or
/// where the answer lies past the balls the enclosure holds over, read as
/// [`crossing_reach`] reads them. One reading, no second try.
#[must_use]
pub(super) fn branch_reach(
    [sa, sb]: [&Surface; 2],
    [ua, ub]: [Point2; 2],
    along: Vec3,
    gap: f64,
) -> Option<f64> {
    let n = normal(sb, ub)?;
    let na = normal(sa, ua)?;
    let frame = across_frame(n.cross(along), n)?;
    let up = na.dot(n);
    if up.is_nan() || up == 0.0 {
        return None;
    }
    let r = (na.dot(frame[0]) / up).abs();
    let g = gap * (1.0 + r * r).sqrt();
    let (pa, pb) = (sa.point(ua), sb.point(ub));
    let s0 = (pa - pb).dot(na) / up;
    let round = 16.0 * f64::EPSILON * pa.max_dimension().max(pb.max_dimension());
    let at = |reach: f64| -> Option<f64> {
        let rel = relative_bend([sa, sb], [ua, ub], frame, [reach, reach])?;
        if !(rel.lo > 0.0 || rel.hi < 0.0) {
            return None;
        }
        let k = if s0 > round {
            rel.hi
        } else if s0 < -round {
            -rel.lo
        } else {
            rel.hi.max(-rel.lo)
        };
        let disc = r * r - 2.0 * k * g;
        (disc >= 0.0).then(|| 2.0 * g / (r + disc.sqrt()))
    };
    let guess = at(g)?;
    let reach = 2.0 * guess;
    let w = at(reach)?;
    (w.is_finite() && w > 0.0 && w * (1.0 + r) <= reach).then_some(w)
}

/// How far across the walls' crossing at a point near it the other crossing of the two lies,
/// and the most they part on the way, where their slopes part back the other way: `uv` the point's feet and `along` the way the
/// crossing runs (row PF8424). In [`branch_reach`]'s frame their separation is
/// `r x + kappa x^2 / 2`, zero again at `2 r / kappa`, `r^2 / (2 kappa)` between, with the least `kappa` over the balls of
/// `reach` about the feet. An estimate, as `r` is read at the feet and `kappa` holds over the
/// balls alone. `None` where `kappa` may be zero.
pub(super) fn other_crossing(
    [sa, sb]: [&Surface; 2],
    uv: [Point2; 2],
    along: Vec3,
    reach: f64,
) -> Option<(f64, f64)> {
    let (na, n) = (normal(sa, uv[0])?, normal(sb, uv[1])?);
    let frame = across_frame(n.cross(along), n)?;
    let bend = relative_bend([sa, sb], uv, frame, [reach, reach])?;
    let least = bend.lo.max(-bend.hi);
    let r = (na.dot(frame[0]) / na.dot(n)).abs();
    (least > 0.0 && r.is_finite()).then(|| (2.0 * r / least, 0.5 * r * r / least))
}

/// The frame `[e1, e2, n]` of the plane normal to `n`, `e1` the way `into` goes in it; `None`
/// where `into` runs along `n`.
fn across_frame(into: Vec3, n: Vec3) -> Option<[Vec3; 3]> {
    let e1 = Vec3::from((into - n * into.dot(n)).normalized()?);
    Some([e1, n.cross(e1), n])
}

/// The difference of the height Hessians of `so` and `sx` along `frame`'s `e1`, over the
/// plane of `frame` (`so`'s less `sx`'s), each enclosed over the ball of its `reach` about its
/// foot ([`height_hessian`]).
fn relative_bend(
    [so, sx]: [&Surface; 2],
    [uo, ux]: [Point2; 2],
    frame: [Vec3; 3],
    [ro, rx]: [f64; 2],
) -> Option<Ivl> {
    let ho = height_hessian(so, uo, ro, frame)?;
    let hx = height_hessian(sx, ux, rx, frame)?;
    Some(ho[0] - hx[0])
}

/// The parameter of the foot of `at` (a point of surface `own`'s patch) on the crossing
/// stretch along `own`'s `side` over `over`, with pcurves `pcurves` (caller's order), where
/// `at` lies in the stretch's coincidence strip (row PF3006): the foot (the side's parameter
/// held at `at`) is inside the stretch, to the parameter's rounding, and `at` stands across the
/// side from it by `off` with `max(|d|, |d + rate off|) + bend off^2 / 2 <= tol`, `d` the walls'
/// gap at the foot, `rate` the rate it changes at going from the side to `at`, negative
/// where they close ([`SideFoot::parting`]), and `bend` the most their slopes part per unit across
/// ([`SideFoot::bend`], enclosed over balls about the feet): the walls stand within the
/// coincidence all the way from the side to `at`. `None` otherwise. Signed, as the crossing the
/// stretch stands for lies where the gap closes: with the two sizes added, a stretch past half
/// the coincidence off the other wall held no crossing of its own in its strip (row PF7452: a
/// loft's circle `0.9` of it off a cone, the crossing beside it traced as a second curve).
///
/// Read at the foot only (`d` and `rate` not enclosed): sampled, as the strip's width
/// (`Owed::RimStripWidth`). With the foot's parameter, `off`.
pub(super) fn strip_foot(
    walls: [&Surface; 2],
    tol: f64,
    own: usize,
    side: Side,
    over: &Extent1d,
    pcurves: &[Curve2; 2],
    at: Point2,
) -> Option<(f64, f64)> {
    let t = match side {
        Side::ULow | Side::UHigh => at.y,
        Side::VLow | Side::VHigh => at.x,
    };
    let past = t;
    let t = past.clamp(over.min(), over.max());
    let f = side_foot(walls, own, side, pcurves, t)?;
    if past != t {
        // Past the stretch's end by no more than the coincidence is the end's (row PF7890: a
        // plane's own edge meets a wall that twists `1e-9` beyond the end the edge makes).
        let beyond = match side {
            Side::ULow | Side::UHigh => Point2::new(f.at[0].x, past),
            Side::VLow | Side::VHigh => Point2::new(past, f.at[0].y),
        };
        let by = f.s[0].point(beyond).distance(f.point);
        if by.is_nan() || by > tol {
            return None;
        }
    }
    let off = (f.s[0].point(at) - f.point).length();
    let bend = f.bend(off.max(f.gap))?;
    let bend = bend.lo.abs().max(bend.hi.abs());
    let gap = f.gap.max((f.gap + f.parting * off).abs());
    (gap + bend * off * off / 2.0 <= tol).then_some((t, off))
}

/// `out` with the curves of `more` after its own, their nodes after its nodes, and what those owe:
/// every debt of the march that made them, beside `out`'s own.
fn joined_on(out: &mut Traced, more: Traced) {
    for kind in more.owed.into_iter().chain(more.also) {
        out.owe(kind);
    }
    let at = out.nodes.len();
    out.branches.extend(more.branches.into_iter().map(|mut b| {
        if let Ends::Open { start, end } = &mut b.ends {
            for e in [start, end] {
                if let End::Node(n) = e {
                    *n += at;
                }
            }
        }
        b
    }));
    out.nodes.extend(more.nodes);
    out.found_end |= more.found_end;
    out.arm_unread |= more.arm_unread;
}

/// How a place of one wall stands to the other ([`Pair::off`]).
#[derive(Clone, Copy, Debug)]
struct Off {
    /// Its parameters, and its foot's on the other wall.
    at: Point2,
    on: Point2,
    /// The distance, signed by the other wall's normal.
    by: f64,
}

/// The two walls at a point of a side of one, looking across the side ([`side_foot`]).
struct SideFoot<'a> {
    /// The side's own wall, and the other.
    s: [&'a Surface; 2],
    /// The point's parameters on each.
    at: [Point2; 2],
    point: Point3,
    /// The own wall's derivative across the side, and the other's normal.
    into: Vec3,
    n: Vec3,
    /// How far apart the walls stand there, and how fast that changes going across.
    gap: f64,
    rate: f64,
    /// `rate` signed: how fast the gap grows going from the side into its patch.
    parting: f64,
}

/// [`TOUCH_STEPS`] steps between every two of `marks`, and both ends of each.
fn stations(marks: &[f64]) -> impl Iterator<Item = f64> {
    marks
        .iter()
        .zip(marks.iter().skip(1))
        .flat_map(|(&lo, &hi)| {
            (0..=TOUCH_STEPS).map(move |i| lo + (hi - lo) * f64::from(i) / f64::from(TOUCH_STEPS))
        })
}

/// A point where a side meets the other patch, as a march starts from it.
fn seed_of(p: &RimPoint) -> Seed {
    let (surface, side) = p.on;
    Seed::found(p.point, p.uv, Site::Edge { surface, side })
}

impl SideFoot<'_> {
    /// How far apart the walls stand at the most between the foot and where they meet again,
    /// and how far across that is, closing at `rate` and bending apart by the least of
    /// [`SideFoot::bend`] over `reach`; `None` where they may not bend apart.
    fn dip(&self, reach: f64) -> Option<(f64, f64)> {
        let bend = self.bend(reach)?;
        let least = if bend.lo > 0.0 { bend.lo } else { -bend.hi };
        (least > 0.0).then(|| {
            let off = self.rate / least;
            (self.gap + 0.5 * self.rate * off, off)
        })
    }

    /// How fast the walls' slopes part going across the side ([`relative_bend`]), enclosed over
    /// balls of `reach` about the feet; `None` where that is not finite.
    fn bend(&self, reach: f64) -> Option<Ivl> {
        let frame = across_frame(self.into, self.n)?;
        let rel = relative_bend(self.s, self.at, frame, [reach; 2])?;
        (rel.lo.is_finite() && rel.hi.is_finite()).then_some(rel)
    }
}

/// The walls at the parameter `t` of `own`'s `side`, which runs along the other wall by
/// `pcurves` (caller's order). Read at the point: sampled.
fn side_foot<'a>(
    [sa, sb]: [&'a Surface; 2],
    own: usize,
    side: Side,
    [pa, pb]: &[Curve2; 2],
    t: f64,
) -> Option<SideFoot<'a>> {
    let (so, sx, po, px) = if own == 0 {
        (sa, sb, pa, pb)
    } else {
        (sb, sa, pb, pa)
    };
    let across = match side {
        Side::ULow | Side::UHigh => (1, 0),
        Side::VLow | Side::VHigh => (0, 1),
    };
    let (foot, ux) = (po.point(t), px.point(t));
    let n = normal(sx, ux)?;
    let into = so
        .jet::<1>(foot, [Approach::Above; 2])
        .get(across.0, across.1)?;
    let point = so.point(foot);
    let gap = (point - sx.point(ux)).dot(n);
    let inward = match side {
        Side::ULow | Side::VLow => 1.0,
        Side::UHigh | Side::VHigh => -1.0,
    };
    let rate = into.dot(n) / into.length();
    Some(SideFoot {
        s: [so, sx],
        at: [foot, ux],
        point,
        into,
        n,
        gap: gap.abs(),
        rate: rate.abs(),
        parting: inward * rate * gap.signum(),
    })
}

/// Whether a point of the walls' crossing at `uv` (caller's order), in a crossing stretch's
/// strip `off` from its foot on the side ([`strip_foot`]), is one the stretch stands for
/// (row PF3006, slice 2): the foot lies within the crossing's own band there, `off` times
/// the sine of the walls' angle at the point within the coincidence, so the crossing cannot
/// be told from the stretch's point. [`strip_foot`] reads the walls across the side at the
/// foot only; a crossing that leaves the side steeply along it (the walls' zero-rate line
/// through a touch on the side, which [`strip_foot`] reads within the coincidence all the
/// way across) is a crossing of its own, standing off the stretch by more than its band.
/// Read at the point (the normals not enclosed): sampled, as the strip (`Owed::RimStripWidth`).
pub(super) fn stands_for(s: [&Surface; 2], tol: f64, uv: [Point2; 2], off: f64) -> bool {
    band(s, tol, uv).is_some_and(|band| off <= band)
}

/// Whether the stretch `s` stands in for a crossing of the walls at `uv` (caller's order): the
/// walls are within `tol` all the way across the side to it ([`strip_foot`]), and it
/// cannot be told from the stretch's point there ([`stands_for`]). How far off the side it is
/// then, `None` where the stretch does not stand in for it.
fn stands_in(walls: [&Surface; 2], tol: f64, uv: [Point2; 2], s: &Stretch) -> Option<f64> {
    let (own, side) = s.on;
    let &at = uv.get(own)?;
    let (_, off) = strip_foot(walls, tol, own, side, &s.over, &s.pcurves, at)?;
    stands_for(walls, tol, uv, off).then_some(off)
}

/// The crossing's own band at the point at `uv` (caller's order): `tol` over the sine of the
/// walls' angle there, the distance a point of the crossing can stand from another and not be
/// told from it ([`stands_for`]); infinite where the walls are parallel, `None` where a
/// normal cannot be had. Read at the point: sampled.
pub(super) fn band([sa, sb]: [&Surface; 2], tol: f64, [ua, ub]: [Point2; 2]) -> Option<f64> {
    let (na, nb) = (normal(sa, ua)?, normal(sb, ub)?);
    let sine = na.cross(nb).length() / (na.length() * nb.length());
    Some(tol / sine)
}

/// Stretch `s` cut at `cuts` (node, parameter; in order): each piece with the nodes it ends
/// at. `None` where a piece's curve cannot be cut.
fn pieces(s: &Stretch, cuts: &[(usize, f64)]) -> Option<Vec<(Stretch, [Option<usize>; 2])>> {
    let mut out = Vec::with_capacity(cuts.len() + 1);
    let mut from: (f64, Option<usize>) = (s.over.min(), None);
    let stops = cuts
        .iter()
        .map(|&(n, t)| (t, Some(n)))
        .chain([(s.over.max(), None)]);
    let [pa, pb] = &s.pcurves;
    let end = |t: f64| StretchEnd {
        point: s.curve.point(t),
        uv: [pa.point(t), pb.point(t)],
        corner: false,
    };
    for (to, node) in stops {
        if let Some(over) = Extent1d::new(from.0, to).filter(|o| o.length() > 0.0) {
            let mut piece = s.clone();
            piece.over = over;
            if let Curve::Nurbs(c) = &s.curve {
                piece.curve = Curve::Nurbs(Arc::new(c.trimmed(over).ok()?));
            }
            let [e0, e1] = &mut piece.ends;
            if from.1.is_some() {
                *e0 = end(over.min());
            }
            if node.is_some() {
                *e1 = end(over.max());
            }
            out.push((piece, [from.1, node]));
        }
        from = (to, node);
    }
    Some(out)
}

impl Branch {
    /// The 3D curve's point at the middle of its parameter.
    fn curve_at_middle(&self) -> Point3 {
        let (lo, hi) = self.curve.knot_vector().ends();
        Curve::Nurbs(Arc::clone(&self.curve)).point(0.5 * (lo + hi))
    }
}

/// Whether `p`, within `tol` of the intersection, is on one of `branches`: no farther than
/// `tol` and the branch's own bound together. [`Cut::Undecided`] where the distance to one of
/// them decides nothing and no other holds `p`.
pub(super) fn on_branch(
    p: Point3,
    branches: &[Branch],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let allowance = |b: &Branch| tol + b.certificate.curve.to_surfaces().mm();
    within_of_branch(p, branches, allowance, tol, budget, stop)
}

/// [`on_branch`], by each branch's `allowance`: whether `p` is no farther from one than that.
pub(super) fn within_of_branch(
    p: Point3,
    branches: &[Branch],
    allowance: impl Fn(&Branch) -> f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let mut undecided = false;
    for b in branches {
        let allowance = allowance(b);
        let (lo, hi) = b.curve.knot_vector().ends();
        let Some(over) = Extent1d::new(lo, hi) else {
            undecided = true;
            continue;
        };
        let aim = Aim::Decide {
            allowance,
            width: 1e-3 * tol,
        };
        let curve = Curve::Nurbs(Arc::clone(&b.curve));
        match point_curve_gap(p, &curve, &over, aim, budget, stop).map_err(Cut::from) {
            Ok(gap) => match gap.exceeds(allowance) {
                Some(false) => return Ok(true),
                Some(true) => {}
                None => undecided = true,
            },
            Err(Cut::Undecided) => undecided = true,
            Err(end @ Cut::End(_)) => return Err(end),
        }
    }
    if undecided {
        Err(Cut::Undecided)
    } else {
        Ok(false)
    }
}

/// A curve's boxes over the ranges [`runs_near`] halves it into, each worked out once and
/// kept (row PF3239): the search of the rest asks every curve against hundreds of pairs, and
/// each time halved the same ranges again (`rod_into_thread`: 11140 boxes asked, 300 distinct).
/// A box is a function of the curve and the range's bits alone, so the one kept is the one
/// made again, bit for bit, and what is decided with it is unchanged.
pub(super) struct CurveBoxes<'c> {
    curve: &'c Curve,
    kept: BTreeMap<(u64, u64), Option<Extent3d>>,
}

impl<'c> CurveBoxes<'c> {
    /// No box of `curve` kept yet.
    pub(super) const fn new(curve: &'c Curve) -> Self {
        Self {
            curve,
            kept: BTreeMap::new(),
        }
    }

    /// The box of the curve over `[a, b]` (`None` where its enclosure is not finite).
    fn over(&mut self, a: f64, b: f64) -> Option<Extent3d> {
        let curve = self.curve;
        *self
            .kept
            .entry((a.to_bits(), b.to_bits()))
            .or_insert_with(|| {
                let p = curve.enclose_over(a, b);
                Extent3d::hull([
                    Point3::new(p.x.lo, p.y.lo, p.z.lo),
                    Point3::new(p.x.hi, p.y.hi, p.z.hi),
                ])
            })
    }
}

/// Whether `curve` over `over` comes within `tol` of `region`, by its boxes, halved until one
/// near it is no larger than the region.
///
/// Charges one unit per box (row PF1544: a curve lying along a surface it touches keeps
/// many boxes near a long region, and the halving ran for minutes unbudgeted).
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn runs_through(
    curve: &Curve,
    over: Extent1d,
    region: &Extent3d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let mut boxes = CurveBoxes::new(curve);
    Ok(runs_near(&mut boxes, over, region, tol, budget, stop)?.is_some())
}

/// [`runs_through`], with the ends of the stretch of `over` whose box came within `tol` of
/// `region` (`None`: the curve does not), and the curve's boxes kept in `boxes` for the next
/// region.
///
/// # Errors
///
/// As [`runs_through`].
pub(super) fn runs_near(
    boxes: &mut CurveBoxes<'_>,
    over: Extent1d,
    region: &Extent3d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, SsiError> {
    let size = region.max_length().max(tol);
    let mut stack = vec![(over.min(), over.max())];
    while let Some((a, b)) = stack.pop() {
        budget.charge(1)?;
        stop.check()?;
        let Some(bbox) = boxes.over(a, b) else {
            return Ok(Some((a, b)));
        };
        if bbox.are_disjoint(region, tol) {
            continue;
        }
        let m = 0.5 * (a + b);
        if bbox.max_length() <= size || !(a < m && m < b) {
            return Ok(Some((a, b)));
        }
        stack.extend([(m, b), (a, m)]);
    }
    Ok(None)
}

/// A region decided and its answer built, each once ([`rim_stretch`], row PF6628).
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::cast_precision_loss)]
mod once_tests {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net as Points, NurbsSurface};

    use super::super::intersect_sampled;
    use super::*;

    const TOL: f64 = 1e-6;

    /// A march's debts go with its curves to the answer they join, each beside what the answer
    /// owes already, where no strip or node says them again.
    #[test]
    fn a_joined_march_s_debts_are_all_told() {
        let mut out = Traced {
            owed: Some(Owed::BoundaryCurve),
            ..Traced::default()
        };
        let march = Traced {
            owed: Some(Owed::TraceOnFoundCurve),
            found_end: true,
            ..Traced::default()
        };
        joined_on(&mut out, march.clone());
        let told = |t: &Traced| {
            let mut all: Vec<Owed> = t.debts().collect();
            all.sort_unstable();
            all
        };
        let mut want = vec![
            Owed::BoundaryCurve,
            Owed::TraceOnFoundCurve,
            Owed::FoundCurveEnd,
        ];
        want.sort_unstable();
        assert_eq!(told(&out), want);

        // what stands in `also` goes along too
        let more = Traced {
            also: vec![Owed::RimStripWidth],
            ..march
        };
        joined_on(&mut out, more);
        want.push(Owed::RimStripWidth);
        want.sort_unstable();
        assert_eq!(told(&out), want);
    }

    /// The patch of degree `d` along u (simple inner knots a unit apart) and of degree 1 along
    /// `y`, whose `n` rows of control points are at `[x, z] = at(i, y)` on the two ends of `y`.
    fn patch(
        d: usize,
        n: usize,
        y: [f64; 2],
        at: impl Fn(usize, f64) -> [f64; 2],
    ) -> (Surface, Extent2d) {
        let spans = n - d;
        let mut ku = vec![0.0; d];
        ku.extend((0..=spans).map(|i| i as f64));
        ku.extend(vec![spans as f64; d]);
        let points = (0..n)
            .flat_map(|i| y.map(|y| (i, y)))
            .map(|(i, y)| {
                let [x, z] = at(i, y);
                [x, y, z]
            })
            .collect();
        let s = NurbsSurface::new(
            KnotVector::new(d, ku).unwrap(),
            KnotVector::new(1, vec![y[0], y[0], y[1], y[1]]).unwrap(),
            Points::new(n, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let e = Extent2d::from_bounds(0.0, y[0], spans as f64, y[1]).unwrap();
        (Surface::Nurbs(Arc::new(s)), e)
    }

    /// A sheet over the floor `z = 0`, `[0, 4]` each way: it lies on the floor from `x = 2` out
    /// and turns up and over. With `dips` it comes down to touch the floor from above along a
    /// line inside both patches. With `to_rim` it goes on over the floor's side `x = 0` and
    /// ends along that side, rising from it on one side of `y = 2.5` and falling on the other:
    /// a crossing stretch on both rims with a touch on it.
    fn sheet(dips: bool, to_rim: bool) -> (Surface, Extent2d) {
        let mut rows = vec![
            [2.0, 0.0],
            [3.0, 0.0],
            [4.0, 0.0],
            [5.0, 0.0],
            [6.0, 0.0],
            [8.0, 1.0],
            [8.0, 4.0],
            [4.0, 6.0],
        ];
        if dips {
            // `(2 + 4 (-1) + 2) / 6 = 0` at the knot, with no slope there.
            rows.extend([[1.5, 2.0], [1.0, -1.0], [0.5, 2.0]]);
        }
        rows.extend([[0.4, 4.0], [0.3, 6.0]]);
        let free = rows.len();
        if to_rim {
            rows.extend([[-1.0, 6.0], [-1.0, 0.0], [0.0, 0.0]]);
        }
        patch(3, rows.len(), [1.0, 6.0], |i, y| {
            let [x, z] = rows[i];
            if i == free + 1 {
                [x, y - 2.5]
            } else if i == free + 2 {
                [x, z]
            } else {
                [x + 0.2 * y, z]
            }
        })
    }

    /// The pair shares a region in every case. Where the sheet dips to the floor again the
    /// answer beside the region cannot be decided: the pair is refused at a point of the region
    /// for the units of one reading of the sides, one decision and one attempt, with and
    /// without a rim stretch with a touch, and never goes to the survey (`rim_stretch` hands a
    /// pair over by `Err`). Where it does not dip the same steps give the answer.
    #[test]
    fn a_region_whose_answer_is_undecided_is_tried_once_and_refused() {
        let res = Resolution::new(Length::from_mm(TOL)).unwrap();
        let acc = [Accuracy::new(Length::from_mm(TOL)).unwrap(); 2];
        let tol = coincident(res, acc[0], acc[1]).mm();
        let stop = Stop::new();
        let floor = patch(1, 2, [0.0, 4.0], |i, _| [4.0 * i as f64, 0.0]);
        for (dips, to_rim, turned) in [
            (true, false, false),
            (true, false, true),
            (true, true, false),
            (true, true, true),
            (false, false, false),
            (false, true, false),
        ] {
            let case = format!("dips {dips}, to the rim {to_rim}, turned {turned}");
            let other = sheet(dips, to_rim);
            let [a, b] = ordered(usize::from(turned), [&floor, &other]);
            let (s, e) = ([&a.0, &b.0], [&a.1, &b.1]);
            let images = Sides::imaged(s, e).images;
            let pair = Pair::of(s, &images, e, acc, res, tol, Rule::CERTIFIED);
            assert!(
                pair.own && sides_say(pair.s, pair.e, tol) == SidesSay::MayShare,
                "{case}"
            );

            let mut once = Budget::unlimited();
            let found = pair.rims(&mut once, &stop).unwrap().unwrap();
            assert_eq!(pair.touching(&found).is_some(), to_rim, "{case}");
            let region = pair.region(&found, &mut once, &stop).ok().flatten();
            let region = region.unwrap_or_else(|| panic!("no region: {case}"));
            let at = region.witness().unwrap();
            let built = pair.answer_beside(found, Some(region), &mut once, &stop);
            assert_eq!(matches!(built, Err(Cut::Undecided)), dips, "{case}");
            assert_eq!(built.is_ok(), !dips, "{case}");

            let mut used = Budget::unlimited();
            let got = rim_stretch(s, e, acc, None, res, Rule::CERTIFIED, &mut used, &stop).unwrap();
            let Ok(got) = got else {
                panic!("sent to the survey: {case}");
            };
            assert_eq!(used.used(), once.used(), "{case}");
            assert_eq!(got.err(), dips.then_some(at), "{case}");

            let whole = intersect_sampled(
                s[0],
                e[0],
                s[1],
                e[1],
                acc,
                res,
                Length::from_mm(1e-3),
                &mut Budget::unlimited(),
                &stop,
            );
            match whole {
                Ok((t, owed)) => {
                    assert!(!dips && !t.coincident.is_empty(), "{case}");
                    assert_eq!(owed, Some(Owed::CoincidentPatches), "{case}");
                }
                Err(SsiError::Unresolved { at: p, .. }) => {
                    assert!(dips && (p - at).length() < TOL, "{case}: {p:?}");
                }
                Err(x) => panic!("{case}: {x:?}"),
            }
        }
    }
}
