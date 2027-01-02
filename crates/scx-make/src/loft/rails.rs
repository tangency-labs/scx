// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_rails.rs` (`loft_rails`,
// `station_map`, `centroid`, `interpolate_g` and the anchors of `Loft`) at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). The station
// maps are SolidCraft's (`crates/kernel/src/ loft_rails.rs` at 52afe21: `railed`,
// `station_map`, `rail`, `centroid`), moved into the kernel so no application builds them;
// the certificate and the placement of the stations are new (tangency-labs/solidcore#3140,
// its hull case).
// Changes: the sections are the loft's (matched, one curve each on `u` in `[0, n]`), so a
// rail's guided point is the closest point of the section's pieces, read in closed form,
// and its wire parameter is the curve's `u`; the plain loft is the loft's own skin through
// the sections (its ends kept), not a curve per control point; the stations are placed and
// certified by MK10's loop ([`Guides`]), which refuses a span unproved at the cap as the pin
// does (`RailPastStationCap`, PF1775). A rail crossing a station's plane more than once is
// refused, as in the pin. Errors are typed.

//! [`loft_rails`]: a loft held to one or more rails (research 75 §4.1; task `MK10b`).
//!
//! The sections are matched and skinned as [`loft`](super::loft)'s: that skin is the *plain
//! loft*. Each rail meets each section where it crosses the section's plane, at the nearest
//! point of the section within the larger of the document's resolution and the loft's
//! tolerance; that point's `u` is the rail's guided point there, and the step from the
//! crossing to it is its nudge. A rail met farther than the resolution is held through the
//! section's point, and the move is reported ([`LoftCertificate::held`]) as a repair is
//! (`PF2320`: a rail drawn a hair off a section, past the pin's zone but within the
//! caller's tolerance, is built, not refused). A station `f` of the way across
//! the span between two sections takes the plain loft's row there, the guided point at the
//! `u` `f` of the way between the span's two (round the loop the shorter way), and the rail's
//! crossing of the plane through that point square to the sections' normals turned `f` of the
//! way ([`section_normals`] faces them), nudged by the nudges `f` of the way between. The station is the row moved so the
//! guided points land on those points:
//!
//! - **One rail.** The row turns about the loft's direction and sizes about its middle (its
//!   centroid by length), shifted along the loft as far as the rail leads or lags. One rail
//!   that guides every section at its middle has nothing to turn or size about, so each
//!   station only moves with it (the pin's #32177).
//! - **Two rails.** The row moves with the first, turns and sizes with the line between them
//!   ([`RailFit`]), and leans to follow the second.
//! - **Three or more** ([`MAX_RAILS`] at most). The sections are first refined
//!   ([`warp::refine`](super::warp)) and each station warped: one affine move fits the
//!   guided points, an inverse-multiquadric field takes up the rest, solved through the curve.
//!
//! The loft's direction at a station is the central difference of the plain loft's middles
//! over `1e-4` of the skin's parameter, the pin's convention; a section whose middles do not
//! part over it takes the nearest section's ([`direction_at`]). The maps move the row's control
//! points and keep its weights, so the station keeps its form and its `u`: the rail's node
//! on a station is the guided `u` and the crossing's parameter. MK10's loop
//! ([`loft_guided`](super::loft_guided)) places the stations where its certificate asks.
//!
//! **Where one rail turns between two sections** that go round with it, the loft's middle is not where the
//! rail is, and it would size the stations by that. Sections are laid in there first, across a corner and
//! where a bend begins and ends, and the loft runs straight where the rail does
//! ([`rail_turns`](super::rail_turns)). An end to be square is then left free if it is square by itself, and
//! refused if not ([`free_ends`]). The certificate names the sections given only.
//!
//! **Refused**, naming why: no rail or more than sixteen; a rail that does not cross a
//! section's or station's plane once ([`LoftRefusal::RailCrossing`]); a section whose facing
//! neither the loft nor its neighbour decides ([`LoftRefusal::Turning`]); a rail crossing a
//! section's plane farther from the section than the resolution and the tolerance
//! ([`LoftRefusal::OffSection`]); two rails at one point of a section; a station that
//! shrinks to nothing (one rail through the middle without guiding every section at its
//! middle, or two rails meeting); two rails that pass each other round the sections, unless all of
//! them run along the plain loft ([`LoftRefusal::RailsMeetApart`], [`LoftRefusal::CrossingUnsized`]);
//! one rail found at the loft's middle between two sections,
//! where a station stands or not ([`LoftRefusal::RailMeetsMiddle`]); three or more
//! rails along one line, or too close for the field's solve; and [`loft`](super::loft)'s own.

use scx_brep::op::{Cx, Warning, WarningKind, note_owed};
use scx_brep::{Brep, Document, Entity, RegionId};
use std::sync::{Arc, OnceLock};

use core::f64::consts::TAU;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::eft::two_sum;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::bezier::patches_within;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

#[cfg(doc)]
use super::build::LoftCertificate;
use super::build::{Loft, LoftEnd, LoftFaces, Plan, RailHeld};
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::free::{Free, GAUSS_8};
use super::guide::{
    Guides, MAX_WIRES, RailNode, Rounds, Skins, Wire, WireAt, any_lean, check_tolerance, guided,
    paid, pay, proved, rail_corners, runs_straight, skinned, smooth_corners, turned_sections,
    turned_skin, wide_step,
};
use super::held::{HeldSections, LAID};
use super::rail_turns::{Along, COARSE, Rows, Walls, goes_by};
use super::rolled::{Corner, Rolled};
use super::rules::LoftRules;
use super::section::{Holds, Piece, Placed, Section};
use super::slab::At;
use super::space::nearest;
use super::warp::{WARP_SPANS, point_at, points_of, refine, warp_station, with_points};
use super::winding::{Pieces, Sight};
use crate::Made;
use crate::error::MakeError;
use crate::sweep::rail::{
    Each, Meet, Meeting, Rail, RailFault, Span, Unread, crossing_between, meeting_at,
};
use crate::sweep::{RailFit, apply, rail_map};

mod side_planes;

use side_planes::{Keep, SidePlane, carried, kept_map, side_planes, ways};

/// How finely [`Railed::keeps`] reads a span: every station the guide loop builds halving a
/// span evenly to [`MAX_WIRES`] wires (its stations are dyadic fractions of their span).
const KEPT_DEPTH: u32 = (MAX_WIRES - 1).ilog2();

/// The most rails a loft takes (the pin's `MAX_RAILS`).
pub const MAX_RAILS: usize = 16;

/// The loft through `sections`, made `how`, held to `rails` (each a clamped NURBS curve
/// crossing every section's plane once) within `tolerance`, the stations sized by `fit` for
/// one or two rails (the [module](self)'s construction, placed and certified by
/// [`loft_guided`](super::loft_guided)).
///
/// The work is [`loft_guided`](super::loft_guided)'s, with per station one row of the plain
/// loft, a crossing per rail and, for one or two rails, two more rows for the direction; three
/// or more rails add a field solve of the rails' count per station.
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: the refusals the [module](self) names,
/// [`loft_guided`](super::loft_guided)'s and [`loft`](super::loft)'s.
#[allow(clippy::too_many_arguments)] // the loft's inputs, the rails' and the run's
pub fn loft_rails(
    sections: &[Section],
    how: &Loft,
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    how.rules.check()?;
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = loft_rails_within(sections, how, rails, fit, tolerance, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// [`loft_rails`] under the caller's `budget`, for a loft that builds its rails first.
#[allow(clippy::too_many_arguments)] // the loft's inputs, the rails' and the run's
pub(super) fn loft_rails_within(
    sections: &[Section],
    how: &Loft,
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    super::leave::plain_only(how.ends)?;
    super::build::no_corners(how)?;
    if !(1..=MAX_RAILS).contains(&rails.len()) {
        return Err(LoftError::Refused(LoftRefusal::Rails { count: rails.len() }).into());
    }
    check_tolerance(tolerance, *doc)?;
    let crossed = crossed(rails);
    let to = |unguided| Holds {
        unguided,
        // (with the rule the loft without rails is meant, and that one is looked at)
        again: unguided && how.rules.own_walls && how.folds.iter().all(core::ops::Range::is_empty),
        connectors: &how.connectors,
        corners: &how.corners,
        rails: &crossed,
        within: tolerance.length().mm(),
        ..Holds::by(how.rules)
    };
    let plan = |unguided, budget: &mut Budget| {
        Plan::build(sections, how.ends, to(unguided), *doc, budget, stop)
    };
    along(&plan, rails, &crossed, fit, tolerance, cx, budget)
}

/// Makes a rail loft's sections matched, as the rails turn them or, asked for `true`, as without rails.
type Planned<'p> = dyn Fn(bool, &mut Budget) -> Result<Plan, LoftError> + 'p;

/// The loft of the `planned` sections along `rails`, the same as `crossed`.
fn along(
    planned: &Planned<'_>,
    rails: &[NurbsCurve<3>],
    crossed: &[Rail],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let stop = cx.stop;
    let res = cx.doc.resolution().zone().mm();
    let mut plan = planned(false, budget)?;
    lay_in(&mut plan, rails, fit, tolerance, res, budget, stop)?;
    let made = laid_along(
        &mut plan, planned, rails, crossed, fit, tolerance, cx, budget,
    );
    let Some(rows) = &plan.rows else {
        return made;
    };
    match made {
        Ok(mut made) => {
            // (of the sections given)
            let held = &mut made.faces.certificate.held;
            held.retain_mut(|h| {
                let section = rows.section(h.section);
                h.section = section.unwrap_or(h.section);
                section.is_some()
            });
            Ok(made)
        }
        Err(MakeError::Loft(e)) => Err(rows.named(e).into()),
        Err(e) => Err(e),
    }
}

/// [`along`] of a plan that has its sections, laid in ones too.
///
/// One or two rails turn smooth sections and circles so that each begins where the first rail meets
/// it. The walls between two that begin a part of a round apart draw in half way, and rails that lie
/// on the walls the sections have by themselves don't lie on those. So where two rails so guided would
/// be refused, the loft of the sections as they are matched without rails is asked for first
/// ([`unguided`]): if all of them run along it, it is the loft. Else the refusal stands. With
/// [`LoftRules::own_walls`] every loft is asked, and if it isn't that one, the plain loft of the
/// sections as the rails turned them; it is taken once every rail is proved on it ([`proved_on`]).
// perf: the sections matched and skinned once more where two rails would be refused, before any
// station is made; with the rule, for every loft whose rails are not on its plain walls.
#[allow(clippy::too_many_arguments)] // the plan, the rails' and the run's
fn laid_along(
    plan: &mut Plan,
    planned: &Planned<'_>,
    rails: &[NurbsCurve<3>],
    crossed: &[Rail],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let stop = cx.stop;
    ready(plan, rails, tolerance, budget, stop)?;
    let reach = Reach::new(cx.doc.resolution().zone().mm(), tolerance);
    let asked = plan.rules.own_walls && rails.len() > 1;
    if asked {
        let doc = *cx.doc;
        let (mut own, mut on) = (None, None);
        if let Some(plain) = unguided(planned, budget)? {
            on = proved_on(&plain, rails, crossed, fit, tolerance, doc, budget, stop)?;
            own = Some(plain);
        }
        if on.is_none() {
            // (rails that pair the sections' points in another way run along the loft so paired)
            own = None;
            on = proved_on(plan, rails, crossed, fit, tolerance, doc, budget, stop)?;
        }
        if let Some((guides, done)) = on {
            if let Some(own) = own {
                *plan = own;
            }
            plan.owe(cx);
            let mut made = skinned(plan, done, cx, budget)?;
            guides.owe(&mut made.body, cx);
            return Ok(made);
        }
    }
    let mut guides = Railed::new(
        plan,
        rails,
        crossed.to_vec(),
        fit,
        reach,
        false,
        budget,
        stop,
    )?;
    if !asked && rails.len() == 2 && guides.apart.iter().any(Option::is_some) {
        let own = planned(true, budget).and_then(|mut own| {
            ready(&mut own, rails, tolerance, budget, stop)?;
            let guides = Railed::new(
                &own,
                rails,
                crossed.to_vec(),
                fit,
                reach,
                true,
                budget,
                stop,
            )?;
            Ok((own, guides))
        });
        match own {
            Ok((own, along)) if along.plainly() => {
                (*plan, guides) = (own, along);
            }
            // (sections that have no loft of their own have none the rails could run along)
            Ok(_) | Err(LoftError::Refused(_)) => {}
            Err(e) => return Err(e.into()),
        }
    }
    plan.owe(cx);
    let mut made = guided(plan, &guides, tolerance, cx, budget)?;
    guides.owe(&mut made.body, cx);
    Ok(made)
}

/// The `planned` sections matched as without rails; `None` for sections that have no loft of their own.
fn unguided(planned: &Planned<'_>, budget: &mut Budget) -> Result<Option<Plan>, LoftError> {
    match planned(true, budget) {
        Ok(own) => Ok(Some(own)),
        Err(LoftError::Refused(_)) => Ok(None),
        Err(e) => Err(e),
    }
}

/// The plain loft of `plan` with every one of `rails` proved on it: its guides, which ask nothing of it,
/// and the skin the loop proved them on ([`proved`]). `None` where one of them leaves it, or where the
/// loop doesn't get to a proof: the rails then guide the loft. A rail that misses a section is refused
/// here ([`LoftRefusal::OffSection`]): it would be refused the same once it guides the loft.
///
/// The places [`Railed::runs_along`] reads only save the loop where a rail is away at one of them. What
/// a rail does between two of them the loop's bounds hold, over the whole of every span. A spent budget
/// and a stop come out as such.
// perf: the loop once, whose skin is the loft's where it proves the rails; else its work is lost.
#[allow(clippy::too_many_arguments)] // the plan, the rails' and the run's
fn proved_on<'a>(
    plan: &Plan,
    rails: &'a [NurbsCurve<3>],
    crossed: &[Rail],
    fit: RailFit,
    tolerance: Accuracy,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Railed<'a>, Rounds)>, LoftError> {
    let reach = Reach::new(doc.resolution().zone().mm(), tolerance);
    // (the rails, the sections' curves and the net are copied)
    let rail_points: usize = rails.iter().map(|r| r.points().len()).sum();
    let net = plan.curves.points().len();
    pay(
        rail_points.saturating_add(net.saturating_mul(2)),
        budget,
        stop,
    )?;
    let crossed = crossed.to_vec();
    let made =
        Railed::new(plan, rails, crossed, fit, reach, true, budget, stop).and_then(|along| {
            if !along.plainly() {
                return Ok(None);
            }
            let done = proved(plan, &along, Skins::Plain, tolerance, doc, budget, stop)?;
            Ok(Some((along, done)))
        });
    match made {
        // (it is as far off however the sections are matched)
        Err(missed @ LoftError::Refused(LoftRefusal::OffSection { .. })) => Err(missed),
        Err(LoftError::Refused(_) | LoftError::Unbounded { .. }) => Ok(None),
        made => made,
    }
}

/// Refuses a section of `plan` that stands on a step across a corner of its one rail ([`wide_step`]), and
/// lays sections in where the rail turns between two ([`rail_turns`](super::rail_turns)).
fn lay_in(
    plan: &mut Plan,
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LoftError> {
    let ([rail], [met]) = (rails, plan.crossings.as_slice()) else {
        return Ok(());
    };
    let tol = tolerance.length().mm();
    let met: Vec<f64> = met.iter().map(|c| c.t).collect();
    let normals: Vec<Vec3> = plan.placed.iter().map(|p| p.n).collect();
    if any_lean(&normals) {
        let middles = middles(plan, budget, stop)?;
        if let Some(refusal) = wide_step(rail, &met, &normals, &middles, tol, budget, stop)? {
            return Err(LoftError::Refused(refusal));
        }
    }
    if plan.rules.weighted_spacing {
        return Ok(()); // it is to be the loft it was, and that had no section laid in
    }
    let planes: Vec<Option<Vec3>> = normals.into_iter().map(Some).collect();
    let found = Along {
        mitre_chords: (plan.rules.mitre_chords
            && fit == RailFit::Scale
            && plan.ends.iter().all(LoftEnd::is_free))
        .then_some(Walls::Straight),
        rail,
        met: &met,
        planes: &planes,
        curves: &plan.curves,
        tol,
        res,
        up: None,
    }
    .rows(budget, stop)?;
    let ends = plan.ends;
    if !ends.iter().all(LoftEnd::is_free) {
        free_ends(plan, rail, &met, found.as_ref(), [tol, res], budget, stop)?;
    }
    let Some(rows) = found else {
        return if plan.ends == ends {
            Ok(())
        } else {
            plan.relaid(budget, stop)
        };
    };
    let mut at = Vec::with_capacity(rows.laid().len());
    for (k, laid) in rows.laid() {
        let hit = point_at(rail, laid.t)?;
        at.push((*k, Crossing { t: laid.t, hit }));
    }
    if let Some(met) = plan.crossings.first_mut() {
        for (k, crossing) in at {
            met.insert(k.min(met.len()), crossing);
        }
    }
    plan.lay_in(rows, budget, stop)
}

/// Leaves an end of `plan` free that is to be square where its one `rail` turns a corner at a section, or
/// sections are laid in (`rows`): the skin with a square end is one smooth curve through every section, that
/// loses the turn. The free loft leaves the end square by itself where the rail runs straight to the next
/// section and every point of the end goes square to its plane there, all equally far or up to a corner: that
/// is the extrusion the end is to go on from, to any order. Any other end is refused
/// ([`LoftRefusal::EndAtTurn`]).
fn free_ends(
    plan: &mut Plan,
    rail: &NurbsCurve<3>,
    met: &[f64],
    rows: Option<&Rows>,
    [tol, res]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LoftError> {
    let bad = LoftError::Defect(LoftDefect::Matching);
    let normals: Vec<Vec3> = plan.placed.iter().map(|p| p.n).collect();
    if rows.is_none() && !any_lean(&normals) {
        return Ok(());
    }
    pay(plan.curves.points().len(), budget, stop)?;
    let (curves, mut at) = match rows {
        Some(rows) => (rows.curves(&plan.curves)?, Vec::new()),
        None => (plan.curves.clone(), met.to_vec()),
    };
    if let Some(rows) = rows {
        let mut laid = rows.laid().iter().peekable();
        for k in 0..curves.count() {
            let own = laid.next_if(|(row, _)| *row == k).map(|(_, l)| l.t);
            let given = || met.get(rows.section(k)?).copied();
            at.extend(own.or_else(given));
        }
    }
    let count = at.len();
    let turned = turned_sections(
        core::slice::from_ref(rail),
        rows,
        count,
        |_, k| at.get(k).copied(),
        tol,
        budget,
        stop,
    )?;
    if rows.is_none() && turned.is_empty() {
        return Ok(());
    }
    let last = count.checked_sub(1).ok_or(bad)?;
    let sections = [0, met.len().saturating_sub(1)];
    let ends = plan
        .ends
        .iter_mut()
        .zip([(0, 1), (last, last.saturating_sub(1))]);
    for ((end, (k, next)), section) in ends.zip(sections) {
        if end.is_free() {
            continue;
        }
        let (Some(a), Some(b), Some(&from), Some(&to), Some(&n)) = (
            curves.curve(k),
            curves.curve(next),
            at.get(k),
            at.get(next),
            normals.get(section),
        ) else {
            return Err(bad);
        };
        pay(a.points().len().saturating_mul(4), budget, stop)?;
        let square = end.conditioned().is_some_and(|(_, _, angle)| angle == 0.0);
        let mut far = None;
        for way in [n, -n] {
            let on = goes_by(&a, &b, way, budget, stop)?;
            let on = on.filter(|[least, most]| *least >= 0.0 && *most > 0.0);
            far = far.or(on);
        }
        let corner = turned.iter().any(|&(k, _)| k == next);
        let straight = far.is_some_and(|[least, most]| corner || most - least <= res);
        if !(square && straight && runs_straight(rail, from, to, tol, budget, stop)?) {
            return Err(LoftError::Refused(LoftRefusal::EndAtTurn { section }));
        }
        *end = LoftEnd::Free;
    }
    Ok(())
}

/// The middle of each section of `plan`.
fn middles(plan: &Plan, budget: &mut Budget, stop: &Stop) -> Result<Vec<Point3>, LoftError> {
    let mut middles = Vec::with_capacity(plan.placed.len());
    for (k, p) in plan.placed.iter().enumerate() {
        middles.push(if p.pieces.is_empty() {
            let curve = plan.curves.curve(k);
            let curve = curve.ok_or(LoftError::Defect(LoftDefect::Matching))?;
            centroid_by(&curve, k, || pay(GAUSS_8.len(), budget, stop))?
        } else {
            paid(p.pieces.len(), budget, stop, || p.centre())?
        });
    }
    Ok(middles)
}

/// [`loft_rails`] on to the point `apex`: the loft through `sections`, one or more, to `apex`
/// past the last (the plain [`loft_to_point`](super::loft_to_point)'s skin, its last row
/// collapsed onto the apex), held to 1 to [`MAX_RAILS`] `rails` that run through every section
/// to the apex (the pin's `loft_to_point_with_rails`, #20985, and
/// `loft_sections_to_point_with_rails`, #34991; SolidCraft's `railed_to_point` takes up to its
/// `MAX_LOFT_RAILS`, 16, three or more warping each station). The rails' stations are placed
/// and certified as [`loft_rails`]'s; for three or more the sections are first refined for the
/// warp as [`loft_rails`] refines its sections.
///
/// Unlike the plain loft to a point this does not refuse a section of more than one piece: the
/// pin builds a pyramid on rails, and the walls meeting at the apex are the body check's to
/// decide (see `Owed::ApexCrossing` in scx-paths).
///
/// # Errors
///
/// As [`loft_rails`], and the plain loft to a point's refusals for the apex.
#[allow(clippy::too_many_arguments)] // the loft's inputs, the rails' and the run's
pub fn loft_rails_to_point(
    sections: &[Section],
    apex: Point3,
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    loft_rails_to_point_by(
        sections,
        apex,
        rails,
        fit,
        tolerance,
        LoftRules::as_saved(),
        cx,
    )
}

/// [`loft_rails_to_point`] by `rules`, as [`loft_rails`] takes them in its [`Loft`].
///
/// # Errors
///
/// As [`loft_rails_to_point`].
#[allow(clippy::too_many_arguments)] // the loft's inputs, the rails' and the run's
pub fn loft_rails_to_point_by(
    sections: &[Section],
    apex: Point3,
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    rules.check()?;
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = loft_rails_to_point_within(
        sections,
        apex,
        rails,
        fit,
        tolerance,
        rules,
        cx,
        &mut budget,
    );
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// [`loft_rails_to_point`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_rails_to_point_within(
    sections: &[Section],
    apex: Point3,
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    rules: LoftRules,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    if !(1..=MAX_RAILS).contains(&rails.len()) {
        return Err(LoftError::Refused(LoftRefusal::Rails { count: rails.len() }).into());
    }
    check_tolerance(tolerance, *doc)?;
    let crossed = crossed(rails);
    let plan = |unguided, budget: &mut Budget| {
        let to = Holds {
            apex: Some(apex),
            rails: &crossed,
            unguided,
            within: tolerance.length().mm(),
            rules,
            ..Holds::by(LoftRules::as_saved())
        };
        Plan::build(sections, [LoftEnd::Free; 2], to, *doc, budget, stop)
    };
    along(&plan, rails, &crossed, fit, tolerance, cx, budget)
}

/// Records on `body`, a rail loft's finished result, the sampled choices it was built on
/// ([`Railed::choices`]): the result's [`Brep::noted`] carries each `Basis::Sampled` note and its
/// warnings the matching `WarningKind::Sampled`, on no edge ([`note_owed`], PF5491) (PF5455; owed
/// in the scratch alone, a caller that never settles its scratch lost it).
pub(super) fn owe_choices(choices: &[Owed], body: &mut Brep, cx: &mut Cx<'_>) {
    for &owed in choices {
        let mark = cx.scratch.owed_mark();
        // Sampled: Owed::KeptSpan (the pin decides per station, side_planes::kept_map) and
        // Owed::StationAxis (the pin reads the built stations' coefficients, folds_back).
        cx.scratch.owe(owed, None);
        // kept at body level (PF5491): the warnings read it off the body
        let _ = note_owed(body, cx.scratch, mark);
    }
}

/// Makes `plan` ready for `rails`: three or more warp each station, which moves its control points,
/// so the sections (and the apex's collapsed row) take the spans the warp needs first
/// (SolidCraft's `refined_for_rails`); and where a rail turns a corner at a section, so does the
/// plain loft, whose rows the stations are, by the rail's share of its turn from section to section
/// ([`turned_sections`]; [`guide`](super::guide), "A rail that turns a corner").
fn ready(
    plan: &mut Plan,
    rails: &[NurbsCurve<3>],
    tolerance: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LoftError> {
    let mut shares = Vec::new();
    if plan.ends.iter().all(LoftEnd::is_free) {
        let met = |rail: usize, k: usize| Some(plan.crossings.get(rail)?.get(k)?.t);
        let tol = tolerance.length().mm();
        shares = turned_sections(
            rails,
            plan.rows.as_ref(),
            plan.v.len(),
            met,
            tol,
            budget,
            stop,
        )?;
        if let ([rail], [met]) = (rails, plan.crossings.as_slice()) {
            let met: Vec<f64> = met.iter().map(|c| c.t).collect();
            let normals: Vec<Vec3> = plan.placed.iter().map(|p| p.n).collect();
            if any_lean(&normals) {
                let middles = middles(plan, budget, stop)?;
                let turned: Vec<usize> = shares.iter().map(|&(k, _)| k).collect();
                let shown = if plan.rows.is_some() {
                    COARSE * tol
                } else {
                    tol
                };
                let smooth = smooth_corners(
                    rail, &met, &normals, &middles, &turned, tol, shown, budget, stop,
                )?;
                let named = smooth.into_iter().filter_map(|k| match &plan.rows {
                    Some(rows) => rows.section(k),
                    None => Some(k),
                });
                plan.warnings.extend(named.map(may_straddle));
            }
        }
        plan.corners = shares.iter().map(|&(k, _)| k).collect();
        plan.turned = plan.rows.is_some().then(|| shares.clone());
    }
    if rails.len() >= 3 {
        plan.curves = refine(&plan.curves, WARP_SPANS.max(rails.len()))?;
    }
    // Equal neighbours keep their shape between them, corners or not ([`held`](super::held)).
    if plan.ends.iter().all(LoftEnd::is_free) && !plan.rules.weighted_spacing {
        let legs = plan.rows.as_ref().map_or(&[][..], Rows::legs);
        plan.held = HeldSections::of(&plan.curves, &plan.v, &shares, legs, budget, stop)?;
    }
    if let Some(held) = &plan.held {
        plan.plain = held.plain(&plan.curves, &plan.v, budget, stop)?;
    } else if !shares.is_empty() {
        plan.plain = turned_skin(&plan.curves, &plan.v, &shares, budget, stop)?;
    } else if rails.len() >= 3 {
        plan.plain = plan.skin(&plan.curves, &plan.v, &[])?;
    }
    Ok(())
}

/// The warning of a section the loft runs through smooth where its rail may turn a corner
/// ([`smooth_corners`]).
pub(super) fn may_straddle(section: usize) -> Warning {
    Warning {
        entity: Entity::Region(RegionId::OUTSIDE),
        kind: WarningKind::SectionMayStraddleCorner { section },
    }
}

/// The rails as their crossings are found.
pub(super) fn crossed(rails: &[NurbsCurve<3>]) -> Vec<Rail> {
    let rail = |r: &NurbsCurve<3>| Rail::Nurbs(Arc::new(r.clone()));
    rails.iter().map(rail).collect()
}

/// Where a rail crosses a section's plane: its parameter and the point.
#[derive(Debug, Clone, Copy)]
pub(super) struct Crossing {
    t: f64,
    pub(super) hit: Point3,
}

/// Where each of the `rails` crosses the plane of each section, by rail; a rail that meets the
/// plane more than once, or lies in it along a run, is met at the place on the section
/// ([`meeting_at`], [`met_on`]) within `within` ([`Reach::within`]), `apex` the point the loft
/// runs on to after the last section, if any. The meetings then must keep to the slab between
/// each two sections ([`in_slab`]).
pub(super) fn crossings(
    placed: &[Placed],
    rails: &[Rail],
    res: f64,
    within: f64,
    apex: Option<Point3>,
) -> Result<Vec<Vec<Crossing>>, LoftError> {
    if rails.is_empty() {
        return Ok(Vec::new());
    }
    // A plane's crossing does not depend on which way its normal faces.
    let on = |(rail, r): (usize, &Rail)| -> Result<Vec<Crossing>, LoftError> {
        let mut out: Vec<Crossing> = Vec::with_capacity(placed.len());
        let mut order: Vec<Met> = Vec::with_capacity(placed.len());
        for (section, p) in placed.iter().enumerate() {
            let unit =
                p.n.normalized()
                    .ok_or(LoftError::Refused(LoftRefusal::StepInPlane))?;
            let refused = |fault| {
                LoftError::Refused(LoftRefusal::RailCrossing {
                    rail,
                    at: WireAt::Section(section),
                    fault,
                })
            };
            let (crossing, met) = match meeting_at(r, p.origin, unit, res).map_err(refused)? {
                Meeting::Crosses(t, hit) => (Crossing { t, hit }, Met::once(t)),
                Meeting::Several { meets, lies } => {
                    let prev = section.checked_sub(1).and_then(|k| placed.get(k));
                    let next = placed.get(section + 1).map(Placed::centre).or(apex);
                    let side = loft_side(prev.map(Placed::centre), next, p.origin, unit);
                    let at = |q| Ok::<_, LoftError>((on_section(p, q).2, ()));
                    let twice = || refused(RailFault::Twice);
                    let (t, hit, ()) = met_on(&meets, within, side, at, twice)?;
                    (Crossing { t, hit }, Met::of(t, &meets, lies))
                }
            };
            if let (Some(i), Some(a)) = (section.checked_sub(1), order.last()) {
                slab_between(i, a, &met).map_err(|a| a.refusal(rail))?;
            }
            out.push(crossing);
            order.push(met);
        }
        one_way(&order, false).map_err(|a| a.refusal(rail))?;
        Ok(out)
    };
    rails.iter().enumerate().map(on).collect()
}

/// A rail's meeting with one section, for [`in_slab`]: the parameter it is met at, and the
/// parameters of every place it meets the section's plane ([`meeting_at`]; only `t` where it
/// crosses it once, none for a section in space), `lies` where a run of the rail lies in the
/// plane.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Met {
    pub(super) t: f64,
    pub(super) places: Vec<f64>,
    pub(super) lies: bool,
}

impl Met {
    /// Met at `t`, the plane's one crossing (or a section in space's nearest point).
    pub(super) fn once(t: f64) -> Self {
        Self {
            t,
            places: Vec::new(),
            lies: false,
        }
    }

    /// Met at `t`, one of the places `meets` of [`Meeting::Several`].
    pub(super) fn of(t: f64, meets: &[Meet], lies: bool) -> Self {
        Self {
            t,
            places: meets.iter().map(|m| m.t).collect(),
            lies,
        }
    }
}

/// How a rail's meetings with the sections leave the slab the stations cut ([`in_slab`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Astray {
    /// The rail meets `section`'s plane again between its meetings with it and a section
    /// beside it: `fault` is [`RailFault::InPlane`] where a run of it lies in the plane,
    /// else [`RailFault::Twice`] (the refusal [`crossing_between`] gives).
    Plane { section: usize, fault: RailFault },
    /// Its meetings' parameters do not run one way along it.
    TurnsBack,
}

impl Astray {
    /// The refusal for rail `rail`.
    pub(super) fn refusal(self, rail: usize) -> LoftError {
        LoftError::Refused(match self {
            Self::Plane { section, fault } => LoftRefusal::RailCrossing {
                rail,
                at: WireAt::Section(section),
                fault,
            },
            Self::TurnsBack => LoftRefusal::RailTurnsBack { rail },
        })
    }
}

/// Whether a rail met at `met` on each section, in order, keeps to the slab between each two
/// sections, as each station between them (a plane cut of the sheet, met at its one crossing
/// between the sections', [`crate::sweep::rail::crossing_between`]) needs (ld-review-2 G2):
/// the rail meets neither section's plane strictly between its meetings with the two (a
/// crossing, or an end of a run in it: there it leaves the slab, or runs along a section's
/// plane off the section), and the meetings' parameters run one way along it. The pin walks a
/// cursor along the rail from section to section (`rail_crossing`) and refuses a crossing
/// behind it ("not reached"). `strict`: two sections met at one parameter turn back too (a
/// loft with a section in space, as before).
///
/// # Errors
///
/// The first [`Astray::Plane`] by pairs of sections in order, then [`Astray::TurnsBack`].
pub(super) fn in_slab(met: &[Met], strict: bool) -> Result<(), Astray> {
    for (i, w) in met.windows(2).enumerate() {
        if let [a, b] = w {
            slab_between(i, a, b)?;
        }
    }
    one_way(met, strict)
}

/// [`in_slab`]'s test of the pair of sections `i` and `i + 1`, met at `a` and `b`: neither
/// plane is met strictly between. Run as each section is met, so a rail refuses at the first
/// pair it leaves.
///
/// # Errors
///
/// [`Astray::Plane`] on the first of the two whose plane is met between.
pub(super) fn slab_between(i: usize, a: &Met, b: &Met) -> Result<(), Astray> {
    let (lo, hi) = if a.t <= b.t { (a.t, b.t) } else { (b.t, a.t) };
    for (section, m) in [(i, a), (i + 1, b)] {
        if m.places.iter().any(|&x| lo < x && x < hi) {
            let fault = if m.lies {
                RailFault::InPlane
            } else {
                RailFault::Twice
            };
            return Err(Astray::Plane { section, fault });
        }
    }
    Ok(())
}

/// [`in_slab`]'s test that the meetings `met` run one way along the rail (`strict`: no two at
/// one parameter).
///
/// # Errors
///
/// [`Astray::TurnsBack`].
pub(super) fn one_way(met: &[Met], strict: bool) -> Result<(), Astray> {
    let steps = met.windows(2).filter_map(|w| match w {
        [a, b] => Some(b.t - a.t),
        _ => None,
    });
    let (mut up, mut down, mut level) = (false, false, false);
    for d in steps {
        up |= d > 0.0;
        down |= d < 0.0;
        level |= d.is_nan() || d == 0.0;
    }
    if (up && down) || (strict && level) {
        return Err(Astray::TurnsBack);
    }
    Ok(())
}

/// The side of a section's plane through `origin` square to the unit `n` that the loft lies on
/// (`true` along `n`), read from a point of the section before it (`prev`) or of what comes
/// after it (`next`, the next section or the apex): `None` where both are given (a section
/// between two, the loft on both sides), neither is, or the point lies in the plane.
pub(super) fn loft_side(
    prev: Option<Point3>,
    next: Option<Point3>,
    origin: Point3,
    n: UnitVec3,
) -> Option<bool> {
    let ((Some(q), None) | (None, Some(q))) = (prev, next) else {
        return None;
    };
    let s = (q - origin).dot(n.as_vec());
    (s != 0.0).then_some(s > 0.0)
}

/// Which of the places a rail meets a section's plane ([`Meeting::Several`]) meets the section:
/// `distance` reads each place's distance from the section (and what else it reads), `within`
/// is the loft's reach ([`Reach::within`]: the loft's tolerance, at least the resolution), and
/// `side` the side of the plane the loft lies on ([`loft_side`]).
///
/// - The one place on the section, within `within`. The pin's `rail_crossing` takes the first
///   crossing on from its cursor (an open rail turned to start nearest the first section, the
///   last section's met from the rail's end) and refuses it off the section; a rail that meets
///   the plane again away from the section (one running on past the last section and back
///   across the first's plane away from it) is met where it meets the section, as the pin's.
/// - With none on it, the nearest, which the reach then holds or refuses
///   ([`LoftRefusal::OffSection`], as the pin refuses a crossing off the section).
/// - With more than one on it, the one departure (where the rail leaves the plane, the pin's
///   `plane_departures`; its `opened` opens a closed rail at its first departure on the
///   section) that leaves toward the loft. A rail drawn along a section's edge is met where
///   it leaves the section for the loft, so the leg lies on the section and the sheet holds
///   the rest of the rail; the pin takes the rail's first point, folding its sheet back over
///   the leg (docs/12 `rail-leg-inside-a-section`). Where no one departure leaves toward the
///   loft (a section between two, or places that all cross), `twice()`: a sheet through
///   either would fold.
///
/// "On the section" is the loft's tolerance, as the pin's (`d > tol` refused): a departure
/// within it of the section lies on it.
///
/// # Errors
///
/// `distance`'s, and `twice()` for more than one place on the section and no one departure
/// toward the loft among them.
pub(super) fn met_on<T, E>(
    meets: &[Meet],
    within: f64,
    side: Option<bool>,
    mut distance: impl FnMut(Point3) -> Result<(f64, T), E>,
    twice: impl Fn() -> E,
) -> Result<(f64, Point3, T), E> {
    let mut read = Vec::with_capacity(meets.len());
    for m in meets {
        let (d, x) = distance(m.at)?;
        read.push((*m, d, x));
    }
    let on: Vec<usize> = (0..read.len())
        .filter(|&i| read.get(i).is_some_and(|r| r.1 <= within))
        .collect();
    let pick = match on.as_slice() {
        [i] => *i,
        [] => (0..read.len())
            .min_by(|&i, &j| {
                let d = |k: usize| read.get(k).map_or(f64::NAN, |r| r.1);
                d(i).total_cmp(&d(j))
            })
            .ok_or_else(&twice)?,
        _ => {
            let toward =
                |i: &usize| side.is_some() && read.get(*i).is_some_and(|r| r.0.leaves == side);
            match on
                .iter()
                .copied()
                .filter(toward)
                .collect::<Vec<_>>()
                .as_slice()
            {
                [i] => *i,
                _ => return Err(twice()),
            }
        }
    };
    let (m, _, x) = read.into_iter().nth(pick).ok_or_else(twice)?;
    Ok((m.t, m.at, x))
}

/// The pin's bar (SolidCraft's `section_normals`, #12031) on `|n . m|` for two sections' unit
/// normals: at or past it (planes within 60 degrees) the second turns the short way from the
/// first.
const SHORT_TURN: f64 = 0.5;

/// The pin's bar (as [`SHORT_TURN`]) on `|n . d|` for a unit normal and the loft's unit
/// direction: at or under it the plane lies along the loft, which does not decide its facing.
/// scx reads the bar for a neighbour too: a section neither the loft nor its neighbour faces
/// past it is refused, not faced by the sign of a rounding residue (where the pin turns it by
/// the sign of `n . m` alone).
const ALONG: f64 = 1e-3;

/// The sections' unit normals, faced so the stations between two sections turn the right way
/// whichever way the sections' planes face (SolidCraft's `section_normals`, #12031): `planes`
/// holds each section's plane normal (`None` for a section in space, which takes the loft's
/// direction), and `direction(k)` the plain loft's direction at section `k`, asked only where
/// it decides.
///
/// - Two sections whose planes are within 60 degrees ([`SHORT_TURN`]) turn the short way, from
///   one normal to the next, also where the loft doubles back.
/// - Between planes farther apart the short way is a guess (at 90 degrees there is none, and
///   the sign of a rounding residue picked it: PF2724's quarter bend turned its middle station
///   the long way round), so each normal faces along the loft.
/// - A plane along the loft ([`ALONG`]) turns the short way from the section before, the first
///   section from the nearest section the loft decides; none decided, the first keeps its own.
///
/// Every sign read is of a product past a bar of `1e-3` or more, far past its rounding (unit
/// vectors, a few units in the last place), so no facing hangs on a rounding.
///
/// # Errors
///
/// [`LoftRefusal::Turning`] for a plane along the loft and square (to [`ALONG`]) to the
/// normal it would turn from; `direction`'s, and [`LoftRefusal::StepInPlane`] for a normal of
/// no length.
pub(super) fn section_normals(
    planes: &[Option<Vec3>],
    mut direction: impl FnMut(usize) -> Result<Vec3, LoftError>,
) -> Result<Vec<Vec3>, LoftError> {
    let unit = |n: Vec3| {
        n.normalized()
            .map(UnitVec3::as_vec)
            .ok_or(LoftError::Refused(LoftRefusal::StepInPlane))
    };
    // Section `k`'s normal faced along the loft, `None` where the loft does not decide it.
    let mut decided: Vec<Option<Option<Vec3>>> = vec![None; planes.len()];
    let mut forward = |k: usize| -> Result<Option<Vec3>, LoftError> {
        if let Some(Some(f)) = decided.get(k) {
            return Ok(*f);
        }
        let d = unit(direction(k)?)?;
        let f = match planes.get(k).copied().flatten() {
            Some(n) => {
                let n = unit(n)?;
                let facing = n.dot(d);
                (facing.abs() > ALONG).then(|| if facing < 0.0 { -n } else { n })
            }
            None => Some(d),
        };
        if let Some(slot) = decided.get_mut(k) {
            *slot = Some(f);
        }
        Ok(f)
    };
    // `n` turned to face `to`, refused where it is square to it to the bar.
    let turn = |n: Vec3, to: Vec3, span: usize| {
        let d = n.dot(to);
        if d.abs() <= ALONG {
            Err(LoftError::Refused(LoftRefusal::Turning { span }))
        } else {
            Ok(if d < 0.0 { -n } else { n })
        }
    };
    let mut normals: Vec<Vec3> = Vec::with_capacity(planes.len());
    for (k, plane) in planes.iter().enumerate() {
        // A section in space faces along the loft by its own direction.
        let n = match plane {
            Some(n) => unit(*n)?,
            None => forward(k)?.ok_or(LoftError::Refused(LoftRefusal::StepInPlane))?,
        };
        let faced = match normals.last().copied() {
            None => {
                if let Some(f) = forward(k)? {
                    f
                } else {
                    let mut first = None;
                    for j in k + 1..planes.len() {
                        if let Some(f) = forward(j)? {
                            first = Some(f);
                            break;
                        }
                    }
                    match first {
                        Some(f) => turn(n, f, k)?,
                        None => n,
                    }
                }
            }
            Some(prev) if n.dot(prev).abs() < SHORT_TURN => match forward(k)? {
                Some(f) => f,
                None => turn(n, prev, k.saturating_sub(1))?,
            },
            Some(prev) => turn(n, prev, k.saturating_sub(1))?,
        };
        normals.push(faced);
    }
    Ok(normals)
}

/// How far from a section a rail may meet it: within `res`, the document's resolution, it
/// meets it; past that, within the loft's tolerance, it is held through the section's point
/// and the move recorded ([`RailHeld`], `PF2320`); past both, refused.
#[derive(Debug, Clone, Copy)]
pub(super) struct Reach {
    pub(super) res: f64,
    /// The larger of the resolution and the loft's tolerance (mm).
    pub(super) within: f64,
}

impl Reach {
    pub(super) fn new(res: f64, tolerance: Accuracy) -> Self {
        Self {
            res,
            within: res.max(tolerance.length().mm()),
        }
    }

    /// The move to record (`Some` past the resolution) for a rail `d` from its section.
    ///
    /// # Errors
    ///
    /// [`LoftRefusal::OffSection`] past the reach (or `d` not a number).
    pub(super) fn meet(
        self,
        rail: usize,
        section: usize,
        d: f64,
    ) -> Result<Option<RailHeld>, LoftError> {
        if d.is_nan() || d > self.within {
            Err(LoftError::Refused(LoftRefusal::OffSection {
                rail,
                section,
            }))
        } else if d > self.res {
            Ok(Some(RailHeld {
                rail,
                section,
                moved: d,
            }))
        } else {
            Ok(None)
        }
    }
}

/// Where a rail meets a section: its parameter, the guided `u`, the point there and the
/// nudge onto it from the rail's crossing (or, for a section in space, its nearest point).
#[derive(Debug, Clone, Copy)]
pub(super) struct Anchor {
    pub(super) t: f64,
    pub(super) u: f64,
    pub(super) on: Point3,
    pub(super) nudge: Vec3,
}

/// The rails and the plain loft: [`Guides`] for [`loft_rails`] and
/// [`loft_rails_space`](super::loft_rails_space).
pub(super) struct Railed<'a> {
    /// See [`Parts::winding`].
    winding: Option<[f64; 2]>,
    /// The rules the loft is made by.
    rules: LoftRules,
    rails: &'a [NurbsCurve<3>],
    crossed: Vec<Rail>,
    /// The spans of each of `crossed`, made once: every station's plane is met with them.
    spans: Vec<Result<Vec<Span>, RailFault>>,
    plain: NurbsSurface<3>,
    v: Vec<f64>,
    normals: Vec<Vec3>,
    /// Per rail, per section.
    anchors: Vec<Vec<Anchor>>,
    fit: RailFit,
    pieces: usize,
    /// Whether the wires are closed loops (`u` round `[0, pieces]`) or open curves.
    closed: bool,
    size: f64,
    /// The planes the stations keep ([`side_planes`]): none for three or more rails.
    planes: Vec<SidePlane>,
    /// One rail along sections that lean to each other: how they turn. `plain` and `v` are then the
    /// loft's laid out without the turns.
    rolled: Option<Rolled>,
    /// What the unrolled loft's parameters owe.
    laid: Option<Owed>,
    res: f64,
    /// The larger of the resolution and the loft's tolerance: how far two rails meeting on
    /// the skin may ask for different points ([`Railed::meetings`]).
    within: f64,
    /// The rails held through a section's point past the resolution.
    held: Vec<RailHeld>,
    /// The corners of a loft with sections laid in ([`Parts::turned`]).
    turned: Option<Vec<(usize, f64)>>,
    /// One rail, guiding each section at its middle: the stations move with it
    /// ([`guided_at_the_middles`]).
    centred: bool,
    /// The sections met; a wire past them (the apex of a loft to a point) carries each rail's
    /// `u` on from the section before, not met there.
    sections: usize,
    /// For a closed loop, per span, how far each rail's `u` goes round it ([`Railed::ways`]),
    /// decided once before any station is built.
    ways: Vec<Vec<f64>>,
    /// Per span, why it has no station ([`Railed::settled`]): two rails pass each other there, or
    /// go round it so that neither way is the nearer. Asked only of a span that needs a station:
    /// where the plain loft follows the rails, nothing guides two of them to one point.
    apart: Vec<Option<LoftRefusal>>,
    /// Per span, whether its stations are the plain loft's own rows, as the rails that pass each other
    /// there run along it ([`Railed::runs_along`]).
    plainly: Vec<bool>,
    /// Per span, whether a rail is guided the longer way round because it runs that way itself, or
    /// the way was read at stations ([`Railed::way_round`]).
    round: Vec<bool>,
    /// Whether a station was built on such a span.
    round_built: OnceLock<()>,
    /// Per span, whether its stations keep the side planes and, if so, the rail they are
    /// carried with ([`Railed::keeps`], PF5455): decided once before any station is built
    /// and fixed through the loop's refinement.
    keeps: Vec<Option<Keep>>,
    /// Per span, what its stations turn about ([`Railed::axis`]): decided once before any
    /// station is built.
    axes: Vec<Axis>,
    /// Whether a station was built on a span whose axis was chosen by samples
    /// ([`Axis::Sampled`]).
    axis_built: OnceLock<()>,
    /// Whether a station was built on a kept span ([`Railed::owe`]).
    kept_built: OnceLock<()>,
}

/// Makes the plain loft through sections laid out without their turns ([`Rolled::unrolled`]).
pub(super) type Lay<'l> =
    dyn Fn(&CompatibleCurves<3>, &Rolled, &mut Budget) -> Result<At, LoftError> + 'l;

/// What a [`Railed`] is made of, past its anchors.
pub(super) struct Parts<'a> {
    /// How far the one rail winds around a circular tube on each straight
    /// leg of a mitre, in radians. A station then follows the chord.
    pub(super) winding: Option<[f64; 2]>,
    pub(super) rails: &'a [NurbsCurve<3>],
    pub(super) crossed: Vec<Rail>,
    pub(super) plain: NurbsSurface<3>,
    pub(super) v: Vec<f64>,
    pub(super) normals: Vec<Vec3>,
    pub(super) anchors: Vec<Vec<Anchor>>,
    pub(super) fit: RailFit,
    pub(super) pieces: usize,
    pub(super) closed: bool,
    /// The sections met: two rails within the resolution on one of these is refused.
    pub(super) sections: usize,
    pub(super) res: f64,
    /// The larger of the resolution and the loft's tolerance ([`Reach::within`]).
    pub(super) within: f64,
    /// The rails held through a section's point past the resolution.
    pub(super) held: Vec<RailHeld>,
    /// Of each wire met, whether it is a section with a plane (or the apex after one).
    pub(super) drawn: Vec<bool>,
    /// What one rail does at the sections it turns a corner at, and by how much it turns.
    pub(super) corners: Vec<(usize, Corner, f64)>,
    /// The shares of those ([`turned_sections`]) where sections are laid in
    /// ([`rail_turns`](super::rail_turns)).
    pub(super) turned: Option<Vec<(usize, f64)>>,
    /// Of each span, whether it is a leg, that runs straight as the rail does ([`Rows::legs`]); empty where
    /// there are no such rows.
    pub(super) legs: Vec<bool>,
    /// Whether nothing is asked of the loft at its ends. Else the plain rows are the loft's with those
    /// ends, laid out as `lay` makes it, and equal neighbours are not held ([`ready`]).
    pub(super) free: bool,
    /// The rules the loft is made by.
    pub(super) rules: LoftRules,
    /// Whether it is asked only if the rails run along the plain loft in every span
    /// ([`Railed::runs_along`]): nothing else is settled then.
    pub(super) plainly: bool,
}

/// What a span's stations turn about.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Axis {
    /// The loft's own direction: nothing is chosen, or it makes no difference.
    Own,
    /// The planes' normal, which is the loft's own direction too: every row is its own half turn
    /// about one line along it ([`half_turned`]), so nothing is chosen.
    Common(Vec3),
    /// Chosen by trial stations: the planes' normal, or `None` for the loft's own direction, no
    /// trial station having been found behind another.
    Sampled { normal: Option<Vec3> },
}

/// The heights along `normal` of a curve at [`TIPPED_AT`] even parts of each knot span.
fn heights(row: &NurbsCurve<3>, normal: Vec3) -> Option<Vec<f64>> {
    let mut out = Vec::new();
    for pair in row.knots().windows(2) {
        let &[a, b] = pair else { continue };
        if b > a {
            for i in 0..=TIPPED_AT {
                let t = a + (b - a) * f64::from(i) / f64::from(TIPPED_AT);
                let at = if i == 0 {
                    Approach::Above
                } else {
                    Approach::Below
                };
                out.push(Vec3::from_array(row.point(t, at).ok()?).dot(normal));
            }
        }
    }
    Some(out)
}

/// Whether every row of the closed skin `plain` is turned half round into itself about one line
/// along `normal`: then so is every row between them, its middle lies on that line, and the
/// loft's own direction is the normal.
///
/// Read exactly off what the skin is evaluated from, for a rational one its stored products `w P`
/// (rounded, so not its points' line): control point `i + m` of `2 m` is `i`'s half turn, at its
/// weight, in every row about the same line, and the knots of the second half are the first's moved
/// on. No rounding is allowed for, since a slack in the size of the coordinates hides a real drift far
/// from the origin. So a `normal` along no axis of the coordinates, across which nothing is read
/// exactly, says no, and so does a net a rounding off its half turn: the span's axis is then
/// sampled and owed.
fn half_turned(plain: &NurbsSurface<3>, normal: Vec3) -> bool {
    // a point's coordinate along the normal, and the two across it
    let split: fn([f64; 3]) -> [f64; 3] = match normal.to_array() {
        [_, 0.0, 0.0] => |p| p,
        [0.0, _, 0.0] => |[x, y, z]| [y, x, z],
        [0.0, 0.0, _] => |[x, y, z]| [z, x, y],
        _ => return false,
    };
    let knots = plain.knot_vector(ParamAxis::U);
    let (p, all) = (knots.degree(), knots.knots());
    let net = plain.weighted_points().unwrap_or_else(|| plain.points());
    let lines: Vec<&[[f64; 3]]> = net.rows().collect();
    let count = lines.len();
    let m = count / 2;
    if count.is_multiple_of(2) || m < p {
        return false;
    }
    let (from, to) = (knots.domain().min(), knots.domain().max());
    // The knots from the start on, and those from the middle on: both begin at full multiplicity.
    // `b` is half the domain past `a` where `2 a + to` is `2 b + from`.
    let alike = (1..=m + p).all(|i| {
        matches!((all.get(i), all.get(i + m)), (Some(&a), Some(&b))
            if two_sum(2.0 * a, to) == two_sum(2.0 * b, from))
    });
    if !alike {
        return false;
    }
    let weights: Option<Vec<&[f64]>> = plain.weights().map(|w| w.rows().collect());
    let sum = |a: f64, b: f64| Expansion::of(a).add(&Expansion::of(b));
    // twice the line's place across the normal, times the weight it was read at, and that weight
    let mut line: Option<([Expansion; 2], Expansion)> = None;
    (0..=m).all(|i| {
        let (Some(a), Some(b)) = (lines.get(i), lines.get(i + m)) else {
            return false;
        };
        a.iter().zip(*b).enumerate().all(|(j, (a, b))| {
            let w = match &weights {
                None => 1.0,
                Some(rows) => {
                    let at = |i: usize| rows.get(i).and_then(|r| r.get(j)).copied();
                    match (at(i), at(i + m)) {
                        (Some(a), Some(b)) if a == b => a,
                        _ => return false,
                    }
                }
            };
            let ([a, ax, ay], [b, bx, by]) = (split(*a), split(*b));
            let (on, w) = ([sum(ax, bx), sum(ay, by)], Expansion::of(w));
            let (first, at) = line.get_or_insert_with(|| (on.clone(), w.clone()));
            let one = |(x, y): (&Expansion, &Expansion)| x.mul(at).sub(&y.mul(&w)).sign() == 0;
            a == b && on.iter().zip(first.iter()).all(one)
        })
    })
}

/// How nearly alike two unit directions are read as parallel (the pin's `span_normal`).
const PARALLEL: f64 = 1e-9;
/// The even steps of a span its stations are read at for going back ([`Railed::folds`]).
const TIPPED: u32 = 32;
/// The even parts of each span of a station's curve they are compared at.
const TIPPED_AT: u32 = 8;

/// A station's construction before its map: its row of the plain loft, the plane's normal,
/// and per rail the guided `u`, the crossing's parameter and the point to land on.
struct Placing {
    row: NurbsCurve<3>,
    v: f64,
    normal: Vec3,
    us: Vec<f64>,
    ts: Vec<f64>,
    targets: Vec<Point3>,
}

impl Placing {
    /// Where each of the two `rails` meets the station.
    fn met(&self, [a, b]: [usize; 2]) -> Option<[f64; 2]> {
        Some([*self.ts.get(a)?, *self.ts.get(b)?])
    }

    /// Each rail guiding the point of the row nearest to where it comes.
    fn at_feet(self, budget: &mut Budget, stop: &Stop) -> Result<Self, LoftError> {
        let row = Curve::Nurbs(Arc::new(self.row.clone()));
        let us = (self.targets.iter())
            .map(|&q| Ok(nearest(&row, q, budget, stop)?.at))
            .collect::<Result<_, LoftError>>()?;
        Ok(Self { us, ..self })
    }
}

impl<'a> Railed<'a> {
    #[allow(clippy::too_many_arguments)] // the plan, the rails', what is asked and the run's
    fn new(
        plan: &Plan,
        rails: &'a [NurbsCurve<3>],
        crossed: Vec<Rail>,
        fit: RailFit,
        reach: Reach,
        plainly: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        // Sections in runs are met on their runs' curves, whose parameter is not their pieces'.
        // (and one laid in has no pieces)
        let runs: Vec<Option<Curve>> = plan
            .placed
            .iter()
            .enumerate()
            .map(|(k, p)| {
                let own = (plan.runs || p.pieces.is_empty()).then(|| plan.curves.curve(k));
                own.flatten().map(|c| Curve::Nurbs(Arc::new(c)))
            })
            .collect();
        let planes: Vec<Option<Vec3>> = plan.placed.iter().map(|p| Some(p.n)).collect();
        let plain = &plan.plain.surface;
        // (guides that only ask are made besides the loft's own: every walk they repeat is paid for)
        let probed = |n: usize, budget: &mut Budget, stop: &Stop| {
            if plainly {
                pay(n, budget, stop)
            } else {
                Ok(())
            }
        };
        let net = plan.curves.points().len();
        let mut normals = section_normals(&planes, |k| {
            probed(net, budget, stop)?;
            direction_at(plain, &plan.v, k)
        })?;
        let mut anchors = Vec::with_capacity(rails.len());
        let mut held = Vec::new();
        for (rail, at) in plan.crossings.iter().enumerate() {
            let mut per = Vec::with_capacity(plan.placed.len());
            for (section, (p, &Crossing { t, hit })) in plan.placed.iter().zip(at).enumerate() {
                let (u, on, d) = match runs.get(section) {
                    Some(Some(c)) => {
                        let foot = nearest(c, hit, budget, stop)?;
                        (foot.at, foot.point, foot.distance)
                    }
                    _ => on_section_by(p, hit, |n| probed(n, budget, stop))?,
                };
                held.extend(reach.meet(rail, section, d)?);
                per.push(Anchor {
                    t,
                    u,
                    on,
                    nudge: on - hit,
                });
            }
            // On to the apex (a loft to a point): the rail ends there, guiding the point it
            // guided at the section before, and the loft's direction runs on. An end off the
            // apex is met as a section is: within the resolution it meets it, within the
            // tolerance it is held through it (the apex counted as the wire after the last
            // section), past both refused by name.
            if let (Some(apex), Some(last), Some(c)) =
                (plan.apex, per.last().copied(), rails.get(rail))
            {
                let t = c.domain().max();
                let end = point_at(c, t)?;
                let d = end.distance(apex);
                let sections = plan.placed.len();
                held.extend(
                    reach
                        .meet(rail, sections, d)
                        .map_err(|_| LoftError::Refused(LoftRefusal::OffApex { rail }))?,
                );
                per.push(Anchor {
                    t,
                    u: last.u,
                    on: apex,
                    nudge: apex - end,
                });
            }
            anchors.push(per);
        }
        if let Some(&last) = normals.last()
            && plan.apex.is_some()
        {
            normals.push(last);
        }
        let mut drawn = vec![true; plan.placed.len()];
        drawn.extend(plan.apex.map(|_| true));
        let corners = match (rails, anchors.as_slice()) {
            ([rail], [met]) if plan.ends.iter().all(LoftEnd::is_free) => {
                let met: Vec<f64> = met.iter().map(|a: &Anchor| a.t).collect();
                rail_corners(rail, plan.rows.as_ref(), &met, reach.within, budget, stop)?
            }
            _ => Vec::new(),
        };
        let lay = |curves: &CompatibleCurves<3>, rolled: &Rolled, budget: &mut Budget| {
            plan.unrolled(curves, rolled, budget, stop)
        };
        Self::of(
            Parts {
                // Outlines already pair the points on the two circles.
                // With the mitre in place their straight spans follow the chords.
                winding: None,
                drawn,
                corners,
                turned: plan.turned.clone(),
                legs: plan.rows.as_ref().map_or(Vec::new(), |r| r.legs().to_vec()),
                rails,
                crossed,
                plain: plan.plain.surface.clone(),
                v: plan.v.clone(),
                normals,
                anchors,
                fit,
                pieces: plan.walls(),
                closed: true,
                sections: plan.placed.len(),
                res: reach.res,
                within: reach.within,
                held,
                free: plan.ends.iter().all(LoftEnd::is_free),
                rules: plan.rules,
                plainly,
            },
            &plan.curves,
            &lay,
            budget,
            stop,
        )
    }

    /// The guides of `parts`, the loft's size read off `curves`' control points; two rails
    /// meeting a section within the resolution are refused.
    pub(super) fn of(
        parts: Parts<'a>,
        curves: &CompatibleCurves<3>,
        lay: &Lay<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        let Parts {
            winding,
            rails,
            crossed,
            plain,
            v,
            normals,
            anchors,
            fit,
            pieces,
            closed,
            sections,
            res,
            within,
            held,
            drawn,
            corners,
            turned,
            legs,
            free,
            rules,
            plainly,
        } = parts;
        for (r, a) in anchors.iter().enumerate() {
            for b in anchors.iter().skip(r + 1) {
                if plainly {
                    pay(sections, budget, stop)?;
                }
                for (section, (p, q)) in a.iter().zip(b).take(sections).enumerate() {
                    if p.on.distance(q.on) <= res {
                        return Err(LoftError::Refused(LoftRefusal::RailsMeet { section }));
                    }
                }
            }
        }
        // (what sizes and turns a station, which the plain loft's rows are not)
        let (size, planes) = if plainly {
            (0.0, Vec::new())
        } else {
            sized_by(rails, curves)
        };
        let centred = guided_at_the_middles(&plain, &v, &anchors, sections, size)?;
        let (mut plain, mut v, mut laid) = (plain, v, None);
        let rolled = match anchors.as_slice() {
            [met] => {
                let at: Vec<(usize, Corner)> = corners.iter().map(|&(k, c, _)| (k, c)).collect();
                let apex = v.len() > sections;
                pay(curves.points().len(), budget, stop)?;
                Rolled::of(curves, &normals, &drawn, &at, &legs, apex)?
                    // (a flat side the rail runs in stays flat: only turned in its own plane)
                    .filter(|r| {
                        planes.iter().all(|p| {
                            r.axes()
                                .all(|axis| axis.cross(p.normal).length() <= side_planes::ANGLE)
                        })
                    })
                    .map(|r| (r, met))
            }
            _ => None,
        };
        let rolled = if let Some((rolled, met)) = rolled {
            // (the laying out, and the plain loft made there)
            pay(curves.points().len().saturating_mul(2), budget, stop)?;
            let flat = rolled.unrolled(curves)?;
            let shares = laid_shares(&rolled, met, &corners);
            let (at, skin, owed) = lay(&flat, &rolled, budget)?;
            let equal = if free {
                HeldSections::within(&flat, &at, &shares, &legs, LAID, budget, stop)?
            } else {
                None
            };
            plain = if let Some(equal) = equal {
                equal.plain(&flat, &at, budget, stop)?.surface
            } else if shares.is_empty() {
                laid = owed;
                skin.surface
            } else {
                turned_skin(&flat, &at, &shares, budget, stop)?.surface
            };
            v = at;
            Some(rolled)
        } else {
            None
        };
        let mut spans = Vec::with_capacity(crossed.len());
        for rail in &crossed {
            spans.push(match rail.spans_by(&mut |n| pay(n, budget, stop)) {
                Ok(spans) => Ok(spans),
                Err(Unread::Fault(fault)) => Err(fault),
                Err(Unread::Halted(halt)) => return Err(halt),
            });
        }
        let mut railed = Self {
            winding,
            rules,
            spans,
            rolled,
            laid,
            rails,
            crossed,
            plain,
            v,
            normals,
            anchors,
            fit,
            pieces,
            closed,
            size,
            planes,
            res,
            within,
            held,
            turned,
            centred,
            sections,
            ways: Vec::new(),
            apart: Vec::new(),
            plainly: Vec::new(),
            round: Vec::new(),
            round_built: OnceLock::new(),
            keeps: Vec::new(),
            axes: Vec::new(),
            axis_built: OnceLock::new(),
            kept_built: OnceLock::new(),
        };
        let spans = railed.v.len().saturating_sub(1);
        if plainly {
            railed.ways = (0..spans).map(|span| railed.shorter(span)).collect();
            railed.plainly = (0..spans)
                .map(|span| railed.runs_along(span, &[], budget, stop))
                .collect::<Result<_, _>>()?;
            railed.apart = vec![None; spans];
            railed.round = vec![false; spans];
            railed.axes = vec![Axis::Own; spans];
            railed.keeps = vec![None; spans];
            return Ok(railed);
        }
        if railed.closed {
            railed.ways = (0..spans)
                .map(|span| railed.ways(span))
                .collect::<Result<_, _>>()?;
        }
        let mut runs = None;
        let mut met = Vec::new();
        for span in 0..spans {
            let settled = railed.settled(span, curves, &mut runs, budget, stop)?;
            railed.round.push(settled.round);
            railed.apart.push(settled.apart);
            railed.plainly.push(settled.plainly);
            met.push(settled.met);
        }
        // (the trial stations read the keeps, which read the axes already known)
        railed.axes = (0..spans)
            .map(|span| railed.common(span).map_or(Axis::Own, Axis::Common))
            .collect();
        railed.keeps = railed.kept_spans(budget, stop)?;
        railed.axes = (0..spans).map(|span| railed.axis(span)).collect();
        let upright = |a: &Axis| matches!(a, Axis::Sampled { normal: Some(_) });
        if railed.axes.iter().any(upright) {
            // (a kept span is read by the direction its stations turn about)
            railed.keeps = railed.kept_spans(budget, stop)?;
        }
        for (span, met) in met.iter().enumerate() {
            if let Some(why) = railed.sized_at(span, met, budget, stop)?
                && let Some(apart) = railed.apart.get_mut(span)
            {
                *apart = Some(why);
            }
        }
        let even: Vec<f64> = (0..=EIGHTHS)
            .map(|i| f64::from(i) / f64::from(EIGHTHS))
            .collect();
        for span in 0..spans {
            railed.meets_middle(span, &even, budget, stop)?;
        }
        Ok(railed)
    }

    /// How far each rail's `u` goes round the closed loop across `span`, signed, chosen for all
    /// the rails together ([`turns`], PF5446): where the rails come round the far section in the
    /// order they leave the near one, every rail takes the one whole turn that keeps that order
    /// throughout and moves the rails least (each the shorter way where those keep the order);
    /// where they come round in another order, each goes the shorter way (the pin's
    /// `interpolate_g`), and where they meet on the skin they must ask for one point
    /// ([`Railed::meetings`]). Two turns moving the rails equally (within where the rails meet
    /// the sections), or a rail in another order half a loop on, are refused by name: nothing
    /// in the rails' ends says which way the sections turn. The choice does not depend on the
    /// order the rails are given in, nor on the sections' seams.
    fn ways(&self, span: usize) -> Result<Vec<f64>, LoftError> {
        let bad = LoftError::Refused(LoftRefusal::Guide { wire: span });
        let n = self.pieces as f64;
        let mut ends = Vec::with_capacity(self.anchors.len());
        let mut slack = Vec::with_capacity(self.anchors.len());
        for a in &self.anchors {
            let (Some(a0), Some(a1)) = (a.get(span), a.get(span + 1)) else {
                return Err(bad);
            };
            ends.push((a0.u, a1.u));
            slack.push(self.u_slack(span, a0.u)? + self.u_slack(span + 1, a1.u)?);
        }
        match turns(&ends, &slack, n) {
            Turns::One(d) | Turns::Crossed(d) => Ok(d),
            Turns::Tie(..) | Turns::Half(_) => {
                Err(LoftError::Refused(LoftRefusal::TurnUndecided { span }))
            }
        }
    }

    /// Each rail's shorter way round `span`.
    fn shorter(&self, span: usize) -> Vec<f64> {
        let way = |a: &Vec<Anchor>| {
            let (a, b) = (a.get(span)?, a.get(span + 1)?);
            Some(around(a.u, b.u, self.pieces as f64))
        };
        self.anchors.iter().filter_map(way).collect()
    }

    /// How far the `u` of a rail meeting section `k` at `u` may be off: the resolution over
    /// the section's speed there (the faster side at a corner), none where it has no speed,
    /// nor at a wire past the sections met (the apex: the `u` is carried on, not met, and the
    /// collapsed row's rounding speed would read as a slack of many loops).
    fn u_slack(&self, k: usize, u: f64) -> Result<f64, LoftError> {
        if k >= self.sections {
            return Ok(0.0);
        }
        let Some(&v) = self.v.get(k) else {
            return Err(LoftError::Refused(LoftRefusal::Guide { wire: k }));
        };
        let row = self.row(v)?;
        let speed = |side: Approach| -> Result<f64, LoftError> {
            let [_, d] = row.derivs::<2>(u.clamp(row.domain().min(), row.domain().max()), side)?;
            Ok(Vec3::new(d[0], d[1], d[2]).length())
        };
        let fastest = speed(Approach::Above)?.max(speed(Approach::Below)?);
        Ok(if fastest > 0.0 && fastest.is_finite() {
            self.res / fastest
        } else {
            0.0
        })
    }

    /// Settles which way round `span` its rails are guided, and whether it can have a station: what
    /// [`Railed::way_round`] says, and what becomes of two rails that pass.
    ///
    /// Whichever way they go, rails whose guided points meet pass each other there. Where every rail
    /// runs along the plain loft they ask nothing of it, and its stations are its own rows
    /// ([`Railed::runs_along`]). Else the two must ask for one point ([`Railed::meet_apart`]), as the
    /// pin's `scale_rails_pass` asks of two rails, each the shorter way by its count of pieces; and
    /// the stations beside that point must be sized by more than the rails' drawing apart
    /// ([`Railed::sized_at`]).
    fn settled(
        &mut self,
        span: usize,
        curves: &CompatibleCurves<3>,
        runs: &mut Option<Vec<Option<Pieces>>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Settled, LoftError> {
        if self.crossed.len() < 2 {
            return Ok(Settled::default());
        }
        let refused = |why| Settled {
            apart: Some(why),
            ..Settled::default()
        };
        let round = match self.way_round(span, curves, runs, budget, stop) {
            Ok(round) => round,
            Err(LoftError::Refused(why)) => return Ok(refused(why)),
            Err(e) => return Err(e),
        };
        let crossings = self.meetings(span, budget, stop)?;
        if !crossings.is_empty() && self.runs_along(span, &crossings, budget, stop)? {
            return Ok(Settled {
                plainly: true,
                ..Settled::default()
            });
        }
        match self.meet_apart(span, &crossings, budget, stop) {
            Ok(met) => Ok(Settled {
                round,
                met,
                ..Settled::default()
            }),
            Err(LoftError::Refused(why)) => Ok(refused(why)),
            Err(e) => Err(e),
        }
    }

    /// Whether every rail lies on the plain loft within [`ALMOST`] all of [`Railed::within`] at the ends of [`FOLLOWED`] parts of
    /// `span` and at its `crossings`: the loft without rails follows them already.
    ///
    /// How far round its outline a rail runs by a given height is then the rail's own affair, and no
    /// guide of the sections: a station moved so that a point guided at another pace came onto the
    /// rail would leave the walls the rail lies on, and by any amount beside a crossing, where two
    /// such points are close together. Read at places, but nothing rests on them: the stations are
    /// the plain loft's rows, and the loop proves every rail on the skin through them or refuses. The
    /// rest is what that proof needs: a rail a whole tolerance off is never proved within it.
    // perf: a row of the plain loft for each place, and of each rail its crossing and the nearest
    // point of the row, for a span whose rails pass each other alone.
    fn runs_along(
        &self,
        span: usize,
        crossings: &[Crossed],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LoftError> {
        // (at its ends the rails meet the sections, or the apex, a row that is one point)
        let even = (1..FOLLOWED).map(|i| f64::from(i) / f64::from(FOLLOWED));
        for f in even.chain(crossings.iter().map(|c| c.at)) {
            pay(self.net(), budget, stop)?;
            let p = match self.placing_by(span, f, &mut |n| pay(n, budget, stop)) {
                Ok(p) => p,
                Err(LoftError::Refused(_)) => return Ok(false),
                Err(e) => return Err(e),
            };
            let row = Curve::Nurbs(Arc::new(p.row));
            for &q in &p.targets {
                let off = nearest(&row, q, budget, stop)?.distance;
                if off.is_nan() || off > ALMOST * self.within {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The refusal of `span` where two rails cross at one point and the stations beside it are sized
    /// or turned by nothing but how the two draw apart ([`LoftRefusal::CrossingUnsized`]).
    ///
    /// Two points of a station that come together say where it is, and less and less of how large it
    /// is and which way it is turned: that is then the ratio of two small distances, the rails' and
    /// the guided points', and where the two do not run at one pace it is any size. Two ways the
    /// station is known all the same: it only moves with the rails (they run along walls that do), or
    /// it is sized about its own middle (they run along walls that swell or narrow evenly). Asked of
    /// the stations as they are built, from the crossing out to where the guided points stand an
    /// [`APART`]th of the loft's size apart, or to the section. They are held to [`Railed::within`],
    /// which counts for more in the station's size and place the closer the two guided points are.
    ///
    /// It is read at places ([`BESIDE`] and wider), and between two of them both rails have to run
    /// straight within that tolerance, as the stations between meet them, by their control points
    /// ([`Railed::steady`]): so no rail turns aside and back between two readings unseen. Not asked along three rails or more: the
    /// others size those stations.
    // perf: some eight stations for each crossing of a span whose rails cross at one point, and as many
    // more as cut the rails beside it in pieces that are straight within the tolerance.
    fn sized_at(
        &self,
        span: usize,
        met: &[CrossedAt],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<LoftRefusal>, LoftError> {
        if self.crossed.len() > 2 {
            return Ok(None);
        }
        let each = &mut |n| pay(n, budget, stop);
        for &CrossedAt { rails, read } in met {
            for side in [-1.0, 1.0] {
                if !self.sized_beside(span, (read, side), rails, each)? {
                    let at = read.f;
                    return Ok(Some(LoftRefusal::CrossingUnsized { span, at, rails }));
                }
            }
        }
        Ok(None)
    }

    /// [`Railed::sized_at`] on one side of the crossing read at `near`: before it (-1) or past it (1).
    fn sized_beside(
        &self,
        span: usize,
        (mut near, side): (Read, f64),
        rails: [usize; 2],
        each: &mut Each<'_, LoftError>,
    ) -> Result<bool, LoftError> {
        let at = near.f;
        let met = |k: usize| -> Option<[f64; 2]> {
            let t = |r: usize| Some(self.anchors.get(r)?.get(k)?.t);
            Some([t(rails[0])?, t(rails[1])?])
        };
        let (room, section) = if side < 0.0 {
            (at, span)
        } else {
            (1.0 - at, span + 1)
        };
        let Some(end) = met(section) else {
            return Ok(false);
        };
        let mut by = BESIDE;
        loop {
            // (the station at the section is the section)
            let last = by >= room;
            let (far, apart) = if last {
                let f = if side < 0.0 { 0.0 } else { 1.0 };
                (Read { f, ts: end }, f64::INFINITY)
            } else {
                match self.sized(span, at + side * by, rails, each)? {
                    Some(read) => read,
                    None => return Ok(false),
                }
            };
            if !self.steady(span, rails, [near, far], HALVES, each)? {
                return Ok(false);
            }
            if last || (by >= WIDE && apart * APART >= self.size) {
                return Ok(true);
            }
            near = far;
            by *= if by < WIDE { 4.0 } else { 2.0 };
        }
    }

    /// The station `f` of the way across `span`, where it is known beside a crossing of `rails`
    /// ([`Railed::known_beside`]), and how far apart its two guided points are.
    fn sized(
        &self,
        span: usize,
        f: f64,
        rails: [usize; 2],
        each: &mut Each<'_, LoftError>,
    ) -> Result<Option<(Read, f64)>, LoftError> {
        each(self.net().saturating_mul(4))?;
        let Some(p) = refused_none(self.placing_by(span, f, each))? else {
            return Ok(None);
        };
        let Some((station, _)) = refused_none(self.built_on(&p, span, f))? else {
            return Ok(None);
        };
        let apart = self.known_beside(&p, &station, rails, span)?;
        Ok(apart
            .zip(p.met(rails))
            .map(|(apart, ts)| (Read { f, ts }, apart)))
    }

    /// Whether both of `rails` run straight between two readings ([`Railed::strays`]) within
    /// [`Railed::within`] together, or do between each two of as many more as `halves` halvings make,
    /// each of those a station that is known.
    fn steady(
        &self,
        span: usize,
        rails: [usize; 2],
        [a, b]: [Read; 2],
        halves: u32,
        each: &mut Each<'_, LoftError>,
    ) -> Result<bool, LoftError> {
        let [near, far] = if a.f <= b.f { [a, b] } else { [b, a] };
        let mut off = 0.0;
        for (r, (&t0, &t1)) in rails.into_iter().zip(near.ts.iter().zip(&far.ts)) {
            off += self.strays(span, r, [(near.f, t0), (far.f, t1)], each)?;
            if off > self.within {
                break;
            }
        }
        if off <= self.within {
            return Ok(true);
        }
        // (NaN too)
        let Some(halves) = halves.checked_sub(1) else {
            return Ok(false);
        };
        let Some((mid, _)) = self.sized(span, 0.5 * (a.f + b.f), rails, each)? else {
            return Ok(false);
        };
        Ok(self.steady(span, rails, [a, mid], halves, each)?
            && self.steady(span, rails, [mid, b], halves, each)?)
    }

    /// The most that rail `r`, where a station between two readings `(f, t)` of it meets it, stands off
    /// where the same station meets the chord between the two; infinite where that is not shown.
    ///
    /// Measured in the station's plane, as the station is sized there. The nearest place of the chord
    /// says less: a rail that leans far over runs on along its chord by much more than it leaves it
    /// by. For a place `q` of the rail, `w` from the chord's start, and a plane through it of normal
    /// `n`, the plane meets the chord's line, of direction `c`, at `q - (w - c (w . n) / (c . n))`.
    /// The normal goes evenly from one reading's to the other's, so while `c . n` keeps its sign that
    /// share of `c` lies between its two values at the readings, and the length is most at one of
    /// them; there it is most at a control point of the piece of rail the place lies on. That piece is
    /// where the stations between meet the rail ([`Railed::stretch`]).
    fn strays(
        &self,
        span: usize,
        r: usize,
        reads: [(f64, f64); 2],
        each: &mut Each<'_, LoftError>,
    ) -> Result<f64, LoftError> {
        let Some(rail) = self.rails.get(r) else {
            return Ok(f64::INFINITY);
        };
        let [(f0, t0), (f1, t1)] = reads;
        // (a patch has its degrees' points for each knot span, at most as many as the net has points)
        let degree = |axis| self.plain.degree(axis) + 1;
        let patch = degree(ParamAxis::U) * degree(ParamAxis::V);
        each(self.net().saturating_mul(patch))?;
        let from = point_at(rail, t0)?;
        let chord = point_at(rail, t1)? - from;
        let Some(sweeps) = self.sweeps(span, r, [f0, f1], from) else {
            return Ok(f64::INFINITY);
        };
        if !sweeps.iter().all(|s| chord.dot(s.normal) > 0.0) {
            return Ok(f64::INFINITY);
        }
        let Some(range) = self.stretch(span, r, [t0, t1], (from, &sweeps), each)? else {
            return Ok(f64::INFINITY);
        };
        each(rail.knot_vector().point_count().saturating_mul(2))?;
        let mut most = 0.0_f64;
        for p in points_of(&rail.trimmed(range)?) {
            let w = p - from;
            for &Sweep { normal, .. } in &sweeps {
                let off = (w - chord * (w.dot(normal) / chord.dot(normal))).length();
                most = if off.is_nan() {
                    f64::INFINITY
                } else {
                    most.max(off)
                };
            }
        }
        Ok(most)
    }

    /// The normals of the stations at the shares `fs` of `span`, and how low and how high along each
    /// the points lie that carry the planes of all the stations between as rail `r` is met with them:
    /// the points it guides, on the plain loft, held by the control points of the patch they lie on.
    /// Heights from `from`. `None` where that is not told.
    fn sweeps(&self, span: usize, r: usize, fs: [f64; 2], from: Point3) -> Option<[Sweep; 2]> {
        // (one rail alone rolls its sections, and one does not cross)
        if self.rolled.is_some() {
            return None;
        }
        let (n0, n1) = (*self.normals.get(span)?, *self.normals.get(span + 1)?);
        let (v0, v1) = (*self.v.get(span)?, *self.v.get(span + 1)?);
        let anchors = self.anchors.get(r)?;
        let (a0, a1) = (anchors.get(span)?, anchors.get(span + 1)?);
        let way = if self.closed {
            *self.ways.get(span)?.get(r)?
        } else {
            a1.u - a0.u
        };
        let us = fs.map(|f| a0.u + f * way);
        let vs = fs.map(|f| v0 + f * (v1 - v0));
        let domain = self.plain.domain();
        // (a rail that keeps its place has a patch of no width: the rounding of a `u` gives it one)
        let (mut lo, mut hi) = (us[0].min(us[1]) - SAME, us[0].max(us[1]) + SAME);
        let around = self.pieces as f64;
        let mut parts = Vec::with_capacity(2);
        if !self.closed {
            parts.push((lo.max(domain.x_min()), hi.min(domain.x_max())));
        } else if hi - lo >= around {
            parts.push((domain.x_min(), domain.x_max()));
        } else {
            let whole = (lo / around).floor() * around;
            (lo, hi) = (lo - whole, hi - whole);
            parts.push((lo, hi.min(around)));
            if hi > around {
                parts.push((0.0, hi - around));
            }
        }
        let mut sweeps = [Sweep {
            normal: Vec3::ZERO,
            low: f64::INFINITY,
            high: f64::NEG_INFINITY,
        }; 2];
        for (s, f) in sweeps.iter_mut().zip(fs) {
            s.normal = (n0 + (n1 - n0) * f).normalized()?.as_vec();
        }
        for (lo, hi) in parts {
            let uv = Extent2d::from_bounds(
                lo,
                vs[0].max(domain.y_min()),
                hi,
                vs[1].min(domain.y_max()),
            )?;
            for patch in patches_within(&self.plain, &uv)? {
                for ([x, y, z, w], _) in patch.net {
                    if w.is_nan() || w <= 0.0 {
                        return None;
                    }
                    let p = Point3::new(x / w, y / w, z / w) - from;
                    for s in &mut sweeps {
                        let h = p.dot(s.normal);
                        if h.is_nan() {
                            return None;
                        }
                        (s.low, s.high) = (s.low.min(h), s.high.max(h));
                    }
                }
            }
        }
        Some(sweeps)
    }

    /// The piece of rail `r` on which every station between two readings of it at `ts` meets it:
    /// begun behind all their planes and ended before them ([`Sweep`]). `None` where none is found.
    ///
    /// Each of those stations crosses the piece then. It is met where that is, wherever else it
    /// crosses the rail: at its one crossing, or the one between the sections (`crossing_between`),
    /// and the piece does not reach past those. From the readings outward, by steps that double, to
    /// the sections. There the resolution is allowed: the section's own station has the rail's end on
    /// its plane, and none is asked for so near it.
    fn stretch(
        &self,
        span: usize,
        r: usize,
        ts: [f64; 2],
        (from, sweeps): (Point3, &[Sweep; 2]),
        each: &mut Each<'_, LoftError>,
    ) -> Result<Option<Extent1d>, LoftError> {
        let ends = |a: &Vec<Anchor>| Some([a.get(span)?.t, a.get(span + 1)?.t]);
        let (Some(rail), Some(ends)) = (self.rails.get(r), self.anchors.get(r).and_then(ends))
        else {
            return Ok(None);
        };
        let step = ts[1] - ts[0];
        let ahead = |from: f64, to: f64| (to - from) * step >= 0.0;
        if step == 0.0 || !ahead(ends[0], ts[0]) || !ahead(ts[1], ends[1]) {
            return Ok(None);
        }
        // `side` -1 for the start of the piece, 1 for its end
        let mut reach = |t: f64, end: f64, side: f64| -> Result<Option<f64>, LoftError> {
            let mut by = side * step / 64.0;
            let mut x = t;
            loop {
                each(rail.degree() + 1)?;
                let p = point_at(rail, x)? - from;
                let slack = if x == end { self.res } else { 0.0 };
                let clear = |s: &Sweep| {
                    let h = p.dot(s.normal);
                    if side < 0.0 {
                        h <= s.low + slack
                    } else {
                        h >= s.high - slack
                    }
                };
                if sweeps.iter().all(clear) {
                    return Ok(Some(x));
                }
                let next = t + by;
                let past = (end - next) * step * side <= 0.0;
                let next = if past { end } else { next };
                if x == end || next == x {
                    return Ok(None);
                }
                x = next;
                by *= 2.0;
            }
        };
        let (Some(a), Some(b)) = (reach(ts[0], ends[0], -1.0)?, reach(ts[1], ends[1], 1.0)?) else {
            return Ok(None);
        };
        Ok(Extent1d::new(a.min(b), a.max(b)))
    }

    /// Whether `station`, made from the row `p` of the plain loft beside where `rails` cross, is that
    /// row moved alike, or has its middle where the row has ([`Railed::sized_at`]): then how far apart
    /// the row's two guided points are.
    fn known_beside(
        &self,
        p: &Placing,
        station: &NurbsCurve<3>,
        rails: [usize; 2],
        span: usize,
    ) -> Result<Option<f64>, LoftError> {
        let on = |r: usize| {
            let u = p.us.get(r).copied();
            u.map(|u| point_at(&p.row, u)).transpose()
        };
        let (Some(a), Some(b)) = (on(rails[0])?, on(rails[1])?) else {
            return Ok(None);
        };
        let apart = a.distance(b);
        let slack = self.within * (self.size / apart).max(1.0);
        let mut first = None;
        let moved = (points_of(&p.row).iter().zip(&points_of(station))).all(|(&a, &b)| {
            let by = b - a;
            (by - *first.get_or_insert(by)).length() <= slack
        });
        let known = moved || centroid(&p.row, span)?.distance(centroid(station, span)?) <= slack;
        Ok(known.then_some(apart))
    }

    /// Whether the stations of `span` are the plain loft's rows.
    fn is_plain(&self, span: usize) -> bool {
        self.plainly.get(span) == Some(&true)
    }

    /// Asks the rails themselves which way round `span` they go, where [`Railed::ways`] sends one of
    /// them half round the sections or more; whether that way is owed (`Owed::RailWayRound`).
    ///
    /// The rails' ends say where on the outline each arrives, not which way it went. [`turns`] keeps
    /// the rails from passing each other, and two rails always can be kept so: where one runs past
    /// the other on the short way, it is sent round the far side. That is right where it does run
    /// so (a helix three quarters round a tube) and a wrong body where it doesn't: the sections
    /// shrink and turn to follow a rail that never went that way. A straight rail turns by less
    /// than half about any line, so one sent half round or more is sent wrong; how far two rails
    /// slide along each other doesn't tell, as both may move, nor does a rail's `u`, as the far
    /// outline may begin elsewhere than the near one. So the guided points' turns are read about
    /// the line between the sections' middles ([`About`]), and each rail's own beside them
    /// ([`Railed::wound`]); where that says nothing, which way's guided points lie nearer the rail
    /// ([`Railed::nearer`]). Every rail is asked against the others, so with three or more one
    /// pair may pass and another not.
    ///
    /// The short way may be the wrong one too: a helix of 225 degrees past a straight rail at 100 keeps
    /// its side of it when it is sent 135 back. With [`LoftRules::own_walls`] every rail is asked, also
    /// where none is sent half round ([`Railed::astray`]).
    fn way_round(
        &mut self,
        span: usize,
        curves: &CompatibleCurves<3>,
        runs: &mut Option<Vec<Option<Pieces>>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LoftError> {
        // (to an apex a rail's `u` is carried on: no way round)
        let Some(ways) = self.ways.get(span).filter(|_| span + 1 < self.sections) else {
            return Ok(false);
        };
        // (a rail that ends where it began may have gone a whole round)
        let every = self.rules.own_walls;
        if !every && ways.iter().all(|d| d.abs() <= SAME) {
            return Ok(false);
        }
        let ways = ways.clone();
        let mut met = |k: usize| -> Result<_, LoftError> {
            pay(curves.knot_vector().point_count(), budget, stop)?;
            let bad = LoftError::Refused(LoftRefusal::Guide { wire: k });
            curves.curve(k).ok_or(bad)
        };
        let sections = [met(span)?, met(span + 1)?];
        let about = self.about(span, &sections, budget, stop)?;
        // how much of a round each rail's guided point goes: about the line, or else along the
        // outlines, by pieces or by length, whichever is more
        let mut rounds = Vec::with_capacity(ways.len());
        // (half a round but for where a rail meets the sections is half: neither way is shorter)
        let mut half = Vec::with_capacity(ways.len());
        if let Some(about) = &about {
            for (&d, a) in ways.iter().zip(&self.anchors) {
                let from = a.get(span).map_or(0.0, |a| a.u);
                let round = about.guided(from, d, budget, stop)?;
                let slack: f64 = (a.iter().skip(span).take(2))
                    .map(|a| self.res / (TAU * about.sight.off(a.on)))
                    .sum();
                half.push(round.abs() + slack >= 0.5 - SAME);
                rounds.push(round);
            }
        } else {
            let [low, high] = &sections;
            let outlines = [
                Outline::of(low, budget, stop)?,
                Outline::of(high, budget, stop)?,
            ];
            for (&d, a) in ways.iter().zip(&self.anchors) {
                let from = a.get(span).map_or(0.0, |a| a.u);
                let long = 0.5 * outlines.iter().map(|r| r.travel(from, d)).sum::<f64>();
                let by = d / self.pieces as f64;
                let round = if long.abs() > by.abs() { long } else { by };
                half.push(half_round(round));
                rounds.push(round);
            }
        }
        if !half.contains(&true) {
            let Some(about) = about.filter(|_| every) else {
                return Ok(false);
            };
            let ways = self.astray(span, &ways, &rounds, &about, runs, budget, stop)?;
            let asked = ways.is_some();
            if let (Some(ways), Some(at)) = (ways, self.ways.get_mut(span)) {
                *at = ways;
            }
            return Ok(asked);
        }
        let told = match &about {
            Some(about) => self.wound(span, &ways, &rounds, about, runs, budget, stop)?,
            None => None,
        };
        let (ways, owed) = match told {
            Some((ways, owed)) => (ways, owed),
            None => (
                self.nearer(span, ways, (&rounds, &half), budget, stop)?,
                true,
            ),
        };
        if let Some(at) = self.ways.get_mut(span) {
            *at = ways;
        }
        Ok(owed)
    }

    /// The two sections of `span` seen along the line between their middles; `None` where one
    /// doesn't lie round it once, the same way as the other.
    fn about(
        &self,
        span: usize,
        sections: &[NurbsCurve<3>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<About>, LoftError> {
        let (Some(&n0), Some(&n1)) = (self.normals.get(span), self.normals.get(span + 1)) else {
            return Ok(None);
        };
        let mut middle = |section| centroid_by(section, span, || pay(GAUSS_8.len(), budget, stop));
        let [low, high] = sections;
        let (from, to) = (middle(low)?, middle(high)?);
        let Some(sight) = Sight::between(from, to, n0 + n1, self.res) else {
            return Ok(None);
        };
        let n = self.pieces as f64;
        let mut round = |section| -> Result<Option<(Pieces, f64)>, LoftError> {
            let Some(pieces) = Pieces::of(section, budget, stop)? else {
                return Ok(None);
            };
            let turned = pieces.turn(&sight, [0.0, n], budget, stop)?;
            let whole = turned.map(|t| (t / TAU).round()).filter(|t| t.abs() == 1.0);
            Ok(whole.map(|whole| (pieces, whole)))
        };
        let (Some((near, way)), Some((far, other))) = (round(low)?, round(high)?) else {
            return Ok(None);
        };
        if way != other {
            return Ok(None);
        }
        let begins = sight.angle(point_at(low, 0.0)?, point_at(high, 0.0)?);
        Ok(Some(About {
            sight,
            near,
            far,
            way,
            begins,
            n,
        }))
    }

    /// The ways round `span` by which every two rails turn, against each other, as they run; of
    /// these the one that moves the rails least, as in [`turns`]; and whether one then goes half
    /// round or more. The plain loft may turn on its own, so no rail is asked alone.
    ///
    /// Each rail's turn less its guided point's (`rounds`) is a whole number of turns but for how
    /// far the rail misses the outlines; the turns are held by control points and not read at
    /// places ([`Pieces::turn`]). `None` where a rail runs through the line.
    fn wound(
        &self,
        span: usize,
        ways: &[f64],
        rounds: &[f64],
        about: &About,
        runs: &mut Option<Vec<Option<Pieces>>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Vec<f64>, bool)>, LoftError> {
        let Some((mut more, _)) = self.rounds_more(span, rounds, about, runs, budget, stop)? else {
            return Ok(None);
        };
        if more.iter().any(|&by| by != 0.0) {
            let (least, tied) = self.least(ways, &more);
            if tied {
                return Err(LoftError::Refused(LoftRefusal::TurnUndecided { span }));
            }
            for by in &mut more {
                *by += least;
            }
        }
        let n = self.pieces as f64;
        let owed = rounds.iter().zip(&more).any(|(x, by)| half_round(x + by));
        let ways = ways.iter().zip(&more).map(|(d, by)| d + n * by).collect();
        Ok(Some((ways, owed)))
    }

    /// How many whole rounds on, for all rails alike, moves rails that go `more` rounds than `ways`
    /// least (the least sum of squares), and whether one fewer moves them as little.
    fn least(&self, ways: &[f64], more: &[f64]) -> (f64, bool) {
        let n = self.pieces as f64;
        let sum: f64 = ways.iter().zip(more).map(|(d, by)| d / n + by).sum();
        let least = 0.5 - sum / ways.len() as f64;
        if (least - least.round()).abs() <= SAME {
            (least.round(), true)
        } else {
            (least.floor(), false)
        }
    }

    /// The ways round `span`, none of them half a round, asked of the rails: `None` where their own
    /// turns ([`Railed::rounds_more`]) say the same, or nothing.
    ///
    /// Where they say another way, that is not yet the rails' way round the loft: the turns are about
    /// a straight line, and two rails that both bow far out to one side take the sections with them,
    /// off that line. So the way is taken whose guided points stand off the rails most alike, at the
    /// inner of [`FOLLOWED`] parts of the span: a station that only moves has no part in it, and one
    /// that a rail is sent wrong on is drawn together or turned. Samples, so owed whichever it is.
    // perf: the turns of two outlines and of every rail, once for a loft; a row and a point of it for
    // each rail and way at 15 places, only where the turns say another way.
    #[allow(clippy::too_many_arguments)] // the span's, the rails' and the run's
    fn astray(
        &self,
        span: usize,
        ways: &[f64],
        rounds: &[f64],
        about: &About,
        runs: &mut Option<Vec<Option<Pieces>>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<f64>>, LoftError> {
        let Some((more, first)) = self.rounds_more(span, rounds, about, runs, budget, stop)? else {
            return Ok(None);
        };
        let alike = more.iter().all(|&by| by == 0.0);
        if alike && first == Some(0.0) {
            return Ok(None);
        }
        let n = self.pieces as f64;
        let on = |by: f64| -> Vec<f64> {
            (ways.iter().zip(&more).map(|(d, more)| d + n * (more + by))).collect()
        };
        let (least, tied) = self.least(ways, &more);
        // (the rails' own way as it is, too: all of them may go the longer way side by side)
        let lifts = [Some(least), tied.then_some(least - 1.0), first];
        let mut asked = vec![(ways.to_vec(), 0.0)];
        for by in lifts.into_iter().flatten() {
            let on = on(by);
            if asked.iter().all(|(ways, _)| *ways != on) {
                asked.push((on, 0.0));
            }
        }
        if asked.len() < 2 {
            return Ok(None);
        }
        let mut read = 0_u32;
        for i in 1..FOLLOWED {
            pay(self.net(), budget, stop)?;
            let f = f64::from(i) / f64::from(FOLLOWED);
            let p = match self.placing_by(span, f, &mut |n| pay(n, budget, stop)) {
                Ok(p) => p,
                // (as in `nearer`)
                Err(LoftError::Refused(LoftRefusal::RailCrossing {
                    fault: RailFault::Twice,
                    ..
                })) => continue,
                Err(e) => return Err(e),
            };
            read += 1;
            for (ways, sum) in &mut asked {
                pay(ways.len(), budget, stop)?;
                let mut off = Vec::with_capacity(ways.len());
                for ((&d, a), &q) in ways.iter().zip(&self.anchors).zip(&p.targets) {
                    let from = a.get(span).map_or(0.0, |a| a.u);
                    off.push(q - point_at(&p.row, (from + f * d).rem_euclid(n))?);
                }
                let mean = off.iter().fold(Vec3::ZERO, |s, &o| s + o) * (1.0 / off.len() as f64);
                *sum += off.iter().map(|&o| (o - mean).dot(o - mean)).sum::<f64>();
            }
        }
        if read == 0 {
            return Ok(None);
        }
        for (ways, sum) in &mut asked {
            *sum = (*sum / (f64::from(read) * ways.len() as f64)).sqrt();
        }
        asked.sort_by(|(_, a), (_, b)| a.total_cmp(b));
        // (no nearer than two points can be told apart)
        let [(best, off), (_, next), ..] = asked.as_slice() else {
            return Ok(None);
        };
        let apart = next - off;
        if apart.is_nan() || apart <= self.res {
            return Err(LoftError::Refused(LoftRefusal::TurnUndecided { span }));
        }
        Ok(Some(best.clone()))
    }

    /// How many whole rounds each rail goes more than its guided point's `rounds`, against the first
    /// rail's, and how many that one does where a rail's turn tells; `None` where the turns don't tell.
    /// The rails may come in any order: any two of them have to differ by whole rounds to a quarter.
    fn rounds_more(
        &self,
        span: usize,
        rounds: &[f64],
        about: &About,
        runs: &mut Option<Vec<Option<Pieces>>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<RoundsMore>, LoftError> {
        let runs = if let Some(runs) = runs {
            runs
        } else {
            let made: Result<_, LoftError> = (self.rails.iter())
                .map(|rail| Pieces::of(rail, budget, stop))
                .collect();
            runs.insert(made?)
        };
        let mut more = Vec::with_capacity(rounds.len());
        let (mut first, mut told) = (None, None);
        // (how far the differences stand off whole rounds: any two rails', not only against the first)
        let [mut least, mut most] = [0.0_f64; 2];
        for ((&round, a), run) in rounds.iter().zip(&self.anchors).zip(runs.iter()) {
            let (Some(a0), Some(a1), Some(run)) = (a.get(span), a.get(span + 1), run) else {
                return Ok(None);
            };
            let Some(own) = run.turn(&about.sight, [a0.t, a1.t], budget, stop)? else {
                return Ok(None);
            };
            let alone = own / TAU * about.way - round;
            let by = alone - *first.get_or_insert(alone);
            let off = by - by.round();
            (least, most) = (least.min(off), most.max(off));
            // (a saved loft's rails were each asked against the first alone)
            let apart = self.rules.own_walls && most - least > 0.25;
            if !by.is_finite() || off.abs() > 0.25 || apart {
                return Ok(None);
            }
            if told.is_none() && (alone - alone.round()).abs() <= 0.25 {
                told = Some(alone.round() - by.round() + 0.0);
            }
            more.push(by.round());
        }
        Ok((more.len() == rounds.len()).then_some((more, told)))
    }

    /// Of each rail that goes half round `span` or more by `ways` (`rounds`, `half`), that way or the other,
    /// whichever has its guided point nearer the rail at [`FOLLOWED`] parts of the span: where the
    /// rails' turns say nothing. Samples, so owed whichever it is.
    fn nearer(
        &self,
        span: usize,
        mut ways: Vec<f64>,
        (rounds, half): (&[f64], &[bool]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, LoftError> {
        /// Either way, and how far off its places are.
        type Either = [(f64, f64); 2];
        let n = self.pieces as f64;
        // (the rail, where it begins, and either way)
        let mut asked: Vec<(usize, f64, Either)> = Vec::new();
        for (r, ((&d, a), (&round, &half))) in
            (ways.iter().zip(&self.anchors).zip(rounds.iter().zip(half))).enumerate()
        {
            if half {
                let from = a.get(span).map_or(0.0, |a| a.u);
                let other = d - n * round.abs().round().max(1.0).copysign(round);
                asked.push((r, from, [(d, 0.0), (other, 0.0)]));
            }
        }
        for i in 0..=FOLLOWED {
            pay(self.net(), budget, stop)?;
            let f = f64::from(i) / f64::from(FOLLOWED);
            let p = match self.placing_by(span, f, &mut |n| pay(n, budget, stop)) {
                Ok(p) => p,
                // (a rail that meets the station's plane more than once has no one point there to
                // compare; the other places are each read for themselves)
                Err(LoftError::Refused(LoftRefusal::RailCrossing {
                    fault: RailFault::Twice,
                    ..
                })) => continue,
                Err(e) => return Err(e),
            };
            pay(asked.len(), budget, stop)?;
            for (r, from, both) in &mut asked {
                let Some(&q) = p.targets.get(*r) else {
                    continue;
                };
                for (d, off) in both {
                    let apart = point_at(&p.row, (*from + f * *d).rem_euclid(n))?.distance(q);
                    *off += apart * apart;
                }
            }
        }
        for (r, _, [(d, off), (other, less)]) in asked {
            // (on the mean no nearer than two points can be told apart)
            let mean = |sum: f64| (sum / f64::from(FOLLOWED + 1)).sqrt();
            let apart = (mean(off) - mean(less)).abs();
            if apart.is_nan() || apart <= self.res {
                return Err(LoftError::Refused(LoftRefusal::TurnUndecided { span }));
            }
            if let Some(way) = ways.get_mut(r) {
                *way = if off < less { d } else { other };
            }
        }
        Ok(ways)
    }

    /// The control points of the plain loft: what [`Railed::row`] goes over.
    fn net(&self) -> usize {
        let count = |axis| self.plain.knot_vector(axis).point_count();
        count(ParamAxis::U).saturating_mul(count(ParamAxis::V))
    }

    /// Where two rails' guided points meet across `span` (rails in another order round
    /// the far section than the near one, D1 of PF5446): each pair's `u` differ by an affine
    /// amount `a + f b`, so they meet at the fractions `f` in `(0, 1)` where it is a whole
    /// number of loops, read straight off, each paid for before it is listed. In order along the
    /// span, whichever order the rails are given in.
    fn meetings(
        &self,
        span: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Crossed>, LoftError> {
        // (round no loop, each `u` goes straight from one section's to the next's)
        let straight: Vec<f64>;
        let ways = if let Some(ways) = self.ways.get(span) {
            ways
        } else {
            straight = self
                .anchors
                .iter()
                .map(|a| match (a.get(span), a.get(span + 1)) {
                    (Some(a), Some(b)) => b.u - a.u,
                    _ => 0.0,
                })
                .collect();
            &straight
        };
        let guided: Vec<(f64, f64)> = (self.anchors.iter().zip(ways))
            .filter_map(|(a, &d)| Some((a.get(span)?.u, d)))
            .collect();
        let around = self.closed.then_some(self.pieces as f64);
        guided_meet(&guided, around, &mut || pay(1, budget, stop))
    }

    /// Checks that at each of `crossings` the two rails ask for one point, within
    /// [`Railed::within`]: a station cannot put one point of it in two places. The stations the
    /// guide builds meet the warp's own refusals (rails in line, too close, folds) and the
    /// final body its rail certificates; these meetings are checked whether or not a station
    /// falls on them. Where each of the two is met there is handed on, for what is read beside it.
    ///
    /// # Errors
    ///
    /// [`LoftRefusal::RailsMeetApart`] for two rails asking for points farther apart, the first
    /// along the span.
    fn meet_apart(
        &self,
        span: usize,
        crossings: &[Crossed],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CrossedAt>, LoftError> {
        let mut met = Vec::new();
        for &Crossed {
            at: f,
            rails: [i, j],
        } in crossings
        {
            pay(self.net(), budget, stop)?;
            let p = self.placing_by(span, f, &mut |n| pay(n, budget, stop))?;
            let (Some(qi), Some(qj)) = (p.targets.get(i), p.targets.get(j)) else {
                continue;
            };
            let apart = qi.distance(*qj);
            if apart.is_nan() || apart > self.within {
                return Err(LoftError::Refused(LoftRefusal::RailsMeetApart {
                    span,
                    at: f,
                    rails: [i, j],
                }));
            }
            if let Some(ts) = p.met([i, j]) {
                met.push(CrossedAt {
                    rails: [i, j],
                    read: Read { f, ts },
                });
            }
        }
        Ok(met)
    }

    /// [`Railed::keeps`] of every span.
    fn kept_spans(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Option<Keep>>, LoftError> {
        (0..self.v.len().saturating_sub(1))
            .map(|span| self.keeps(span, budget, stop))
            .collect()
    }

    /// Whether `span`'s stations keep the side planes, and how: the ways they are sized along and
    /// the rail they are carried with (PF5455; [`side_planes`](self::side_planes) docs): decided
    /// once for the whole span from the geometry, before any station is built, so a span is kept
    /// throughout or turned throughout. The pin (#29456) decides per station, and a span switching part-way folds
    /// its skin (two rails on a square, the turned rows Full clean).
    ///
    /// The span keeps when, at every station the check reads, the sizes the rails ask keep
    /// every kept plane ([`kept_map`]) along the same ways ([`ways`]) with one rail carrying
    /// throughout ([`carried`]). The
    /// stations read are every station the guide loop builds when it halves the span evenly
    /// to [`MAX_WIRES`] (`f = j / 2^KEPT_DEPTH`), coarse first, and each fraction where a
    /// guided point crosses a wall boundary (a corner, where a chord's part can vanish).
    /// Sampled (`Owed::KeptSpan`): the sizes are read at those stations, not bounded over the
    /// span between them, so a pole of a size between two of them is missed; a station the
    /// loop builds finer than that and cannot keep is refused by name
    /// ([`LoftRefusal::KeptPlanesLost`]), never switched. A span whose stations cannot all be
    /// placed (a rail missing a station's plane, which the loop refuses if it builds that
    /// station) is turned: keeping needs every station.
    // perf: up to 2^KEPT_DEPTH + 1 placings (a row and a crossing per rail) per span of a loft with
    // side planes, before the loop, then every way tried up to its first station that cannot keep;
    // both charged station by station.
    fn keeps(
        &self,
        span: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Keep>, LoftError> {
        if self.is_plain(span)
            || self.planes.is_empty()
            || self.centred
            || !(1..=2).contains(&self.crossed.len())
        {
            return Ok(None);
        }
        let mut fs: Vec<f64> = Vec::new();
        let steps = 1_u32 << KEPT_DEPTH;
        // the span's ends: its sections, but not a loft to a point's apex (no chord to size)
        fs.push(0.0);
        if span + 1 < self.sections {
            fs.push(1.0);
        }
        for depth in 1..=KEPT_DEPTH {
            let step = steps >> depth;
            fs.extend(
                (0..=steps)
                    .step_by(step as usize)
                    .filter(|j| (j / step) % 2 == 1)
                    .map(|j| f64::from(j) / f64::from(steps)),
            );
        }
        let (Some(crossings), Some(&v0), Some(&v1)) = (
            self.wall_crossings(span),
            self.v.get(span),
            self.v.get(span + 1),
        ) else {
            return Ok(None);
        };
        fs.extend(crossings);
        // the plain loft's knots across the span (its rows change form there)
        fs.extend(
            self.plain
                .knots(ParamAxis::V)
                .iter()
                .filter(|&&k| v0 < k && k < v1)
                .map(|&k| (k - v0) / (v1 - v0)),
        );
        let mut stations = Vec::with_capacity(fs.len());
        let columns = self.plain.knots(ParamAxis::U).len();
        for f in fs {
            pay(columns.saturating_mul(4), budget, stop)?;
            match self.guided(span, f, &mut |n| pay(n, budget, stop)) {
                Ok(station) => stations.push(station),
                Err(halt @ (LoftError::Exhausted(_) | LoftError::Stopped(_))) => return Err(halt),
                Err(_) => return Ok(None),
            }
        }
        let targets: Vec<Vec<Point3>> = (0..self.crossed.len())
            .map(|r| {
                stations
                    .iter()
                    .filter_map(|s| s.0.get(r).map(|x| x.1))
                    .collect()
            })
            .collect();
        let carry = carried(&self.planes, &targets);
        let dirs: Vec<Vec3> = stations.iter().map(|s| s.2).collect();
        let (planes, fit, size) = (&self.planes, self.fit, self.size);
        for ways in ways(planes, &dirs) {
            let keep = Keep { ways, carry };
            let mut every = true;
            for (pairs, middle, dir) in &stations {
                pay(planes.len(), budget, stop)?;
                if kept_map(pairs, planes, *middle, *dir, fit, size, keep).is_none() {
                    every = false;
                    break;
                }
            }
            if every {
                return Ok(Some(keep));
            }
        }
        Ok(None)
    }

    /// The station `f` of the way across `span` as it is before its move: each guided point with
    /// its rail's point, the station's middle and the loft's direction there.
    #[allow(clippy::type_complexity)] // the arguments of `kept_map`
    fn guided(
        &self,
        span: usize,
        f: f64,
        each: &mut Each<'_, LoftError>,
    ) -> Result<(Vec<(Point3, Point3)>, Point3, Vec3), LoftError> {
        let p = self.placing_by(span, f, each)?;
        let pairs = (p.us.iter().zip(&p.targets))
            .map(|(&u, &q)| Ok((point_at(&p.row, u)?, q)))
            .collect::<Result<_, LoftError>>()?;
        let (middle, dir) = self.middle(&p.row, p.v, span)?;
        Ok((pairs, middle, dir))
    }

    /// The fractions of `span` where a rail's guided `u` crosses a wall boundary (a whole
    /// number), strictly inside the span; `None` where the span's anchors are missing.
    fn wall_crossings(&self, span: usize) -> Option<Vec<f64>> {
        let mut out = Vec::new();
        for (rail, anchors) in self.anchors.iter().enumerate() {
            let u0 = anchors.get(span)?.u;
            let d = if self.closed {
                *self.ways.get(span)?.get(rail)?
            } else {
                anchors.get(span + 1)?.u - u0
            };
            if d == 0.0 || !d.is_finite() {
                continue;
            }
            let (lo, hi) = (u0.min(u0 + d), u0.max(u0 + d));
            let mut k = lo.floor() + 1.0;
            while k < hi {
                out.push((k - u0) / d);
                k += 1.0;
            }
        }
        Some(out)
    }

    /// The sampled choices a station was built on: a span kept ([`Railed::keeps`]), an axis
    /// ([`Railed::axis`]), a rail's longer way round ([`Railed::settled`]). A skin the loop accepted with no station of such a span does not
    /// depend on them.
    pub(super) fn choices(&self) -> Vec<Owed> {
        let kept = self.kept_built.get().map(|()| Owed::KeptSpan);
        let axis = self.axis_built.get().map(|()| Owed::StationAxis);
        let round = self.round_built.get().map(|()| Owed::RailWayRound);
        (kept.into_iter().chain(axis).chain(round))
            .chain(self.laid)
            .collect()
    }

    /// Records the loft's sampled choices on `body`, its result ([`owe_choices`]).
    fn owe(&self, body: &mut Brep, cx: &mut Cx<'_>) {
        owe_choices(&self.choices(), body, cx);
    }

    fn row(&self, v: f64) -> Result<NurbsCurve<3>, LoftError> {
        Ok(self.plain.iso(ParamAxis::V, v)?)
    }

    /// The plain loft's row `f` of the way across `span`, at its parameter `v`, turned with the
    /// sections ([`Rolled`]).
    fn row_at(&self, span: usize, f: f64, v: f64) -> Result<NurbsCurve<3>, LoftError> {
        let row = self.row(v)?;
        let Some(motion) = self.rolled.as_ref().and_then(|r| r.at(span, f)) else {
            return Ok(row);
        };
        let points: Vec<Point3> = points_of(&row)
            .into_iter()
            .map(|p| motion.point(p))
            .collect();
        with_points(&row, &points)
    }

    /// The station `f` of the way across `span`, before its map.
    fn placing(&self, span: usize, f: f64) -> Result<Placing, LoftError> {
        self.placing_by(span, f, &mut |_| Ok(()))
    }

    /// [`Railed::placing`], with `each` before every piece of the walks over the rails.
    fn placing_by(
        &self,
        span: usize,
        f: f64,
        each: &mut Each<'_, LoftError>,
    ) -> Result<Placing, LoftError> {
        let bad = LoftError::Refused(LoftRefusal::Guide { wire: span });
        let (Some(&v0), Some(&v1), Some(&n0), Some(&n1)) = (
            self.v.get(span),
            self.v.get(span + 1),
            self.normals.get(span),
            self.normals.get(span + 1),
        ) else {
            return Err(bad);
        };
        let v = v0 + f * (v1 - v0);
        let row = self.row_at(span, f, v)?;
        let between = match &self.rolled {
            Some(rolled) => rolled.normal(span, f, [n0, n1]),
            None => n0 + (n1 - n0) * f,
        };
        let normal = between
            .normalized()
            .ok_or(LoftError::Refused(LoftRefusal::Turning { span }))?;
        let count = self.crossed.len();
        let ways = if self.closed {
            Some(self.ways.get(span).ok_or(bad)?)
        } else {
            None
        };
        let (mut us, mut ts, mut targets) = (
            Vec::with_capacity(count),
            Vec::with_capacity(count),
            Vec::with_capacity(count),
        );
        for (rail, (r, anchors)) in self.spans.iter().zip(&self.anchors).enumerate() {
            let (Some(a0), Some(a1)) = (anchors.get(span), anchors.get(span + 1)) else {
                return Err(bad);
            };
            let u = if let Some(ways) = &ways {
                let d = ways.get(rail).copied().ok_or(bad)?;
                (a0.u + f * d).rem_euclid(self.pieces as f64)
            } else {
                a0.u + f * (a1.u - a0.u)
            };
            let anchor = if self.winding.is_some() {
                // Place the plane through the chord point. The crossing
                // still checks the rail and the nudges are applied below.
                let a = a0.on - a0.nudge;
                a + (a1.on - a1.nudge - a) * f
            } else {
                point_at(&row, u)?
            };
            let between = (a0.t, a1.t);
            let met = match r {
                Ok(spans) => crossing_between(spans, anchor, normal, self.res, between, each),
                Err(fault) => Err(Unread::Fault(*fault)),
            };
            let (t, hit) = met.map_err(|e| match e {
                Unread::Halted(halt) => halt,
                Unread::Fault(fault) => LoftError::Refused(LoftRefusal::RailCrossing {
                    rail,
                    at: WireAt::Station { span, f },
                    fault,
                }),
            })?;
            us.push(u);
            ts.push(t);
            targets.push(hit + a0.nudge * (1.0 - f) + a1.nudge * f);
        }
        Ok(Placing {
            row,
            v,
            normal: normal.as_vec(),
            us,
            ts,
            targets,
        })
    }

    /// What `span`'s stations turn about: the normal of its two sections' planes in place of the
    /// loft's own direction, where those are parallel and the stations turned about the loft's
    /// direction go back through one another along it (the pin's `span_normal`, `folds_back` and
    /// its caller, solidcore #38038).
    ///
    /// A station turned about the loft's direction stays in its plane only where that is the
    /// planes' normal. Where the sections' middles move sideways it leans, and the turn tips the
    /// station out of its plane, at worst through the ones beside it. Turned about the normal
    /// each stays in the plane its rails were met in, and the planes follow one another, so
    /// nothing goes back.
    ///
    /// The pin reads the stations it has built, by their Bernstein coefficients. Here the choice
    /// is made before any is, from [`TIPPED`] even ones and [`TIPPED_AT`] places of each of their
    /// spans. Sampled (`Owed::StationAxis`), whichever way it goes: a fold none of them meets
    /// leaves the span turned as it was, and so does a trial station that cannot be made, which
    /// says nothing. [`Axis::Own`] only where nothing is chosen, and
    /// [`Axis::Common`] where the two are known to be one.
    // perf: TIPPED stations more for each span on one or two rails between parallel planes whose
    // sections are not exactly turned half round into themselves about one line along the normal.
    fn axis(&self, span: usize) -> Axis {
        if let Some(&Axis::Common(normal)) = self.axes.get(span) {
            return Axis::Common(normal);
        }
        self.parallel(span).map_or(Axis::Own, |n| Axis::Sampled {
            normal: self.folds(span, n).then_some(n),
        })
    }

    /// The normal of `span`'s two planes where they are parallel and its stations are turned:
    /// one rail through the middles only moves them, three or more warp them.
    fn parallel(&self, span: usize) -> Option<Vec3> {
        if self.is_plain(span) || self.centred || self.crossed.len() > 2 {
            return None;
        }
        let (&n0, &n1) = (self.normals.get(span)?, self.normals.get(span + 1)?);
        (n0.cross(n1).length() <= PARALLEL && n0.dot(n1) > 0.0).then_some(n0)
    }

    /// `span`'s normal where the loft's own direction is known to be it ([`half_turned`]).
    fn common(&self, span: usize) -> Option<Vec3> {
        self.parallel(span)
            .filter(|&n| self.rolled.is_none() && half_turned(&self.plain, n))
    }

    /// Whether a trial station of `span` turned about the loft's direction is found behind the
    /// one before it along `normal`.
    fn folds(&self, span: usize, normal: Vec3) -> bool {
        let (Some(&v0), Some(&v1)) = (self.v.get(span), self.v.get(span + 1)) else {
            return false;
        };
        let mut before: Option<Vec<f64>> = None;
        for i in 0..=TIPPED {
            let f = f64::from(i) / f64::from(TIPPED);
            let row = if i == 0 || i == TIPPED {
                self.row_at(span, f, v0 + f * (v1 - v0))
            } else {
                self.built(span, f).map(|(row, _)| row)
            };
            // (one that cannot be made is passed over: the loft names it if it is asked for)
            let Some(after) = row.ok().and_then(|row| heights(&row, normal)) else {
                continue;
            };
            let back = |b: &Vec<f64>| b.iter().zip(&after).any(|(a, b)| a - b > self.within);
            if before.as_ref().is_some_and(back) {
                return true;
            }
            before = Some(after);
        }
        false
    }

    /// Refuses `span` where its one rail comes to the loft's middle ([`first_zero`]), looked for from the
    /// shares `fs` of it, in order. A share where no station can be placed says nothing: the loop names it
    /// if it asks for one there. A search that ends undecided says nothing either.
    // perf: four rows of the plain loft and a walk over the rail's spans for each share and each half it
    // is split to, charged before each piece, the ones that place nothing too.
    fn meets_middle(
        &self,
        span: usize,
        fs: &[f64],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), LoftError> {
        if self.centred || self.crossed.len() != 1 {
            return Ok(());
        }
        let columns = self.plain.knots(ParamAxis::U).len();
        let tiny = 1e-6 * self.size.max(1e-9);
        let at = |f: f64| {
            pay(columns.saturating_mul(4), budget, stop)?;
            match self.arm(span, f, &mut |n| pay(n, budget, stop)) {
                Ok(arm) => Ok(arm.filter(|a| a.was > tiny)),
                Err(halt @ (LoftError::Exhausted(_) | LoftError::Stopped(_))) => Err(halt),
                Err(_) => Ok(None),
            }
        };
        match first_zero(fs, self.res, at)? {
            Search::Near(place) => Err(LoftError::Refused(LoftRefusal::RailMeetsMiddle {
                span,
                place,
            })),
            Search::Clear | Search::Undecided => Ok(()),
        }
    }

    /// What the one rail sizes the station `f` of the way across `span` by.
    fn arm(
        &self,
        span: usize,
        f: f64,
        each: &mut Each<'_, LoftError>,
    ) -> Result<Option<Arm>, LoftError> {
        let p = self.placing_by(span, f, each)?;
        let (Some(&u), Some(&to)) = (p.us.first(), p.targets.first()) else {
            return Ok(None);
        };
        let (middle, dir) = self.middle(&p.row, p.v, span)?;
        let flat = |v: Vec3| v - dir * v.dot(dir);
        Ok(Some(Arm {
            middle,
            to: flat(to - middle),
            was: flat(point_at(&p.row, u)? - middle).length(),
        }))
    }

    /// The station `f` of the way across `span`, and whether it was made keeping the side planes.
    fn built(&self, span: usize, f: f64) -> Result<(NurbsCurve<3>, bool), LoftError> {
        self.built_on(&self.placing(span, f)?, span, f)
    }

    /// [`Railed::built`], from its placing.
    fn built_on(
        &self,
        p: &Placing,
        span: usize,
        f: f64,
    ) -> Result<(NurbsCurve<3>, bool), LoftError> {
        if p.targets.len() >= 3 {
            let size = self.size;
            return Ok((
                warp_station(
                    &p.row,
                    &p.us,
                    &p.targets,
                    p.normal,
                    size,
                    (span, f),
                    self.rules,
                )?,
                false,
            ));
        }
        let pairs: Vec<(Point3, Point3)> =
            p.us.iter()
                .zip(&p.targets)
                .map(|(&u, &q)| Ok((point_at(&p.row, u)?, q)))
                .collect::<Result<_, LoftError>>()?;
        let (middle, dir) = self.middle(&p.row, p.v, span)?;
        let mut kept = false;
        let map = match *pairs.as_slice() {
            [(from, to)] if self.winding.is_some() => self.on_chord(span, f, middle, from, to)?,
            // nothing to turn or size about: the station moves with the rail
            [(from, to)] if self.centred => Affine {
                from,
                to,
                m: [Vec3::X, Vec3::Y, Vec3::Z],
            },
            _ => match self.keeps.get(span).copied().flatten() {
                Some(keep) => {
                    kept = true;
                    kept_map(&pairs, &self.planes, middle, dir, self.fit, self.size, keep)
                        .ok_or(LoftError::Refused(LoftRefusal::KeptPlanesLost { span }))?
                }
                None => turn_map(&pairs, middle, dir, self.fit, self.size, span)?,
            },
        };
        let moved: Vec<Point3> = points_of(&p.row)
            .into_iter()
            .map(|x| map.apply(x))
            .collect();
        Ok((with_points(&p.row, &moved)?, kept))
    }

    /// Seen along the leg, a station is a turn and scale to the chord.
    /// Along the leg its height above the rail comes from the same point
    /// at the mitre. There a transverse displacement y needs a height h
    /// with n · (y + h dir) = 0. Take the station's share of that h,
    /// measured from the square end, which has no slope (#3975).
    fn on_chord(
        &self,
        span: usize,
        f: f64,
        middle: Point3,
        from: Point3,
        to: Point3,
    ) -> Result<Affine, LoftError> {
        let ([a, n, b], [rail]) = (self.normals.as_slice(), self.anchors.as_slice()) else {
            return Err(LoftError::Defect(LoftDefect::Matching));
        };
        let joint = rail.get(1).ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let (dir, share) = if span == 0 { (*a, f) } else { (*b, 1.0 - f) };
        let seen = dir.dot(*n);
        if seen <= 0.0 {
            return Err(LoftError::Refused(LoftRefusal::TurnsWithin { span }));
        }
        let flat = |x: Vec3| x - dir * x.dot(dir);
        let map = |p| turn_map(&[(from, p)], middle, dir, self.fit, self.size, span);
        let mut m = map(to)?.m;
        for (x, y) in m.iter_mut().zip(map(joint.on)?.m) {
            *x = flat(*x) - dir * (share * flat(y).dot(*n) / seen);
        }
        Ok(Affine { from, to, m })
    }

    /// The plain loft's middle at `v` and the unit direction a station there turns about: the
    /// loft's own ([`middle`]), or the normal of its span's planes ([`Railed::axis`]).
    fn middle(
        &self,
        row: &NurbsCurve<3>,
        v: f64,
        span: usize,
    ) -> Result<(Point3, Vec3), LoftError> {
        if let Some(
            &(Axis::Common(normal)
            | Axis::Sampled {
                normal: Some(normal),
            }),
        ) = self.axes.get(span)
        {
            return Ok((centroid(row, span)?, normal));
        }
        let (middle, way) = middle(&self.plain, &self.v, row, v, span)?;
        let motion = self.rolled.as_ref().and_then(|r| {
            let (&a, &b) = (self.v.get(span)?, self.v.get(span + 1)?);
            r.at(span, (v - a) / (b - a))
        });
        Ok((middle, motion.map_or(way, |m| m.way(way))))
    }
}

/// The size of the loft through `curves`, read off their control points, and the planes its stations
/// keep along `rails`.
fn sized_by(rails: &[NurbsCurve<3>], curves: &CompatibleCurves<3>) -> (f64, Vec<SidePlane>) {
    let size = Extent3d::hull(curves.points().iter().map(|&p| Point3::from(p)))
        .map_or(f64::INFINITY, |b| b.size().length());
    if rails.len() > 2 {
        return (size, Vec::new());
    }
    let rail_points: Vec<Vec<Point3>> = rails
        .iter()
        .map(|r| r.points().iter().map(|&p| Point3::from_array(p)).collect())
        .collect();
    (size, side_planes(&columns(curves), &rail_points, size))
}

/// By how much the plain loft through the sections laid out without the turns of `rolled` turns a corner
/// at each of `corners`: the rail's turn there over its turn from the section before to the one after,
/// chord to chord, both laid out ([`turned_sections`]'s share). The rail meets the sections at `met`.
fn laid_shares(
    rolled: &Rolled,
    met: &[Anchor],
    corners: &[(usize, Corner, f64)],
) -> Vec<(usize, f64)> {
    let at = |k: usize| met.get(k).map(|a| rolled.point_back(k, a.on));
    corners
        .iter()
        .filter_map(|&(k, _, turn)| {
            let (a, b, c) = (at(k.checked_sub(1)?)?, at(k)?, at(k + 1)?);
            let (into, on) = (b - a, c - b);
            let whole = fmath::atan2(into.cross(on).length(), into.dot(on));
            // (none where only a leg ends: it is left straight)
            let part = turn > 0.0 && turn < whole;
            Some((k, if part { turn / whole } else { 1.0 }))
        })
        .collect()
}

/// Whether there is one rail and, at each of the first `sections` sections, the point it
/// guides is the section's middle across the loft's direction, within `1e-6` of the loft's
/// `size` (the pin's `guided_at_the_middles`, #32177): one rail through the middles has
/// nothing to turn or size the stations about, so each only moves with it.
fn guided_at_the_middles(
    plain: &NurbsSurface<3>,
    vs: &[f64],
    anchors: &[Vec<Anchor>],
    sections: usize,
    size: f64,
) -> Result<bool, LoftError> {
    let [anchors] = anchors else {
        return Ok(false);
    };
    let tiny = 1e-6 * size.max(1e-9);
    let last_span = vs.len().saturating_sub(2);
    for (k, (anchor, &v)) in anchors.iter().zip(vs).take(sections).enumerate() {
        let dir = direction_at(plain, vs, k)?;
        let mid = centroid(&plain.iso(ParamAxis::V, v)?, k.min(last_span))?;
        let a = anchor.on - mid;
        if (a - dir * a.dot(dir)).length() > tiny {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The middle of `row`, the row of `plain` at `v`, and the plain loft's unit direction
/// there: the central difference of the middles over `1e-4` of the skin's parameter, `vs`
/// the sections' parameters.
fn middle(
    plain: &NurbsSurface<3>,
    vs: &[f64],
    row: &NurbsCurve<3>,
    v: f64,
    span: usize,
) -> Result<(Point3, Vec3), LoftError> {
    let dir = heading(plain, vs, v, span)?;
    Ok((centroid(row, span)?, dir))
}

/// The plain loft's unit direction at `v` ([`middle`]'s).
fn heading(plain: &NurbsSurface<3>, vs: &[f64], v: f64, span: usize) -> Result<Vec3, LoftError> {
    let [behind, ahead] = rows_beside(plain, vs, v, span)?;
    let dir = (centroid(&ahead, span)? - centroid(&behind, span)?)
        .normalized()
        .ok_or(LoftError::Refused(LoftRefusal::Shrinks { span }))?;
    Ok(dir.as_vec())
}

/// The rows of `plain` `1e-4` of the skin's parameter before and after `v`, held to its ends.
fn rows_beside(
    plain: &NurbsSurface<3>,
    vs: &[f64],
    v: f64,
    span: usize,
) -> Result<[NurbsCurve<3>; 2], LoftError> {
    let (Some(&first), Some(&last)) = (vs.first(), vs.last()) else {
        return Err(LoftError::Refused(LoftRefusal::Shrinks { span }));
    };
    let h = 1e-4 * (last - first);
    Ok([
        plain.iso(ParamAxis::V, (v - h).max(first))?,
        plain.iso(ParamAxis::V, (v + h).min(last))?,
    ])
}

/// The way the loft runs at section `k`, for what reads a facing there: the plain loft's own
/// direction ([`own_direction`]), else that of the nearest section that has one, the later of
/// two as near (PF7396: a dish whose middle rises as `v^3` leaves its first section with no
/// direction; the pin, with three or more rails, faces that section by its neighbour too).
///
/// # Errors
///
/// [`LoftRefusal::Shrinks`] where no section has a direction: the sections share one middle.
// perf: two rows and their middles per section asked, and as many again for each neighbour
// asked in the place of one with no direction.
pub(super) fn direction_at(
    plain: &NurbsSurface<3>,
    vs: &[f64],
    k: usize,
) -> Result<Vec3, LoftError> {
    let last_span = vs.len().saturating_sub(2);
    for away in 0..vs.len() {
        let before = k.checked_sub(away).filter(|_| away > 0);
        for j in [Some(k + away), before].into_iter().flatten() {
            if let Some(&v) = vs.get(j)
                && let Some(d) = own_direction(plain, vs, v, j.min(last_span))?
            {
                return Ok(d);
            }
        }
    }
    Err(LoftError::Refused(LoftRefusal::Shrinks {
        span: k.min(last_span),
    }))
}

/// The plain loft's own unit direction at `v` ([`heading`]'s), `None` where the middles beside
/// `v` part by so little that rounding could turn it by [`ALONG`], the bar its facings are
/// read past.
fn own_direction(
    plain: &NurbsSurface<3>,
    vs: &[f64],
    v: f64,
    span: usize,
) -> Result<Option<Vec3>, LoftError> {
    let rows = rows_beside(plain, vs, v, span)?;
    let [behind, ahead] = &rows;
    let step = centroid(ahead, span)? - centroid(behind, span)?;
    // A middle is a mean of the row's points at positive weights: each of its `8 n` nodes is
    // summed twice (above and below the bar), a point and its speed some 32 roundings.
    let size = rows
        .iter()
        .flat_map(|r| r.points().iter().flatten())
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let nodes = GAUSS_8.len() * ahead.knots().len();
    let rounding = 2.0 * gamma(2 * nodes + 32) * size;
    Ok((step.length() * ALONG > rounding)
        .then(|| step.normalized().map(UnitVec3::as_vec))
        .flatten())
}

impl Guides for Railed<'_> {
    fn rails(&self) -> &[NurbsCurve<3>] {
        self.rails
    }

    fn held(&self) -> Vec<RailHeld> {
        self.held.clone()
    }

    fn plainly(&self) -> bool {
        !self.plainly.is_empty() && self.plainly.iter().all(|&plainly| plainly)
    }

    fn turned(&self) -> Option<Vec<(usize, f64)>> {
        self.turned.clone()
    }

    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        self.nodes_paid(wire, &mut Budget::unlimited(), &Stop::new())
    }

    fn nodes_paid(
        &self,
        wire: &Wire<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<RailNode>, LoftError> {
        match wire.at {
            WireAt::Section(k) => self
                .anchors
                .iter()
                .map(|a| {
                    a.get(k)
                        .map(|a| RailNode { t: a.t, u: a.u })
                        .ok_or(LoftError::Refused(LoftRefusal::Guide { wire: k }))
                })
                .collect(),
            WireAt::Station { span, f } => {
                let mut p = self.placing(span, f)?;
                if self.is_plain(span) {
                    p = p.at_feet(budget, stop)?;
                }
                Ok(p.ts
                    .iter()
                    .zip(&p.us)
                    .map(|(&t, &u)| RailNode { t, u })
                    .collect())
            }
        }
    }

    fn between(
        &self,
        places: &[(usize, f64)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), LoftError> {
        for wires in places.chunk_by(|a, b| a.0 == b.0) {
            let Some(&(span, _)) = wires.first() else {
                continue;
            };
            let mut fs: Vec<f64> = wires.iter().map(|&(_, f)| f).collect();
            if fs.last().is_some_and(|&f| f < 1.0) {
                fs.push(1.0);
            }
            // (without a station they are the ends the even shares began with)
            if fs.len() > 2 {
                self.meets_middle(span, &fs, budget, stop)?;
            }
        }
        Ok(())
    }

    fn thinned(&self, span: usize) -> Option<f64> {
        let kept = self.keeps.get(span).is_some_and(Option::is_some);
        kept.then_some(self.res)
    }

    fn wide(&self, span: usize, f: f64) -> bool {
        // The chord can be on the skin before the opposite wall is
        // close. Bound the angular step there as on a rolled bend.
        if let Some(angles) = self.winding
            && let Some(&angle) = angles.get(span)
        {
            return super::rolled::wide_turn(f * angle, self.within, self.size);
        }
        self.rolled
            .as_ref()
            .is_some_and(|r| r.wide(span, f, self.within, self.size))
    }

    fn station(
        &self,
        span: usize,
        f: f64,
        _skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError> {
        if let Some(&Some(apart)) = self.apart.get(span) {
            return Err(LoftError::Refused(apart));
        }
        if self.is_plain(span) {
            return Ok(self.placing(span, f)?.row);
        }
        let (curve, kept) = self.built(span, f)?;
        if self.round.get(span) == Some(&true) {
            self.round_built.get_or_init(|| ());
        }
        if kept {
            self.kept_built.get_or_init(|| ());
        }
        if matches!(self.axes.get(span), Some(Axis::Sampled { .. })) {
            self.axis_built.get_or_init(|| ());
        }
        Ok(curve)
    }
}

/// The even parts of a span its one rail is first read at ([`Railed::meets_middle`]).
const EIGHTHS: u32 = 8;

/// How often a part of a span is halved ([`first_zero`]).
const HALVED: u32 = 50;

/// How many places are read in one part of a span at most ([`first_zero`]). A touch takes under a hundred,
/// and so does a size that the resolution only just tells from none.
const READ: usize = 512;

/// The size of a station, of its row's, at which one that the resolution hides is as good as none
/// ([`first_zero`]).
const LEAST: f64 = 1e-3;

/// What one rail sizes a station by, across the direction it is turned about.
#[derive(Clone, Copy, Debug)]
struct Arm {
    /// The loft's middle.
    middle: Point3,
    /// The way from there to the rail.
    to: Vec3,
    /// How far the point the rail guides was from it on the plain loft.
    was: f64,
}

/// What [`first_zero`] found.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Search {
    /// The loft's middle at a place that was read, where the rail is at it.
    Near(Point3),
    /// No such place, every part told clear of one.
    Clear,
    /// No such place, and some part neither clear nor halved to an end within [`READ`] places.
    Undecided,
}

/// The first place found where the rail, read by `at` as the share of a span, is within `res` of the
/// loft's middle and the station's size at most [`LEAST`] of its row's: the loft would shrink there to
/// almost nothing (PF11666).
///
/// A station has its size where it stands and says nothing of the way to the next: stations either side of
/// such a place are sound and the skin between them narrows to almost a point. So the size, the way from
/// the middle to the rail over how far the guided point was, is followed from each of `fs` to the next. It
/// is clear over a part whose chord is farther from zero than what `res` is of the size and four times what
/// the size halfway stands off that chord, and over one that reads the same at both ends and halfway; any
/// other part is halved.
///
/// What is found was read. It says that the rail is at the middle, not that it goes through to the other
/// side. That a part is clear is no proof (PF11685): a rail that goes to the middle and back within one part
/// and shows nothing of it at the ends and halfway is missed, so the parts are also those between the last
/// wires, where the skin is proved to follow the rail.
///
/// A rail and a guided point that come to the middle together leave the size as it is, and are not one.
/// What `at` refuses, a grant spent or a stop, ends the search as it is; that is no answer of the search's.
fn first_zero(
    fs: &[f64],
    res: f64,
    mut at: impl FnMut(f64) -> Result<Option<Arm>, LoftError>,
) -> Result<Search, LoftError> {
    let gone = |a: &Option<Arm>| {
        a.filter(|a| a.to.length() <= res && a.to.length() <= LEAST * a.was)
            .map(|a| Search::Near(a.middle))
    };
    let size = |a: Arm| a.to * (1.0 / a.was);
    let mut parts = Vec::new();
    let mut before: Option<(f64, Option<Arm>)> = None;
    for &f in fs {
        let arm = at(f)?;
        if let Some(found) = gone(&arm) {
            return Ok(found);
        }
        if let Some(b) = before {
            parts.push((b, (f, arm)));
        }
        before = Some((f, arm));
    }
    let mut end = Search::Clear;
    for (a, b) in parts {
        let mut halves = vec![(a, b, HALVED)];
        let mut read = 0;
        while let Some((a, b, left)) = halves.pop() {
            let f = 0.5 * (a.0 + b.0);
            if (a.1.is_none() && b.1.is_none()) || f <= a.0 || f >= b.0 {
                continue;
            }
            if left == 0 {
                // (two sizes that do not meet, as where the guided point goes through the middle)
                continue;
            }
            if read == READ {
                end = Search::Undecided;
                break;
            }
            read += 1;
            let arm = at(f)?;
            if let Some(found) = gone(&arm) {
                return Ok(found);
            }
            if let (Some(p), Some(m), Some(q)) = (a.1, arm, b.1) {
                let least = (res / p.was.min(q.was)).min(LEAST);
                let (p, m, q) = (size(p), size(m), size(q));
                let near =
                    scx_num::line::distance_to_segment(Point3::ORIGIN, p.to_point(), q.to_point());
                let same = p == m && m == q;
                if same || near > least + 4.0 * (m - (p + q) * 0.5).length() {
                    continue;
                }
            }
            halves.push(((f, arm), b, left - 1));
            halves.push((a, (f, arm), left - 1));
        }
    }
    Ok(end)
}

/// How far it is from `u0` to `u1` round a closed loop of `n` pieces, signed, the shorter way
/// (the pin's `interpolate_g`).
fn around(u0: f64, u1: f64, n: f64) -> f64 {
    let mut d = u1 - u0;
    if d > n / 2.0 {
        d -= n;
    } else if d < -n / 2.0 {
        d += n;
    }
    d
}

/// The even parts of a span at which the longer way round it is compared with the shorter
/// ([`Railed::nearer`]).
const FOLLOWED: u32 = 16;

/// The part of the tolerance within which rails run along a loft ([`Railed::runs_along`]): the proof
/// takes some of the rest.
const ALMOST: f64 = 0.875;

/// How far beside a crossing of two rails the first of its stations is asked how it is sized, as a part
/// of the span ([`Railed::sized_at`]): about the finest the loop halves one down to. The next are each
/// four times as far.
const BESIDE: f64 = 1.0 / 256.0;

/// How far beside it at least one is asked: from about there the loop begins to halve a span.
const WIDE: f64 = 1.0 / 16.0;

/// The part of the loft's size two guided points are apart where they size a station by themselves: a
/// rail's tolerance then counts for no more than this many times in it.
const APART: f64 = 8.0;

/// How often the way between two such stations is halved to find both rails straight.
const HALVES: u32 = 12;

/// A station read beside a crossing: how far across the span, and where the two rails meet it.
#[derive(Clone, Copy, Debug)]
struct Read {
    f: f64,
    ts: [f64; 2],
}

/// `None` for a refusal; what stops the work goes on.
fn refused_none<T>(made: Result<T, LoftError>) -> Result<Option<T>, LoftError> {
    match made {
        Ok(made) => Ok(Some(made)),
        Err(LoftError::Refused(_)) => Ok(None),
        Err(e) => Err(e),
    }
}

/// How the planes of the stations between two of them lie along the normal of one of the two: the
/// lowest and the highest of the points that carry them ([`Railed::sweeps`]).
///
/// A place that is no higher than the lowest along both normals lies behind each of those planes,
/// whose normals lie between the two; one no lower than the highest lies before each.
#[derive(Clone, Copy, Debug)]
struct Sweep {
    normal: Vec3,
    low: f64,
    high: f64,
}

/// The chords each knot span of a section's outline is measured by ([`Outline`]).
const ROUND: usize = 16;

/// How near two parts of a round are one: the rounding of the sums they come by, with room.
const SAME: f64 = 1e-9;

/// Whether `round`, in whole rounds, is half of one or more, either way.
fn half_round(round: f64) -> bool {
    round.abs() >= 0.5 - SAME
}

/// Two sections seen along the line between their middles, each lying round it once.
struct About {
    sight: Sight,
    near: Pieces,
    far: Pieces,
    /// `1` where the outlines run round the line forwards, else `-1`.
    way: f64,
    /// The angle from where the near outline begins to where the far one does, the shorter way: the
    /// plain loft between them goes straight.
    begins: f64,
    n: f64,
}

impl About {
    /// How many rounds the guided point goes that leaves the near outline at `u` and goes `d` on, as
    /// the outlines run.
    fn guided(&self, u: f64, d: f64, budget: &mut Budget, stop: &Stop) -> Result<f64, LoftError> {
        let from = u.rem_euclid(self.n);
        let to = from + d;
        let loops = (to / self.n).floor();
        // (no part of an outline comes to the line: the whole of it doesn't)
        let mut before = |outline: &Pieces, u: f64| -> Result<f64, LoftError> {
            Ok(outline
                .turn(&self.sight, [0.0, u], budget, stop)?
                .unwrap_or(0.0))
        };
        let near = before(&self.near, from)?;
        let far = before(&self.far, to - loops * self.n)?;
        Ok((self.begins + far - near) / TAU * self.way + loops)
    }
}

/// A section's closed outline, read along chords: places by `u`, and how much of its length lies
/// before each.
struct Outline(Vec<(f64, f64)>);

impl Outline {
    fn of(curve: &NurbsCurve<3>, budget: &mut Budget, stop: &Stop) -> Result<Self, LoftError> {
        let (mut at, mut length) = (Vec::new(), 0.0);
        let mut last: Option<Point3> = None;
        for w in curve.knots().windows(2) {
            let &[a, b] = w else { continue };
            if b <= a {
                continue;
            }
            pay(ROUND, budget, stop)?;
            for i in usize::from(last.is_some())..=ROUND {
                let u = a + (b - a) * (i as f64 / ROUND as f64);
                let p = point_at(curve, u)?;
                length += last.map_or(0.0, |q| q.distance(p));
                at.push((u, length));
                last = Some(p);
            }
        }
        if length > 0.0 {
            for (_, share) in &mut at {
                *share /= length;
            }
        }
        Ok(Self(at))
    }

    /// The share before `u`, whole rounds counted.
    fn before(&self, u: f64) -> f64 {
        let Some(&(end, all)) = self.0.last() else {
            return 0.0;
        };
        let rounds = (u / end).floor();
        let u = u - rounds * end;
        let k = self.0.partition_point(|at| at.0 <= u);
        let within = match (k.checked_sub(1).and_then(|k| self.0.get(k)), self.0.get(k)) {
            (Some(a), Some(b)) => a.1 + (b.1 - a.1) * ((u - a.0) / (b.0 - a.0)),
            (None, _) => 0.0,
            (_, None) => all,
        };
        rounds * all + within
    }

    /// The share between `u` and `d` farther on, signed.
    fn travel(&self, u: f64, d: f64) -> f64 {
        self.before(u + d) - self.before(u)
    }
}

/// How many whole rounds each rail goes more than its guided point, against the first rail's, and how many
/// the first does where a rail's turn tells ([`Railed::rounds_more`]).
type RoundsMore = (Vec<f64>, Option<f64>);

/// Two rails whose guided points meet: how far across the span, and which.
#[derive(Clone, Copy, Debug)]
struct Crossed {
    at: f64,
    rails: [usize; 2],
}

/// What a span's rails settle about its stations ([`Railed::settled`]).
#[derive(Default)]
struct Settled {
    /// Whether the way round is owed ([`Railed::way_round`]).
    round: bool,
    /// Why it can have none.
    apart: Option<LoftRefusal>,
    /// Whether they are the plain loft's rows ([`Railed::runs_along`]).
    plainly: bool,
    /// Where else two rails cross at one point.
    met: Vec<CrossedAt>,
}

/// Two rails that cross at one point: which, and the station there with the place of each on it.
#[derive(Clone, Copy, Debug)]
struct CrossedAt {
    rails: [usize; 2],
    read: Read,
}

/// Where points that each begin at a `u` and go evenly on by a way meet, two by two: on a loop of
/// length `around`, or on a line where it is `None`. In order of how far along; `each` is asked
/// before every one is listed, as whole rounds make any number of them.
fn guided_meet(
    guided: &[(f64, f64)],
    around: Option<f64>,
    each: &mut dyn FnMut() -> Result<(), LoftError>,
) -> Result<Vec<Crossed>, LoftError> {
    let mut met: Vec<Crossed> = Vec::new();
    for (i, &(ui, di)) in guided.iter().enumerate() {
        for (j, &(uj, dj)) in guided.iter().enumerate().skip(i + 1) {
            each()?;
            let (a, b) = (ui - uj, di - dj);
            if b == 0.0 {
                continue;
            }
            let (lo, hi) = if b > 0.0 { (a, a + b) } else { (a + b, a) };
            // (on a line only where they are the same)
            let n = around.unwrap_or(1.0);
            let mut k = around.map_or(0.0, |n| (lo / n).floor());
            while k * n <= hi {
                each()?;
                let at = (k * n - a) / b;
                if at > 0.0 && at < 1.0 {
                    met.push(Crossed { at, rails: [i, j] });
                }
                if around.is_none() {
                    break;
                }
                k += 1.0;
            }
        }
    }
    met.sort_by(|a, b| a.at.total_cmp(&b.at));
    Ok(met)
}

/// How the rails go round a closed loop across a span ([`turns`]).
#[derive(Debug, PartialEq)]
enum Turns {
    /// Each rail's travel, in the rails' order: the rails keep their order round the loop.
    One(Vec<f64>),
    /// The rails keep their order, but two whole turns move them equally, or too nearly so
    /// for where they meet the sections to tell: each one's travels, in the rails' order.
    Tie(Vec<f64>, Vec<f64>),
    /// The rails come round the far end in another order than round the near one, or two meet
    /// at an end: each rail's shorter way, in the rails' order.
    Crossed(Vec<f64>),
    /// As [`Turns::Crossed`], but this rail goes half a loop round (within where it meets the
    /// sections): it has no shorter way.
    Half(usize),
}

/// Whether the exact value `x` is above (`1`), below (`-1`) or within `slack` of zero (`0`).
fn sign_beyond(x: &Expansion, slack: f64) -> i32 {
    if x.sub(&Expansion::of(slack)).sign() > 0 {
        1
    } else if x.add(&Expansion::of(slack)).sign() < 0 {
        -1
    } else {
        0
    }
}

/// How far each rail goes round a closed loop of `n` pieces from `u0` to `u1` (`ends`, per
/// rail), all chosen together so the rails never pass one another (PF5446). Sorted by where
/// they leave, the rails' arrivals are unwrapped in that cyclic order, each the first beyond
/// the one before; they keep the order only if the last is within a loop of the first, and
/// every way that keeps it is then this one moved a whole number `k` of loops. Of those the
/// one with the least total squared travel is taken: each rail's shorter way whenever those
/// keep the order.
///
/// With `m` rails of travels `d` (at `k = 0`) the cost of `k + 1` less that of `k` is `n`
/// times `2 sum(d) + m (2k + 1) n`, increasing in `k`; its sign is read exactly
/// ([`Expansion`]) on the travels as whole loops plus the ends' own values, so it does not
/// hang on the order a rounded sum is taken in. `slack` (per rail, by the rails' order; none
/// given is none) bounds how far each rail's travel may be off through where it meets the
/// sections: a sign within twice their sum of zero is not decided, a [`Turns::Tie`]. Rails
/// in another order each go the shorter way, but one within its slack of half a loop has
/// none ([`Turns::Half`]). The answer is the same for the rails in any order.
fn turns(ends: &[(f64, f64)], slack: &[f64], n: f64) -> Turns {
    let slack_of = |r: usize| slack.get(r).copied().unwrap_or(0.0);
    // (leaves, arrives, whole loops added to the arrival, rail)
    let mut order: Vec<(f64, f64, i64, usize)> = ends
        .iter()
        .enumerate()
        .map(|(r, &(u0, u1))| (u0.rem_euclid(n), u1.rem_euclid(n), 0, r))
        .collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.3.cmp(&b.3)));
    let mut crossed = false;
    let mut first: Option<f64> = None;
    let mut last: Option<(f64, f64)> = None;
    for item in &mut order {
        let (s, t) = (item.0, item.1);
        let e = match last {
            None => t,
            Some((s_before, e_before)) => {
                if s <= s_before {
                    crossed = true;
                    break;
                }
                let loops = ((e_before - t) / n).ceil();
                let e = t + n * loops;
                if e <= e_before {
                    crossed = true;
                    break;
                }
                // Whole loops of a loop's length at most a few rails long: exact.
                item.2 = loops as i64;
                e
            }
        };
        let e0 = *first.get_or_insert(e);
        if e >= e0 + n {
            crossed = true;
            break;
        }
        last = Some((s, e));
    }
    if crossed {
        let mut ways = vec![0.0; ends.len()];
        for (r, &(u0, u1)) in ends.iter().enumerate() {
            let (s, t) = (u0.rem_euclid(n), u1.rem_euclid(n));
            let d = Expansion::difference(t, s);
            for c in [-n, 0.0, n] {
                let y = d.add(&Expansion::of(c));
                if sign_beyond(&y.sub(&Expansion::of(0.5 * n)), slack_of(r)) == 0
                    || sign_beyond(&y.add(&Expansion::of(0.5 * n)), slack_of(r)) == 0
                {
                    return Turns::Half(r);
                }
            }
            if let Some(w) = ways.get_mut(r) {
                *w = around(s, t, n);
            }
        }
        return Turns::Crossed(ways);
    }
    let m = ends.len();
    if m == 0 {
        return Turns::One(Vec::new());
    }
    // The exact sum of the travels at `k = 0`, and its bound through the ends.
    let mut sum = Expansion::of(0.0);
    let mut bound = 0.0;
    for &(s, t, loops, r) in &order {
        sum = sum
            .add(&Expansion::difference(t, s))
            .add(&Expansion::of(n * loops as f64));
        bound += slack_of(r);
    }
    // The cost of `k + 1` less that of `k`, over `n`: `2 sum + m (2k + 1) n`, exact for the
    // few whole loops near the least cost.
    let step = |k: i64| {
        sum.add(&sum)
            .add(&Expansion::of(m as f64 * (2 * k + 1) as f64 * n))
    };
    let side = |k: i64| sign_beyond(&step(k), 2.0 * bound);
    // Start at the rounded least cost and walk to the first `k` whose step is not down.
    let rough = sum.quotient(&Expansion::of(m as f64 * n));
    let mut k = (-rough).floor() as i64;
    for _ in 0..8 {
        if side(k) < 0 {
            k += 1;
        } else if side(k - 1) >= 0 {
            k -= 1;
        } else {
            break;
        }
    }
    let moved = |k: i64| {
        let mut out = vec![0.0; m];
        for &(s, t, loops, r) in &order {
            if let Some(x) = out.get_mut(r) {
                *x = (t - s) + n * (loops + k) as f64;
            }
        }
        out
    };
    if side(k) == 0 {
        Turns::Tie(moved(k), moved(k + 1))
    } else {
        Turns::One(moved(k))
    }
}

/// The closest point of `placed`'s loop to `q`: its `u` on the loft's curve (piece `j` on
/// `[j, j + 1]`), the point, and its distance.
fn on_section(placed: &Placed, q: Point3) -> (f64, Point3, f64) {
    let Ok(found) = on_section_by(placed, q, |_| Ok::<_, core::convert::Infallible>(()));
    found
}

/// [`on_section`], `each` asked before every [`READ`] pieces, or as many as are left.
fn on_section_by<E>(
    placed: &Placed,
    q: Point3,
    mut each: impl FnMut(usize) -> Result<(), E>,
) -> Result<(f64, Point3, f64), E> {
    let d = q - placed.origin;
    let p = Point2::new(d.dot(placed.a), d.dot(placed.s));
    let mut best = (0.0, placed.origin, f64::INFINITY);
    for (j, piece) in placed.pieces.iter().enumerate() {
        if j % READ == 0 {
            each(READ.min(placed.pieces.len() - j))?;
        }
        let (u, at) = match *piece {
            Piece::Line { a, b } => {
                let (_, t) = scx_num::line::nearest_on_segment_2d(p, a, b);
                (t, piece.point(t))
            }
            Piece::Arc {
                c,
                from,
                sweep,
                a,
                b,
                ..
            } => {
                let turn = sweep.abs();
                let w = p - c;
                let theta = fmath::atan2(w.y, w.x);
                let ahead = if sweep > 0.0 {
                    (theta - from).rem_euclid(TAU)
                } else {
                    (from - theta).rem_euclid(TAU)
                };
                let phi = if ahead <= turn {
                    ahead
                } else if p.distance(a) <= p.distance(b) {
                    0.0
                } else {
                    turn
                };
                (arc_u(turn, phi), piece.point(phi / turn))
            }
            // The curve's own parameter: a Bézier's and a held conic's is the loft's on its
            // span; an ellipse's angle is put on its conic spans as an arc's.
            Piece::Free { ref f, .. } => {
                let s = f.nearest(p);
                let u = match *f {
                    Free::Ellipse { sweep, .. } => arc_u(sweep.abs(), s * sweep.abs()),
                    Free::Rational { .. } | Free::Bezier(_) => s,
                };
                (u, f.point(s))
            }
        };
        let on = placed.world(at);
        let dist = on.distance(q);
        if dist < best.2 {
            best = (j as f64 + u, on, dist);
        }
    }
    Ok(best)
}

/// The share of a piece's `[j, j + 1]` at the angle `phi` into an arc of `turn` radians as
/// the loft writes it ([`nurbs`](super::nurbs)): equal conic arcs of at most a quarter turn,
/// each of half-angle `h` and middle weight `cos h`, on which the angle `a` from the arc's
/// bisector is at the parameter `s` with `tan(a / 2) = (2 s - 1) tan(h / 2)`.
fn arc_u(turn: f64, phi: f64) -> f64 {
    let m = (turn / core::f64::consts::FRAC_PI_2 - 1e-9).ceil().max(1.0);
    let step = turn / m;
    let k = (phi / step).floor().clamp(0.0, m - 1.0);
    let h = step / 2.0;
    let a = phi - k * step - h;
    let s = ((fmath::tan(a / 2.0) / fmath::tan(h / 2.0) + 1.0) / 2.0).clamp(0.0, 1.0);
    (k + s) / m
}

/// The centroid of `c` by length, each knot span by eight-point Gauss-Legendre (the pin's
/// `centroid`); a station of no length, on `span`, is refused as shrinking.
pub(super) fn centroid(c: &NurbsCurve<3>, span: usize) -> Result<Point3, LoftError> {
    centroid_by(c, span, || Ok(()))
}

/// [`centroid`], `each` asked before the eight points of each knot span are read.
pub(super) fn centroid_by(
    c: &NurbsCurve<3>,
    span: usize,
    mut each: impl FnMut() -> Result<(), LoftError>,
) -> Result<Point3, LoftError> {
    let (mut sum, mut length) = (Vec3::ZERO, 0.0);
    for w in c.knots().windows(2) {
        let [a, b] = *w else { continue };
        if b <= a {
            continue;
        }
        each()?;
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        for (x, wt) in GAUSS_8 {
            let [p, dp] = c.derivs::<2>(mid + half * x, Approach::Above)?;
            let ds = wt * half * Vec3::from_array(dp).length();
            sum += Vec3::from_array(p) * ds;
            length += ds;
        }
    }
    if length.is_nan() || length <= 0.0 {
        return Err(LoftError::Refused(LoftRefusal::Shrinks { span }));
    }
    Ok((sum * (1.0 / length)).to_point())
}

/// An affine move: `x` goes to `to + m (x - from)`, `m` by its columns.
struct Affine {
    from: Point3,
    to: Point3,
    m: [Vec3; 3],
}

impl Affine {
    fn apply(&self, x: Point3) -> Point3 {
        self.to + apply(&self.m, x - self.from)
    }
}

/// The columns of the sections' control points between their corners: `columns[k][s]` holds
/// the control points of section `s` that shape its `k`-th run between two knots of full
/// multiplicity (the pieces a section's curves join at a corner, a wall's `[j, j + 1]` among
/// them; [`side_planes`]'s columns, the pin's paired section curves).
fn columns(curves: &CompatibleCurves<3>) -> Vec<Vec<Vec<Point3>>> {
    let p = curves.degree();
    let knots = curves.knot_vector().knots();
    let n = curves.knot_vector().point_count();
    let (Some(&lo), Some(&hi)) = (knots.get(p), knots.get(n)) else {
        return Vec::new();
    };
    // the breaks: the domain's ends and every inner knot repeated at least `p` times
    let mut breaks = vec![lo];
    for &k in knots.get(p + 1..n).unwrap_or(&[]) {
        let times = knots.iter().filter(|&&x| x == k).count();
        if times >= p && breaks.last().is_some_and(|&b| b < k) {
            breaks.push(k);
        }
    }
    if breaks.last().is_some_and(|&b| b < hi) {
        breaks.push(hi);
    }
    let count = curves.count();
    breaks
        .windows(2)
        .filter_map(|w| match *w {
            [a, b] => Some((a, b)),
            _ => None,
        })
        .map(|(a, b)| {
            // the control points whose support `[t_i, t_{i + p + 1}]` overlaps `(a, b)`
            let shaping: Vec<usize> = (0..n)
                .filter(|&i| {
                    knots.get(i).is_some_and(|&t| t < b)
                        && knots.get(i + p + 1).is_some_and(|&t| t > a)
                })
                .collect();
            (0..count)
                .map(|s| {
                    shaping
                        .iter()
                        .filter_map(|&i| curves.points().get(s * n + i))
                        .map(|&q| Point3::from_array(q))
                        .collect()
                })
                .collect()
        })
        .collect()
}

/// The station turned about the loft's direction `dir` and sized about its `middle` (one rail)
/// or with the line between the rails (two), leaning along `dir` (the pin's `station_map`, its
/// `turn_map` after #29456; [module](self) docs).
fn turn_map(
    pairs: &[(Point3, Point3)],
    middle: Point3,
    dir: Vec3,
    fit: RailFit,
    size: f64,
    span: usize,
) -> Result<Affine, LoftError> {
    let shrinks = LoftError::Refused(LoftRefusal::Shrinks { span });
    let (from, to, a, r, two) = match *pairs {
        [(p, q)] => (middle, middle, p - middle, q - middle, false),
        [(p1, q1), (p2, q2)] => (p1, q1, p2 - p1, q2 - q1, true),
        _ => {
            return Err(LoftError::Refused(LoftRefusal::Rails {
                count: pairs.len(),
            }));
        }
    };
    let flat = |v: Vec3| v - dir * v.dot(dir);
    let (ap, rp) = (flat(a), flat(r));
    let tiny = 1e-6 * size.max(1e-9);
    if !(ap.length() > tiny && rp.length() > tiny) {
        return Err(shrinks);
    }
    let (Some(u0), Some(u1)) = (ap.normalized(), rp.normalized()) else {
        return Err(shrinks);
    };
    let (u0, u1) = (u0.as_vec(), u1.as_vec());
    let mut m = rail_map(dir, u0, dir, u1, rp.length() / ap.length(), fit);
    let lead = (r - a).dot(dir);
    if two {
        let lean = lead / ap.length();
        for (col, e) in m.iter_mut().zip([Vec3::X, Vec3::Y, Vec3::Z]) {
            *col += dir * (lean * e.dot(u0));
        }
    }
    let shift = if two { Vec3::ZERO } else { dir * lead };
    Ok(Affine {
        from,
        to: to + shift,
        m,
    })
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Accuracy, Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, UnitVec3, Vec3};
    use scx_nurbs::NurbsCurve;
    use scx_planar::Segment;

    use super::super::error::{LoftError, LoftRefusal};
    use super::super::nurbs::curves;
    use super::super::section::{Piece, Placed};
    use super::super::warp::point_at;
    use super::{
        Arm, Holds, LoftEnd, Plan, Rail, RailFit, Search, Section, Turns, Unread, around,
        crossing_between, first_zero, half_turned, heading, on_section, section_normals, turns,
    };
    use scx_num::budget::{Budget, Stop};

    /// The way from the middle to a rail, across `f` in eighths: it is found where it goes through zero
    /// between two of them, within a thousandth of the way from one, where it touches and where it stays
    /// just inside the resolution; one that stays clear by twice the resolution, passes beside it, or
    /// shrinks with the section's own point is none. No more than 200 are read, each is charged, and a stop
    /// raised at the twentieth ends it there.
    #[test]
    fn a_way_to_nothing_is_found_between_the_places_read() {
        let fs: Vec<f64> = (0..=8).map(|i| f64::from(i) / 8.0).collect();
        let arm = |x: f64, y: f64, was: f64| Arm {
            middle: Point3::ORIGIN,
            to: Vec3::new(x, y, 0.0),
            was,
        };
        let ask = |way: &dyn Fn(f64) -> Arm| {
            let mut seen = 0;
            let found = first_zero(&fs, 1e-5, |f| {
                seen += 1;
                Ok(Some(way(f)).filter(|a| a.was > 1e-6))
            });
            assert!(seen < 200, "{seen} places read");
            match found.expect("read") {
                Search::Near(_) => true,
                Search::Clear => false,
                Search::Undecided => panic!("undecided"),
            }
        };
        for at in [0.0601, 0.1251, 0.43, 0.9999] {
            assert!(ask(&|f| arm(5.0 * (f - at), 0.0, 5.0)), "{at}");
        }
        for (low, found) in [
            (-1.0, true),
            (-1e-3, true),
            (0.0, true),
            (5e-6, true),
            (2e-5, false),
            (0.1, false),
        ] {
            let dip = |f: f64| arm(40.0 * (f - 0.43) * (f - 0.43) + low, 0.0, 5.0);
            assert_eq!(ask(&dip), found, "{low}");
        }
        assert!(!ask(&|f| arm(5.0 * (f - 0.43), 1e-3, 5.0)));
        // (together at one end, and on the way)
        assert!(!ask(&|f| arm(5.0 * f, 0.0, 4.0 * f)));
        assert!(!ask(&|f| arm(
            5.0 * (f - 0.43),
            0.0,
            4.0 * (f - 0.43).abs()
        )));
        // One size all along, a thousandth of a row whose size the resolution hides, and the doubles beside
        // it: none leaves two halves like the whole.
        let least = 1e-3 / 128.0;
        for (to, found) in [
            (f64::next_down(least), true),
            (least, true),
            (f64::next_up(least), false),
        ] {
            assert_eq!(ask(&|_| arm(to, 0.0, 1.0 / 128.0)), found, "{to:e}");
        }
        // And as long as the resolution, of a row where a thousandth is more.
        for (to, found) in [(1e-5, true), (f64::next_up(1e-5), false)] {
            assert_eq!(ask(&|_| arm(to, 0.0, 3.0)), found, "{to:e}");
        }

        let read = |budget: &mut Budget, stop: &Stop, raise: bool| {
            let mut seen = 0;
            let found = first_zero(&fs, 1e-5, |f| {
                seen += 1;
                if raise && seen == 20 {
                    stop.set();
                }
                super::pay(1, budget, stop)?;
                Ok(Some(arm(5.0 * (f - 0.43), 0.0, 5.0)))
            });
            (seen, found)
        };
        let mut budget = Budget::new(1 << 20);
        let (seen, found) = read(&mut budget, &Stop::new(), false);
        assert!(
            matches!(found, Ok(Search::Near(_))) && seen > 20,
            "{seen} {found:?}"
        );
        assert_eq!(budget.used(), seen);
        let short = read(&mut Budget::new(seen - 1), &Stop::new(), false).1;
        assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
        let (seen, stopped) = read(&mut Budget::new(1 << 20), &Stop::new(), true);
        assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
        assert_eq!(seen, 20);

        // A size that never settles, a rounding from the limit either way: a part of it is given up after
        // its share of places, and that is no spent grant.
        let mut seen = 0_u32;
        let rough = first_zero(&fs, 1e-5, |_| {
            seen += 1;
            let to = if seen.is_multiple_of(2) { 1.0 } else { -1.0 };
            Ok(Some(arm(to, 0.0, 5.0)))
        });
        assert_eq!(rough, Ok(Search::Undecided));
        assert!(seen <= 9 + 8 * 512, "{seen}");
    }

    /// The refusal names the two sections, and a section past every count without the next.
    #[test]
    fn a_rail_at_the_middle_is_told_with_its_sections() {
        let told = |span: usize| {
            let place = Point3::new(1.0, 2.0, 3.0);
            LoftError::Refused(LoftRefusal::RailMeetsMiddle { span, place }).to_string()
        };
        assert!(told(1).contains("between sections 1 and 2, near (1, 2, 3)"));
        let last = format!("after section {}, near", usize::MAX);
        assert!(told(usize::MAX).contains(&last));
    }

    /// A rail of 10,000 spans in one line beside a round section: every reading of it goes over them all,
    /// charged a span at a time and ended by a stop in the middle, and the search of a loft along it
    /// passes on that its grant is spent.
    #[test]
    fn the_spans_of_a_dense_rail_are_charged_and_polled_at_every_reading() {
        const SPANS: usize = 10_000;
        let points: Vec<[f64; 3]> = (0..=SPANS)
            .map(|i| [5.0, 0.0, 10.0 * i as f64 / SPANS as f64])
            .collect();
        let mut knots = vec![0.0];
        knots.extend((0..=SPANS).map(|i| i as f64));
        knots.push(SPANS as f64);
        let knots = scx_nurbs::KnotVector::new(1, knots).expect("knots");
        let rail = NurbsCurve::new(knots, points, None).expect("a rail");
        let one = Rail::Nurbs(Arc::new(rail.clone()));
        let spans = one.spans().expect("spans");
        let ends = (0.0, SPANS as f64);
        let read = |halt: usize| {
            let (stop, mut seen) = (Stop::new(), 0);
            let at = Point3::new(0.0, 0.0, 6.0);
            let got = crossing_between(&spans, at, UnitVec3::Z, 1e-5, ends, &mut |n| {
                seen += 1;
                if seen == halt {
                    stop.set();
                }
                super::pay(n, &mut Budget::unlimited(), &stop)
            });
            (seen, got)
        };
        let (seen, got) = read(usize::MAX);
        assert!(got.is_ok() && seen >= SPANS, "{seen} {got:?}");
        // (the 5,000th call, about the 2,500th span: each is asked for before it is looked at, and
        // again before it is read)
        let (seen, got) = read(5000);
        assert!(
            matches!(got, Err(Unread::Halted(LoftError::Stopped(_)))),
            "{got:?}"
        );
        assert_eq!(seen, 5000);
        let mut seen = 0;
        let made = one.spans_by(&mut |_| {
            seen += 1;
            if seen == 5000 { Err(()) } else { Ok(()) }
        });
        assert!(
            matches!(made, Err(Unread::Halted(()))) && seen == 5000,
            "{seen}"
        );

        let ring = |z: f64| {
            let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).expect("a frame");
            let ring = Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward);
            Section::new(frame, vec![ring])
        };
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let rails = core::slice::from_ref(&rail);
        let crossed = super::crossed(rails);
        let tolerance = Accuracy::new(Length::from_mm(4e-3)).expect("a tolerance");
        let doc = scx_brep::Document::with_resolution(
            Resolution::new(Length::from_mm(1e-5)).expect("a resolution"),
        );
        let holds = Holds {
            rails: &crossed,
            within: 4e-3,
            ..Holds::by(super::LoftRules::as_saved())
        };
        let sections = [ring(0.0), ring(10.0)];
        let mut plan =
            Plan::build(&sections, [LoftEnd::Free; 2], holds, doc, budget, stop).expect("a plan");
        super::ready(&mut plan, rails, tolerance, budget, stop).expect("ready");
        let reach = super::Reach::new(1e-5, tolerance);
        let guides = super::Railed::new(
            &plan,
            rails,
            crossed.clone(),
            RailFit::Scale,
            reach,
            false,
            budget,
            stop,
        )
        .expect("guides");
        let ask = |budget: &mut Budget| guides.meets_middle(0, &[0.0, 0.5, 1.0], budget, stop);
        let mut all = Budget::new(1 << 30);
        ask(&mut all).expect("clear");
        assert!(all.used() >= 5 * SPANS as u64, "{}", all.used());
        // (in the first reading's walk, and in the last one's)
        for grant in [SPANS as u64 / 2, all.used() - 1] {
            let short = ask(&mut Budget::new(grant));
            assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
        }
    }

    /// Whether two rails lie on the plain loft of two rings of many lines is asked on a budget of its own:
    /// the pieces are walked a block at a time, charged before each and ended by a stop in the middle; the
    /// whole charge is grant enough, any less is `Exhausted` and never "not on the walls"; and it grows
    /// with the pieces and with the rails' chords, whether or not the rails lie on it.
    #[test]
    fn asking_whether_rails_lie_on_a_loft_is_charged_and_polled() {
        let at = |a: f64, r: f64| [r * fmath::cos(a), r * fmath::sin(a)];
        let tau = core::f64::consts::TAU;
        let ring = |z: f64, sides: u32| {
            let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).expect("a frame");
            let corner = |i: u32| {
                let [x, y] = at(tau * f64::from(i % sides) / f64::from(sides), 5.0);
                Point2::new(x, y)
            };
            let side = |i| Segment::line(corner(i), corner(i + 1));
            Section::new(frame, (0..sides).map(side).collect())
        };
        // straight up a corner; out by `out` within the middle one of `chords`
        let rail = |a: f64, chords: u32, out: f64| {
            let points = (0..=chords).map(|i| {
                let r = if i == chords / 2 { 5.0 + out } else { 5.0 };
                let [x, y] = at(a, r);
                [x, y, 10.0 * f64::from(i) / f64::from(chords)]
            });
            let mut knots = vec![0.0];
            knots.extend((0..=chords).map(f64::from));
            knots.push(f64::from(chords));
            let knots = scx_nurbs::KnotVector::new(1, knots).expect("knots");
            NurbsCurve::new(knots, points.collect(), None).expect("a rail")
        };
        let tolerance = Accuracy::new(Length::from_mm(1e-3)).expect("a tolerance");
        let doc = scx_brep::Document::with_resolution(Resolution::default());
        let cost = |sides: u32, chords: u32, out: f64| {
            let rails = [rail(0.0, chords, out), rail(tau / 2.0, chords, out)];
            let crossed = super::crossed(&rails);
            let holds = Holds {
                rails: &crossed,
                within: 1e-3,
                ..Holds::by(super::LoftRules::for_new_loft())
            };
            let sections = [ring(0.0, sides), ring(10.0, sides)];
            let (free, unlimited) = ([LoftEnd::Free; 2], &mut Budget::unlimited());
            let plan = Plan::build(&sections, free, holds, doc, unlimited, &Stop::new());
            let plan = plan.expect("a plan");
            let ask = |budget: &mut Budget, stop: &Stop| {
                let fit = RailFit::Scale;
                super::proved_on(&plan, &rails, &crossed, fit, tolerance, doc, budget, stop)
                    .map(|on| on.is_some())
            };
            let mut all = Budget::new(1 << 40);
            assert_eq!(ask(&mut all, &Stop::new()).expect("asked"), out == 0.0);
            let all = all.used();
            assert!(ask(&mut Budget::new(all), &Stop::new()).is_ok());
            for grant in (0..=16).map(|i| all * i / 17).chain([all - 1]) {
                let short = ask(&mut Budget::new(grant), &Stop::new());
                assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
            }
            let stop = Stop::new();
            stop.set();
            let stopped = ask(&mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(LoftError::Stopped(_))));
            all as f64
        };
        for out in [0.0, 1.0] {
            let one = cost(256, 256, out);
            let (pieces, chords) = (cost(1024, 256, out), cost(256, 1024, out));
            assert!(pieces > 1.5 * one && pieces < 5.0 * one, "{one} {pieces}");
            assert!(chords > 1.5 * one && chords < 5.0 * one, "{one} {chords}");
        }

        let pieces = 4 * super::READ + 1;
        let placed = Placed {
            origin: Point3::ORIGIN,
            a: Vec3::X,
            s: Vec3::Y,
            n: Vec3::Z,
            pieces: (0..pieces)
                .map(|i| Piece::Line {
                    a: Point2::new(i as f64, 0.0),
                    b: Point2::new(i as f64 + 1.0, 0.0),
                })
                .collect(),
        };
        let walk = |halt: usize| {
            let (stop, budget, mut seen) = (Stop::new(), &mut Budget::unlimited(), 0);
            let far = Point3::new(pieces as f64, 1.0, 0.0);
            let got = super::on_section_by(&placed, far, |n| {
                seen += 1;
                if seen == halt {
                    stop.set();
                }
                super::pay(n, budget, &stop)
            });
            (seen, budget.used(), got.map(|(u, ..)| u))
        };
        let (seen, used, got) = walk(usize::MAX);
        assert_eq!((seen, used), (5, pieces as u64));
        assert_eq!(got.expect("found"), pieces as f64);
        let (seen, _, got) = walk(3);
        assert!(matches!(got, Err(LoftError::Stopped(_))) && seen == 3);
    }

    /// The debt for the stations' axis is left out only for sections known to be their own half
    /// turn about one line along the normal, wherever they stand: squares 2 wide whose upper one
    /// is moved 1/4096 across for 1/64 up run sideways, at the origin and 2^35 up, where the
    /// loft's direction read from two near rows is wholly sideways. Unmoved, they are.
    #[test]
    fn squares_moved_across_are_no_half_turn_however_far_out() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let round = [
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
        ];
        for high in [0.0, fmath::powi(2.0, 35)] {
            for (moved, want) in [(1.0 / 4096.0, false), (0.0, true)] {
                let points = round
                    .iter()
                    .flat_map(|&[x, y]| [[x, y, high], [x + moved, y, high + 1.0 / 64.0]])
                    .collect();
                let around = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
                let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let net = Net::new(5, 2, points).unwrap();
                let plain = NurbsSurface::new(around, up, net, None).unwrap();
                assert_eq!(half_turned(&plain, Vec3::Z), want, "{high} {moved}");
                if !want {
                    let d = heading(&plain, &[0.0, 1.0], 0.5, 0).unwrap();
                    assert!(d.x > 0.015, "{high}: {d:?}");
                }
            }
        }
    }

    /// The same for skins with weights, whose rows run where the stored products `w P` put them.
    /// Squares about x = 2^40 + 2^-12 with weights 1 below and 1.5 above: the products round, so the
    /// upper middle stands 1/12288 across from the lower though the points share one line. About
    /// (3, -2) the products are exact, and circles about the origin have opposite products.
    #[test]
    fn a_rational_skin_is_a_half_turn_only_where_its_products_are() {
        use core::f64::consts::FRAC_1_SQRT_2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let round = [
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
        ];
        let up = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let far = fmath::powi(2.0, 40) + fmath::powi(2.0, -12);
        for ([cx, cy], want) in [([far, 0.0], false), ([3.0, -2.0], true)] {
            let points = round
                .iter()
                .flat_map(|&[x, y]| [0.0, 1.0 / 64.0].map(|z| [cx + x, cy + y, z]))
                .collect();
            let around = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
            let weights = Net::new(5, 2, [1.0, 1.5].repeat(5)).unwrap();
            let net = Net::new(5, 2, points).unwrap();
            let plain = NurbsSurface::new(around, up(), net, Some(weights)).unwrap();
            assert_eq!(half_turned(&plain, Vec3::Z), want, "{cx} {cy}");
        }
        let turn = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]];
        let turn = turn
            .into_iter()
            .chain([[-1.0, -1.0], [0.0, -1.0], [1.0, -1.0], [1.0, 0.0]]);
        let points = turn
            .flat_map(|[x, y]| [(10.3, 0.0), (7.1, 5.0)].map(|(r, z)| [r * x, r * y, z]))
            .collect();
        let weights = (0..9)
            .flat_map(|i| [if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 }; 2])
            .collect();
        let around = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let around = KnotVector::new(2, around).unwrap();
        let net = Net::new(9, 2, points).unwrap();
        let weights = Net::new(9, 2, weights).unwrap();
        let plain = NurbsSurface::new(around, up(), net, Some(weights)).unwrap();
        assert!(half_turned(&plain, Vec3::Z));
    }

    /// The closest point's `u` on a section of arcs (a quarter, a half and a three-quarter
    /// turn, each written as conics) lands on the loft's curve at that point, to 1e-12.
    #[test]
    fn a_closest_point_u_is_the_curves_own_parameter() {
        let r = 3.0;
        let arc = |from: f64, sweep: f64| Piece::Arc {
            c: Point2::new(0.0, 0.0),
            r,
            from,
            sweep,
            a: Point2::new(r * fmath::cos(from), r * fmath::sin(from)),
            b: Point2::new(r * fmath::cos(from + sweep), r * fmath::sin(from + sweep)),
        };
        let q = core::f64::consts::FRAC_PI_2;
        let placed = Placed {
            origin: Point3::new(0.0, 0.0, 2.0),
            a: Vec3::X,
            s: Vec3::Y,
            n: Vec3::Z,
            pieces: vec![arc(0.0, q), arc(q, 0.5 * q), arc(1.5 * q, 2.5 * q)],
        };
        let curve = curves(core::slice::from_ref(&placed), None)
            .unwrap()
            .curve(0)
            .unwrap();
        for i in 0..=40 {
            let angle = core::f64::consts::TAU * f64::from(i) / 40.0;
            let p = Point3::new(r * fmath::cos(angle), r * fmath::sin(angle), 2.0);
            let (u, on, d) = on_section(&placed, p);
            assert!(d < 1e-12 && on.distance(p) < 1e-12, "{i}: {d}");
            let at = point_at(&curve, u).unwrap();
            assert!(at.distance(p) < 1e-12, "{i}: u {u} is {}", at.distance(p));
        }
    }

    /// The same on a section of half an ellipse and a cubic back (the loft's curve then of
    /// degree 3, the ellipse's conic spans raised): the closest point's `u` is the curve's
    /// parameter at that point, to 1e-9.
    #[test]
    fn a_closest_point_u_on_free_pieces_is_the_curves_own_parameter() {
        use super::super::free::Free;
        let e = Free::Ellipse {
            c: Point2::new(0.0, 0.0),
            u: scx_num::vector2d::Vec2::new(3.0, 0.0),
            v: scx_num::vector2d::Vec2::new(0.0, 1.5),
            from: 0.0,
            sweep: core::f64::consts::PI,
        };
        let k = Free::cubic([
            Point2::new(-3.0, 0.0),
            Point2::new(-2.0, -2.0),
            Point2::new(2.0, -2.0),
            Point2::new(3.0, 0.0),
        ]);
        let (a, b) = (Point2::new(3.0, 0.0), Point2::new(-3.0, 0.0));
        let placed = Placed {
            origin: Point3::new(0.0, 0.0, 2.0),
            a: Vec3::X,
            s: Vec3::Y,
            n: Vec3::Z,
            pieces: vec![Piece::free(e, a, b), Piece::free(k, b, a)],
        };
        let curve = curves(core::slice::from_ref(&placed), None)
            .unwrap()
            .curve(0)
            .unwrap();
        for f in [e, k] {
            for i in 0..=20 {
                let q = f.point(f64::from(i) / 20.0);
                let p = Point3::new(q.x, q.y, 2.0);
                let (u, on, d) = on_section(&placed, p);
                assert!(d < 1e-9 && on.distance(p) < 1e-9, "{i}: {d}");
                let at = point_at(&curve, u).unwrap();
                assert!(at.distance(p) < 1e-9, "{i}: u {u} is {}", at.distance(p));
            }
        }
    }

    /// The same on a hyperbola arc closed by its chord, at degree 2 (one conic span) and with
    /// a cubic beside it (the span raised): the closest point's `u` is the curve's parameter.
    #[test]
    fn a_closest_point_u_on_a_hyperbola_is_the_curves_own_parameter() {
        use super::super::free::Free;
        let seg = Segment::rational(
            Point2::new(2.0, 0.0),
            Point2::new(0.0, 2.0),
            Point2::new(-2.0, 0.0),
            2.0,
        )
        .unwrap();
        let h = Free::of(&seg).unwrap();
        let (a, b) = (Point2::new(2.0, 0.0), Point2::new(-2.0, 0.0));
        let k = Free::cubic([b, Point2::new(-1.0, -1.0), Point2::new(1.0, -1.0), a]);
        let line = Piece::Line { a: b, b: a };
        for back in [line, Piece::free(k, b, a)] {
            let placed = Placed {
                origin: Point3::new(0.0, 0.0, 2.0),
                a: Vec3::X,
                s: Vec3::Y,
                n: Vec3::Z,
                pieces: vec![Piece::free(h, a, b), back],
            };
            let curve = curves(core::slice::from_ref(&placed), None)
                .unwrap()
                .curve(0)
                .unwrap();
            for i in 0..=20 {
                let q = h.point(f64::from(i) / 20.0);
                let p = Point3::new(q.x, q.y, 2.0);
                let (u, on, d) = on_section(&placed, p);
                assert!(d < 1e-9 && on.distance(p) < 1e-9, "{i}: {d}");
                let at = point_at(&curve, u).unwrap();
                assert!(at.distance(p) < 1e-9, "{i}: u {u} is {}", at.distance(p));
            }
        }
    }

    /// A plane's normal `x × y`, the plane through the axes `x` and `y`.
    fn facing(x: Vec3, y: Vec3) -> Option<Vec3> {
        Some(x.cross(y)).filter(|n| n.length() > 0.0)
    }

    /// The faced normals of `planes` with the loft's direction `d(k)` at section `k`.
    fn normals(planes: &[Option<Vec3>], d: impl Fn(usize) -> Vec3) -> Vec<Vec3> {
        section_normals(planes, |k| Ok(d(k))).unwrap()
    }

    fn same(a: Vec3, b: Vec3) -> bool {
        (a - b).length() < 1e-12
    }

    /// The pin's `section_normals_face_along_the_loft_and_turn_the_short_way` (SolidCraft
    /// #12032): a keel on an upright plane and a sheer on a level one, at 90 degrees, face along
    /// the loft whichever way the keel's plane faces; sections within 60 degrees turn the short
    /// way, even where the loft's direction reverses; a first section along the loft takes its
    /// facing from the next section the loft decides. The pin's case of a loft with no
    /// direction at the first section is [`super::direction_at`]'s, before the facings are read
    /// (`rails_carry_a_dish_whose_middle_starts_level`).
    #[test]
    fn section_normals_face_along_the_loft_and_turn_the_short_way() {
        let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
        let up_and_over = |_| Vec3::new(0.1, 0.6, 0.8);
        let level = facing(x, y);
        for keel in [facing(x, z), facing(z, x)] {
            let n = normals(&[keel, level], up_and_over);
            assert!(same(n[0], y) && same(n[1], z), "{n:?}");
        }
        // Three level sections, the loft rising to the second and falling to the third.
        let n = normals(
            &[level, facing(y, x), level],
            |k| if k == 0 { z } else { -z },
        );
        assert!(n.iter().all(|m| same(*m, n[0])), "{n:?}");
        // A first section along the loft (straight up), then one tilted 20 degrees from level.
        let (c, s) = (
            fmath::cos(20f64.to_radians()),
            fmath::sin(20f64.to_radians()),
        );
        let tilted = facing(x, Vec3::new(0.0, c, s));
        for first in [facing(x, z), facing(z, x)] {
            let n = normals(&[first, tilted], |_| z);
            assert!(n[0].dot(n[1]) > 0.0 && n[1].dot(z) > 0.0, "{n:?}");
        }
        // No loft direction at the first section.
        for first in [facing(x, z), facing(z, x)] {
            let none = LoftError::Refused(LoftRefusal::Shrinks { span: 0 });
            let n = section_normals(&[first, tilted], |k| match k {
                0 => Err(none),
                _ => Ok(Vec3::new(0.0, 0.6, 0.8)),
            });
            assert_eq!(n, Err(none));
        }
    }

    /// PF2724: two planes square to each other face along the loft whatever the sign of the
    /// residue in the second's normal, where turning it to the side of the first took the
    /// residue's sign. A first section along the loft and square to its neighbour (both to
    /// the pin's `1e-3`) has no facing to take: refused, not faced by a residue.
    #[test]
    fn square_sections_face_along_the_loft_not_by_a_residue() {
        let (x, z) = (Vec3::X, Vec3::Z);
        let d = Vec3::new(1.0, 0.0, 1.0);
        for r in [-6.123_233_995_736_766e-17, 0.0, 6.123_233_995_736_766e-17] {
            for far in [Vec3::new(1.0, 0.0, r), Vec3::new(-1.0, 0.0, -r)] {
                let n = normals(&[Some(z), Some(far)], |_| d);
                assert!(same(n[0], z) && n[1].dot(x) > 0.999, "{r}: {n:?}");
            }
        }
        // Both along the loft (y), square to each other.
        let undecided = section_normals(&[Some(z), Some(x)], |_| Ok(Vec3::Y));
        assert!(
            matches!(
                undecided,
                Err(LoftError::Refused(LoftRefusal::Turning { span: 0 }))
            ),
            "{undecided:?}"
        );
    }

    /// Two points that meet on every round: each meeting is paid for before it is listed, so a grant
    /// one short and a stop set half way end the listing there.
    #[test]
    fn meetings_are_paid_for_as_they_are_listed() {
        let guided = [(0.5, 4000.0), (0.0, 0.0)];
        let list = |grant: u64, halt: Option<u64>| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let met = super::guided_meet(&guided, Some(4.0), &mut || {
                if halt == Some(budget.used()) {
                    stop.set();
                }
                super::pay(1, &mut budget, &stop)
            });
            (met.map(|m| m.len()), budget.used())
        };
        let (met, all) = list(u64::MAX, None);
        assert_eq!(met.expect("listed"), 1000);
        assert_eq!(list(all, None).0.expect("listed"), 1000);
        assert!(matches!(
            list(all - 1, None).0,
            Err(LoftError::Exhausted(_))
        ));
        let (met, used) = list(u64::MAX, Some(all / 2));
        assert!(matches!(met, Err(LoftError::Stopped(_))));
        assert_eq!(used, all / 2 + 1);
    }

    /// Every order of `0..n`.
    fn orders(n: usize) -> Vec<Vec<usize>> {
        if n == 0 {
            return vec![Vec::new()];
        }
        let mut out = Vec::new();
        for o in orders(n - 1) {
            for at in 0..=o.len() {
                let mut p = o.clone();
                p.insert(at, n - 1);
                out.push(p);
            }
        }
        out
    }

    fn one(t: Turns) -> Vec<f64> {
        match t {
            Turns::One(d) => d,
            other => panic!("{other:?}"),
        }
    }

    // PF5446 (the reviewer's square, n = 4): A leaves 0 for 1.5, B stays at 1. A's shorter
    // way, +1.5, passes B; the turn keeping the order sends A the long way, -2.5, B staying,
    // for either order of the two.
    #[test]
    fn rails_turn_together_whatever_order_they_are_given_in() {
        assert_eq!(one(turns(&[(0.0, 1.5), (1.0, 1.0)], &[], 4.0)), [-2.5, 0.0]);
        assert_eq!(one(turns(&[(1.0, 1.0), (0.0, 1.5)], &[], 4.0)), [0.0, -2.5]);
        // Four rails on a loop of 16, one crossing the seam backwards, two the other way: every
        // order gives each rail the same travel, and the rails never pass one another.
        let ends = [(0.5, 15.2), (4.0, 3.0), (7.5, 9.0), (12.0, 13.0)];
        let want = one(turns(&ends, &[], 16.0));
        for o in orders(4) {
            let given: Vec<(f64, f64)> = o.iter().map(|&r| ends[r]).collect();
            let got = one(turns(&given, &[], 16.0));
            for (k, &r) in o.iter().enumerate() {
                assert!(
                    (got[k] - want[r]).abs() < 1e-12,
                    "{o:?}: {got:?} vs {want:?}"
                );
            }
        }
        for (&(u0, u1), &d) in ends.iter().zip(&want) {
            assert!(
                ((u0 + d) - u1)
                    .rem_euclid(16.0)
                    .min((u1 - u0 - d).rem_euclid(16.0))
                    < 1e-12
            );
        }
        for (r, &(a0, _)) in ends.iter().enumerate() {
            for (s, &(b0, _)) in ends.iter().enumerate().skip(r + 1) {
                for f in (1..100).map(|i| f64::from(i) / 100.0) {
                    let gap = (b0 + f * want[s] - a0 - f * want[r]).rem_euclid(16.0);
                    assert!(gap > 1e-9 && gap < 16.0 - 1e-9, "{r} {s} at {f}");
                }
            }
        }
    }

    // Rails whose shorter ways keep their order keep them (the pin's `interpolate_g`),
    // across the seam too; a seam moved at either end moves every arrival or departure alike
    // and leaves where the rails go unchanged.
    #[test]
    fn rails_keeping_their_order_the_short_way_go_the_short_way() {
        let ends = [(0.2, 3.8), (1.0, 1.3), (2.5, 2.2)];
        let short: Vec<f64> = ends.iter().map(|&(a, b)| around(a, b, 4.0)).collect();
        let got = one(turns(&ends, &[], 4.0));
        assert!(
            got.iter().zip(&short).all(|(g, s)| (g - s).abs() < 1e-12),
            "{got:?}"
        );
        let want = one(turns(&[(0.0, 1.5), (1.0, 1.0)], &[], 4.0));
        for (a, b) in [(0.7, 0.0), (0.0, 2.3), (3.1, 1.9)] {
            let got = one(turns(&[(a, 1.5 + b), (1.0 + a, 1.0 + b)], &[], 4.0));
            for (g, w) in got.iter().zip(&want) {
                let k = (g - w - (b - a)) / 4.0;
                assert!((k - k.round()).abs() < 1e-12, "{a} {b}: {got:?}");
            }
            assert!((got[0] - got[1] - (want[0] - want[1])).abs() < 1e-12);
        }
    }

    // Rails arriving in another order (two swapping places), or meeting at an end, are left
    // to go the shorter way, for the skin to build them meeting (one point asked for there)
    // or the warp to refuse the station they fold; one rail of those half a loop on has no
    // shorter way, nor has one keeping its order alone half a loop on (two turns tie).
    #[test]
    fn rails_swapping_places_or_half_a_loop_on_are_not_turned_together() {
        let swap = [(0.0, 1.0), (1.0, 0.0), (2.0, 2.0), (3.0, 3.0)];
        assert_eq!(
            turns(&swap, &[], 4.0),
            Turns::Crossed(vec![1.0, -1.0, 0.0, 0.0])
        );
        assert_eq!(
            turns(&[(0.0, 1.0), (2.0, 1.0)], &[], 4.0),
            Turns::Crossed(vec![1.0, -1.0])
        );
        // Two swapping, a third half a loop on (3.5 to 1.5): whichever seam the loop has.
        for seam in [0.0, 0.5, 1.0, 3.25] {
            let at = |u: f64| (u + seam).rem_euclid(4.0);
            let ends = |late: f64| {
                [
                    (at(0.0), at(1.0)),
                    (at(1.0), at(0.0)),
                    (at(2.0), at(2.0)),
                    (at(3.5), at(1.5) + late),
                ]
            };
            assert_eq!(turns(&ends(0.0), &[], 4.0), Turns::Half(3), "{seam}");
            // ... and within the slack of where it meets the sections; past it, the shorter way.
            let slack = [0.0, 0.0, 0.0, 2e-7];
            assert_eq!(turns(&ends(1e-7), &slack, 4.0), Turns::Half(3), "{seam}");
            match turns(&ends(1e-7), &[], 4.0) {
                Turns::Crossed(d) => assert!((d[3] + 2.0 - 1e-7).abs() < 1e-12, "{seam}: {d:?}"),
                other => panic!("{seam}: {other:?}"),
            }
        }
        assert_eq!(
            turns(&[(0.0, 2.0)], &[], 4.0),
            Turns::Tie(vec![-2.0], vec![2.0])
        );
        assert_eq!(turns(&[], &[], 4.0), Turns::One(Vec::new()));
    }

    // t2's counterexample (PF5446 review, n = 4): the rounded sum of the travels in one order
    // of the rails read as a tie and in another as one turn. The cost's step is now read
    // exactly on the rails sorted round the loop: one turn, the same in every order and with
    // every seam (a unique near-tie, 1.2e-8 of a piece from the tie).
    #[test]
    fn a_near_tie_is_one_turn_in_every_order_and_seam() {
        let ends = [(0.0, 0.56), (1.0, 3.89), (2.0, 0.549_999_987_999_999_7)];
        let want = one(turns(&ends, &[], 4.0));
        for (w, d) in want.iter().zip([0.56, 2.89, 2.549_999_987_999_999_7]) {
            assert!((w - d).abs() < 1e-12, "{want:?}");
        }
        for o in orders(3) {
            for seam in [0.0, 0.25, 1.0, 3.5] {
                let given: Vec<(f64, f64)> = o
                    .iter()
                    .filter_map(|&r| ends.get(r))
                    .map(|&(a, b)| ((a + seam).rem_euclid(4.0), (b + seam).rem_euclid(4.0)))
                    .collect();
                let got = one(turns(&given, &[], 4.0));
                for (k, &r) in o.iter().enumerate() {
                    assert!((got[k] - want[r]).abs() < 1e-9, "{o:?} {seam}: {got:?}");
                }
            }
        }
        // Within a slack of where the rails meet the sections that covers the gap, undecided.
        assert!(matches!(
            turns(&ends, &[1e-8, 1e-8, 1e-8], 4.0),
            Turns::Tie(..)
        ));
    }

    // A tie need not be a rail half a loop on: (0 -> 1.5, 2 -> 0.5) on four pieces moves the
    // rails 1.5 and 2.5 one way or 2.5 and 1.5 the other, each costing 8.5. Every order and
    // every cyclic shift of the loop ties; one a little off the tie is one turn.
    #[test]
    fn a_tie_of_unequal_travels_is_a_tie_in_every_order_and_shift() {
        for shift in [0.0, 0.5, 1.0, 1.75, 3.0] {
            let at = |u: f64| (u + shift).rem_euclid(4.0);
            let ends = [(at(0.0), at(1.5)), (at(2.0), at(0.5))];
            for given in [ends, [ends[1], ends[0]]] {
                match turns(&given, &[], 4.0) {
                    Turns::Tie(a, b) => {
                        let cost = |d: &[f64]| d.iter().map(|x| x * x).sum::<f64>();
                        assert!((cost(&a) - 8.5).abs() < 1e-12, "{shift}: {a:?}");
                        assert!((cost(&b) - 8.5).abs() < 1e-12, "{shift}: {b:?}");
                    }
                    other => panic!("{shift}: {other:?}"),
                }
            }
            let off = [(at(0.0), at(1.5 - 1e-6)), (at(2.0), at(0.5))];
            let d = one(turns(&off, &[], 4.0));
            assert!(d.iter().all(|&x| x > 0.0), "{shift}: {d:?}");
        }
    }
}
