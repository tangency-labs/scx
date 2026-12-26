// Written for solidcorex. Apache-2.0.
//! The sampled arm of the decision site [`DecisionSite::BandSectionSolve`] (row `PF3746`):
//! the band check's sections read as the pin reads them. The blend is built once for the
//! edge (the trace's first station at its middle, or at the station nearest it that has one,
//! read as the Prove arm reads its stations: [`blend_of`]), and each station's section is the
//! pin's `f64` section solve on it, `ball_section_at` (the edge's point dropped on each
//! support, support 1's carried from support 0's as the pin's solver loads them, Newton from
//! there, and again from the last section's contacts where that finds none: `solve`, row
//! `PF3837`). Where the section found takes all of the part between its rails, it is
//! solved again from the section before alone and the one nearer the edge's point judged (the
//! pin's `keeps_material_nearest`, T-4812). Each function takes the arm's licence, so none can
//! be called from the Prove arm.
//!
//!
//! It also holds the sampled arm of the decision site [`DecisionSite::PointClass`] (row
//! `PF3769`): the band check with each section's middle classified as the pin classifies it,
//! by its ray fire ([`scx_bodyq::classify_point_sampled`]). The judgement holds each arm's
//! licence ([`Judge`]'s `licence` and `solve`), so a Prove arm cannot reach either sampled
//! reading.
//!
//! [`DecisionSite::BandSectionSolve`]: scx_num::cert::DecisionSite::BandSectionSolve
//! [`DecisionSite::PointClass`]: scx_num::cert::DecisionSite::PointClass
//! [`Judge`]: super::Judge

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_surface::SurfaceError;
use scx_surface::blend::{Blend, FeetNear, Section, Size as DefSize};

use super::{Ball, Judge, Station, foot_past_a_pole, judge, sections_read, shrunk};
use crate::trace::SETTLED;
use crate::{BlendAsk, InsertError, PlanError, Size, TraceError};

/// [`super::cuts_the_part`]'s sampled arm: the judgement with the sections of this module.
///
/// # Errors
///
/// As [`super::cuts_the_part`].
pub(super) fn cuts_the_part(
    licence: &Licence<'_>,
    class: Option<&Licence<'_>>,
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Unproved<Option<InsertError>>, InsertError> {
    judge(body, asks, cx, (class, Some(licence))).map(|cut| licence.unproved(cut))
}

/// [`super::cuts_the_part`]'s sampled arm of [`DecisionSite::PointClass`]: the judgement
/// with the middles classified by the pin's ray fire, its sections read at
/// [`DecisionSite::BandSectionSolve`] as either arm of that site reads them.
///
/// [`DecisionSite::PointClass`]: scx_num::cert::DecisionSite::PointClass
/// [`DecisionSite::BandSectionSolve`]: scx_num::cert::DecisionSite::BandSectionSolve
///
/// # Errors
///
/// As [`super::cuts_the_part`].
pub(super) fn classified(
    licence: &Licence<'_>,
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Unproved<Option<InsertError>>, InsertError> {
    sections_read(body, asks, cx, Some(licence)).map(|cut| licence.unproved(cut))
}

/// A blend with the faces of its feet and the feet's parameters at the station it was found
/// at (the edge's middle, or the station nearest it with a section: [`blend_of`]).
pub(super) type Built = (Blend, [scx_brep::FaceId; 2], [Point2; 2]);

/// The blend of the ball of `size` on edge `e` (a link of the chain `chain`), with the faces
/// of its feet and the feet's parameters where it was found: the trace's first station at the
/// edge's middle, or where the trace finds none there, at the station of `stations` nearest
/// the middle that has one, each read without its proof as the Prove arm reads its stations
/// ([`crate::trace::blends_along`], row `PF3811`). The pin's solver holds the blend whatever
/// station a section is found at, so an edge the Prove arm finds a section on is judged
/// whether or not its middle has one. `None` where the trace finds none at any station (no
/// station judged, as the Prove arm judges none: the pin's solver finds no section where the
/// trace finds no blend).
fn blend_of(
    _licence: &Licence<'_>,
    j: &mut Judge<'_, '_, '_>,
    chain: &[EdgeId],
    e: EdgeId,
    (size, section): (&Size, Section),
    stations: &[Station],
    budget: &mut Budget,
) -> Result<Option<Built>, InsertError> {
    // the middle first, then the stations outward from it (the stations are equal steps
    // of the edge, so the middle lies halfway between the two central ones)
    let half = (stations.len() as f64 - 1.0) / 2.0;
    let mut order: Vec<(f64, f64)> = stations
        .iter()
        .enumerate()
        .filter(|(_, s)| s.plane.is_some())
        .map(|(k, s)| ((k as f64 - half).abs(), s.t))
        .collect();
    // a stable sort: of two stations as near the middle, the earlier first
    order.sort_by(|a, b| a.0.total_cmp(&b.0));
    let asked: Vec<Option<f64>> = std::iter::once(None)
        .chain(order.iter().map(|&(_, t)| Some(t)))
        .collect();
    // perf: an edge with no section at its middle traces stations outward until one is found,
    // at most the Prove arm's one trace per station (before row PF3746 slice 2 it traced
    // only the middle and judged nothing)
    let mut first = None;
    let read = crate::trace::blends_along(
        j.body,
        chain,
        e,
        size,
        section,
        j.tolerance,
        &asked,
        budget,
        j.stop,
        &j.rims,
        |c| match c {
            crate::trace::At::Contact(c) => {
                first = Some(c);
                false
            }
            crate::trace::At::None | crate::trace::At::Unsolved => true,
        },
    );
    if !j.read(read)? {
        return Ok(None);
    }
    Ok(first.map(|c| (c.blend, c.section.faces, c.section.near.uv)))
}

/// The pin's section solve at `t` on `blend` (its `ball_section_solved` and `solve_section`,
/// row `PF3837`): Newton started at [`seeds`]' contacts (the drops started at `near`'s), and
/// where a drop fails or Newton finds no section from them, started again at the section
/// before's, `previous` (the pin's second plane solve, from its `guess`, which it has only
/// once a section is found). `None` where neither finds one, or Newton leaves more than
/// [`SETTLED`] of the tolerance of its system (not judged). A section only the second solve
/// finds after the first found none is the pin's retry, noted on the judgement ([`Judge`]'s
/// `retried`, owed as `PinRetry`, RD93).
///
/// # Errors
///
/// The budget's and the stop's.
fn solve(
    licence: &Licence<'_>,
    j: &mut Judge<'_, '_, '_>,
    (blend, e): (&Blend, EdgeId),
    t: f64,
    (near, previous): ([Point2; 2], Option<[Point2; 2]>),
    budget: &mut Budget,
) -> Result<Option<FeetNear>, InsertError> {
    let tol = j.tolerance.mm();
    let settled = |seed| {
        blend
            .feet_settled_from(t, seed)
            .ok()
            .filter(|n: &FeetNear| n.residual <= SETTLED * tol)
    };
    let seeded = seeds(licence, blend, t, near, budget, j.stop).map_err(|cause| match cause {
        TraceError::Exhausted(x) => InsertError::Exhausted(x),
        TraceError::Stopped => InsertError::Stopped,
        cause => InsertError::Plan(PlanError::Read { edge: e, cause }),
    })?;
    if let Some(n) = seeded.and_then(settled) {
        return Ok(Some(n));
    }
    let Some(previous) = previous else {
        return Ok(None);
    };
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let again = settled(previous);
    // sampled (PinRetry, RD93): the pin's second plane solve, from the section before, where
    // the one from the dropped seeds finds none. Proof owed: the section at `t` proved unique
    // in the band's reach, so that one solve decides it. Pin method:
    // solidcore::blend::fillet_executive::session::ball_regular::solve_section
    j.retried |= seeded.is_some() && again.is_some();
    Ok(again)
}

/// Newton's start for the pin's section at `t` on `blend` (its `seed_guesses`, then its
/// solver's `LoadInitialValues`, row `PF3837`): the edge's point there dropped on each
/// support (Newton's drop started at `near`'s contact), then on support 1 the foot of the
/// centre of the ball standing on support 0's contact where it lies within the two offsets
/// ([`carried`]). The pin's plane solve loads its first rail's guess alone and carries that
/// rail's offset point onto the other's offset surface. `None` where a drop finds no foot:
/// the pin then solves from its guess alone.
///
/// # Errors
///
/// The budget's and the stop's.
fn seeds(
    licence: &Licence<'_>,
    blend: &Blend,
    t: f64,
    near: [Point2; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, TraceError> {
    let p = blend.spine().point(t);
    let mut seed = near;
    for (s, slot) in blend.supports().iter().zip(&mut seed) {
        budget.charge(1)?;
        match s.surface().invert(p, Some(*slot), None, budget, stop) {
            Ok(f) => *slot = f.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
            Err(_) => return Ok(None),
        }
    }
    let [first, dropped] = seed;
    let second = carried(licence, blend, first, dropped, budget, stop)?.unwrap_or(dropped);
    Ok(Some([first, second]))
}

/// The pin's `constant_radius_load_initial_values` for a ball: support 1's contact of the
/// ball standing on support 0 at `uv`, the foot on support 1 of the ball's centre (Newton's
/// drop started at `guess`), kept where it lies nearer the centre than the two offsets
/// together. `None` for a size with no offsets of its own, a contact with no normal, or a
/// drop that finds no foot, one on the support's far side from the edge (row `PF6158`), or one
/// that lies farther.
///
/// # Errors
///
/// The budget's and the stop's.
fn carried(
    _licence: &Licence<'_>,
    blend: &Blend,
    uv: Point2,
    guess: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, TraceError> {
    let [r0, r1] = match blend.size() {
        DefSize::Constant(l) => [l.mm(); 2],
        DefSize::Offsets([a, b]) => [a.mm(), b.mm()],
        // the pin's chord width solves as a ball of the width's half-diagonal
        DefSize::ChordWidth(l) => [l.mm() * core::f64::consts::FRAC_1_SQRT_2; 2],
        _ => return Ok(None),
    };
    let [s0, s1] = blend.supports();
    let Some(n) = s0.surface().normal(uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let centre = s0.surface().point(uv) + n.as_vec() * (s0.side().sign() * r0);
    budget.charge(1)?;
    let foot = match s1.surface().invert(centre, Some(guess), None, budget, stop) {
        Ok(f) => f.foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
        Err(_) => return Ok(None),
    };
    // past the support's centre of curvature the foot nearest the centre lies on the
    // support's far side, its normal turned back against the one at the edge (a small round's
    // cylinder, the ball's centre past its axis): the seed of another ball, one across the
    // support from the edge, so the edge's own foot stays the guess (row `PF6158`)
    let normal = |uv| s1.surface().normal(uv, [Approach::Above; 2]);
    if let (Some(at_edge), Some(there)) = (normal(guess), normal(foot))
        && at_edge.as_vec().dot(there.as_vec()) < 0.0
    {
        return Ok(None);
    }
    let reach = (s1.surface().point(foot) - centre).length();
    Ok((reach < r0.abs() + r1.abs()).then_some(foot))
}

/// The pin's `ball_section_from`: the section at `t` solved from `near` alone.
fn solve_from(
    _licence: &Licence<'_>,
    j: &Judge<'_, '_, '_>,
    blend: &Blend,
    t: f64,
    near: [Point2; 2],
) -> Option<FeetNear> {
    blend
        .feet_from(t, near)
        .ok()
        .filter(|n| n.residual <= SETTLED * j.tolerance.mm())
}

/// Whether material is kept behind the section at station `s` on `blend` (the pin's
/// `keeps_material_nearest`): the section solved with the guess `near` (the section before,
/// or `fallback` where there is none); where it takes all of the part and a section before
/// it was found, the section solved from that alone, and of the two the one whose centre lies
/// nearer the edge's point judged. `None` where no section is found (not judged); `near`
/// becomes the section judged.
#[allow(clippy::too_many_arguments)] // the station, its blend and guesses, the judgement's
fn keeps_nearest(
    licence: &Licence<'_>,
    j: &mut Judge<'_, '_, '_>,
    (blend, faces, e): (&Blend, [scx_brep::FaceId; 2], EdgeId),
    s: &mut Station,
    near: &mut Option<[Point2; 2]>,
    fallback: [Point2; 2],
    chord: bool,
    budget: &mut Budget,
) -> Result<Option<bool>, InsertError> {
    let Some((at, _)) = s.plane else {
        return Ok(None);
    };
    let previous = *near;
    let Some(first) = solve(
        licence,
        j,
        (blend, e),
        s.t,
        (previous.unwrap_or(fallback), previous),
        budget,
    )?
    else {
        return Ok(None);
    };
    let held = matches!(blend.size(), DefSize::Chords(_));
    let ball = |n: &FeetNear| Ball::read(faces, n, held, at);
    let mut judged = ball(&first);
    *near = Some(first.uv);
    // row PF2688: a foot past a pole of its surface is another root, not judged
    if foot_past_a_pole(j.body, &judged) {
        return Ok(None);
    }
    let mut keeps = j.keeps(s, &judged, chord, budget)?;
    if !keeps
        && let Some(previous) = previous
        && let Some(other) = solve_from(licence, j, blend, s.t, previous)
        && at.distance(ball(&other).centre) < at.distance(judged.centre)
        && !foot_past_a_pole(j.body, &ball(&other))
    {
        judged = ball(&other);
        *near = Some(other.uv);
        keeps = j.keeps(s, &judged, chord, budget)?;
    }
    s.reach = at.distance(judged.centre);
    Ok(Some(keeps))
}

/// The sections of `stations` along edge `e` (a link of the chain `chain`) of the ask
/// `(size, section)`, judged ([`Judge::sections`]'s sampled arm). A station whose section the
/// pin's solve does not find on the edge's blend is not judged, and the judgement then owes
/// `BandCutSections`. The blend they were solved on, `None` where the trace finds no ball at
/// any station (none judged, nothing owed, as the Prove arm).
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn sections(
    licence: &Licence<'_>,
    j: &mut Judge<'_, '_, '_>,
    chain: &[EdgeId],
    e: EdgeId,
    ask: (&Size, Section),
    stations: &mut [Station],
    budget: &mut Budget,
) -> Result<Option<Built>, InsertError> {
    // no station judged where the trace finds no ball at any of them: as the Prove arm,
    // which skips a station with no ball there (a ball standing still, one that collapses on
    // a face) and owes nothing for it; a trace that refuses has marked the judgement
    // unjudged already ([`Judge::along`])
    let Some((blend, faces, seed)) = blend_of(licence, j, chain, e, ask, stations, budget)? else {
        return Ok(None);
    };
    let chord = ask.1 == Section::Chord;
    let mut near = None;
    for s in stations {
        if s.plane.is_none() {
            continue;
        }
        let pair = (&blend, faces, e);
        match keeps_nearest(licence, j, pair, s, &mut near, seed, chord, budget)? {
            Some(keeps) => {
                s.keeps = Some(keeps);
                s.near = near;
            }
            None => j.unjudged = true,
        }
    }
    Ok(Some((blend, faces, seed)))
}

/// Whether the section of the size times `f` at `station` of edge `e` is found and keeps
/// material ([`Judge::keeps_at`]'s sampled arm): on the edge's blend `built` remade at that
/// size (the pin's `set_ball_radius` on its solver), the guess the station's section as
/// last judged (the pin's `nears`), which becomes this one. Not kept where the blend takes no
/// such size.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn keeps_at(
    licence: &Licence<'_>,
    j: &mut Judge<'_, '_, '_>,
    (blend, faces, seed): &Built,
    e: EdgeId,
    f: f64,
    station: &mut Station,
    budget: &mut Budget,
) -> Result<bool, InsertError> {
    let section = blend.section();
    let Some(blend) = shrunk(blend, f) else {
        return Ok(false);
    };
    let (faces, seed) = (*faces, *seed);
    let chord = section == Section::Chord;
    let mut near = station.near;
    let reach = station.reach;
    let pair = (&blend, faces, e);
    let keeps = keeps_nearest(licence, j, pair, station, &mut near, seed, chord, budget)?;
    // the station's own section's reach stays the one judged at the blend's size
    station.reach = reach;
    station.near = near;
    Ok(keeps == Some(true))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{DecisionSite, Licence, Proofs};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::{Blend, Section, Side, Size, Support};
    use scx_surface::{Plane, Surface};

    use super::{carried, seeds};

    /// `f` run as the Sample arm of the band check's section site, with its licence.
    fn sampled<T>(f: impl for<'f> FnOnce(&Licence<'f>) -> T) -> T {
        let d = Proofs::Sample.fork_decision(
            DecisionSite::BandSectionSolve,
            &mut 0_u8,
            (),
            |_, ()| -> Result<_, core::convert::Infallible> { unreachable!("Sample runs its arm") },
            |_, licence, ()| Ok(licence.unproved(f(licence))),
        );
        let d = d.unwrap_or_else(|e| match e {});
        assert!(d.is_sampled());
        d.settle_with(|_| {})
    }

    /// The square wedge between the floor `z = 0` and the wall `y = 0` along the x axis, a
    /// ball of radius `r` in `y, z > 0`: its centre `(t, r, r)`, its contacts `(t, r)` on each
    /// (the wall's parameters are `(x, z)`).
    fn wedge(r: f64) -> Blend {
        let o = Point3::ORIGIN;
        let x = Vec3::new(1.0, 0.0, 0.0);
        let floor = Surface::Plane(Plane::new(
            Frame::new(o, Vec3::new(0.0, 0.0, 1.0), x).unwrap(),
        ));
        let wall = Surface::Plane(Plane::new(
            Frame::new(o, Vec3::new(0.0, -1.0, 0.0), x).unwrap(),
        ));
        let edge = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        Blend::new(
            [
                Support::new(Arc::new(floor), Side::Front, edge.clone()),
                Support::new(Arc::new(wall), Side::Back, edge),
            ],
            Curve::Line(Line::new(o, x).unwrap()),
            Size::Constant(Length::from_mm(r)),
            Section::Circle,
        )
        .unwrap()
    }

    /// Row `PF3837` (the pin's `constant_radius_load_initial_values`): the ball standing on
    /// the floor's contact puts its centre `r` above it, and the wall's foot of that centre is
    /// the wall's contact; a floor point farther out than the two radii carries nothing.
    #[test]
    fn the_carried_contact_is_the_balls_foot_on_the_other_support() {
        let b = wedge(1.5);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let far = Point2::new(-7.0, 9.0);
        let on = sampled(|l| carried(l, &b, Point2::new(2.0, 1.5), far, &mut budget, &stop));
        let on = on.unwrap().unwrap();
        assert!((on - Point2::new(2.0, 1.5)).length() < 1e-12, "{on:?}");
        // the centre (2, 5, 1.5) lies 5 off the wall, past the two radii (3)
        let off = sampled(|l| carried(l, &b, Point2::new(2.0, 5.0), far, &mut budget, &stop));
        let off = off.unwrap();
        assert_eq!(off, None);
    }

    /// Row `PF3837` (the pin's `seed_guesses` then `LoadInitialValues`): the edge's point drops
    /// to the edge on the floor, and the wall's seed is carried from there, the foot of the
    /// centre `r` above the edge, not the edge's own point dropped on the wall.
    #[test]
    fn the_seeds_drop_on_the_first_support_and_carry_onto_the_second() {
        let b = wedge(1.5);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let near = [Point2::new(0.0, 4.0), Point2::new(0.0, 4.0)];
        let seeded = sampled(|l| seeds(l, &b, 3.0, near, &mut budget, &stop));
        let [s0, s1] = seeded.unwrap().unwrap();
        assert!((s0 - Point2::new(3.0, 0.0)).length() < 1e-12, "{s0:?}");
        assert!((s1 - Point2::new(3.0, 1.5)).length() < 1e-12, "{s1:?}");
    }
}
