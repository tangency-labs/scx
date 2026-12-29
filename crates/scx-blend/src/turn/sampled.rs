// Written for solidcorex. Apache-2.0.
//! The sampled arms of [`DecisionSite::MitreTrace`] (row PF3747, research 105 §3): a net turn
//! mitre's rib where the intersector's branch is not certified to the tolerance, traced
//! between the side point and the shared rails' crossing (row PF4442); and of
//! [`DecisionSite::StepRailMeet`] (row PF3833): a stepped mitre's rail meeting its kept face
//! by the pin's seeds and Newton; and of [`DecisionSite::MitreTwoPointTrace`] (row PF4352): a
//! net turn mitre's rib traced between its ends as the pin's two-point intersection traces it;
//! and of [`DecisionSite::SideCutTwoPoint`] (row PF4526): a side-face turn's cut traced between
//! its two given ends as the pin's two-point intersection traces it with an end point; and of
//! [`DecisionSite::TwoPointDirect`] (row PF4656): a turn mitre found by the pin's route. Every
//! function takes the fork's licence (research 105 §3.1, R4).
//!
//! [`DecisionSite::MitreTrace`]: scx_num::cert::DecisionSite::MitreTrace
//! [`DecisionSite::StepRailMeet`]: scx_num::cert::DecisionSite::StepRailMeet
//! [`DecisionSite::MitreTwoPointTrace`]: scx_num::cert::DecisionSite::MitreTwoPointTrace
//! [`DecisionSite::SideCutTwoPoint`]: scx_num::cert::DecisionSite::SideCutTwoPoint
//! [`DecisionSite::TwoPointDirect`]: scx_num::cert::DecisionSite::TwoPointDirect

use core::convert::Infallible;

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Licence, Owed, Recorded, Unproved};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::two_point::{self, BetweenMiss, Row};
use scx_surface::{Aim, GapError, Short, Surface, pcurve_edge_gap};

use super::{MeetAsk, Meeting, Mitre, Nets, Retraced};
use crate::corner::CornerError;
use crate::rib_march::Marched;

/// The Sample arm of the turn mitre's route (row PF4656, [`Owed::TwoPointDirect`]): the pin's
/// route, its upright gate on the section mitre (`section_mitre::section_pair` takes two
/// rounds only where their other faces stand square to the plane) and its two-point trace
/// before any intersector (`two_pnts_intersection` first, `srf_srf` where it finds no curve).
/// Its `Result` is the fork's arm shape.
#[allow(clippy::unnecessary_wraps)]
pub(super) fn pin_route(lic: &Licence<'_>) -> Result<Unproved<bool>, Infallible> {
    Ok(lic.unproved(true))
}

/// The rib of a net turn mitre whose intersector branch is not certified to the tolerance,
/// as the pin's intersector emits it with "Certify geometry" off: traced between its two
/// given ends, the side point and the shared rails' crossing (the point both shared rails end
/// at), by the pin's two-point intersection ([`scx_ssi::two_point::between_points`]), each
/// end dropped onto both nets and kept as given, so the rib ends on the rails by construction;
/// at the crossing both nets are tangent to the shared support (a tangent node). It sets off
/// along `heading`, the branch's own way at the side point: a rib may leave the side point
/// square to the chord between its ends, whose side of it is then no guide (the torus box's
/// at 90.6 degrees).
/// The rib, its pcurves and the samples' largest deviation; `None` where a foot is undecided
/// or the trace does not land on the crossing. The search's refusal (the budget, the stop)
/// rides in the value, refused by the caller.
// the fork's arm returns its result (research 105 §4, L7); the search's refusal is the value's
#[allow(clippy::unnecessary_wraps)]
pub(super) fn mitre_between(
    lic: &Licence<'_>,
    n: &Nets<'_>,
    ([side, cross], heading): ([Point3; 2], Vec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Result<Option<Retraced>, CornerError>>, Infallible> {
    let mut feet = |q: Point3| super::net_feet(n, q, budget, stop);
    let ends = match (feet(side), feet(cross)) {
        (Ok(Some(a)), Ok(Some(b))) => [a, b],
        (Err(e), _) | (_, Err(e)) => return Ok(lic.unproved(Err(e))),
        _ => return Ok(lic.unproved(Ok(None))),
    };
    let [from, to] = ends;
    let traced = match two_point::between_points(
        lic,
        n.s[0],
        &n.d[0],
        n.s[1],
        &n.d[1],
        from,
        to,
        true,
        Some(heading),
        tol,
        budget,
        stop,
    ) {
        Ok(t) => t,
        Err(BetweenMiss::Miss) => return Ok(lic.unproved(Ok(None))),
        Err(BetweenMiss::Exhausted(x)) => return Ok(lic.unproved(Err(CornerError::Exhausted(x)))),
        Err(BetweenMiss::Stopped) => return Ok(lic.unproved(Err(CornerError::Stopped))),
    };
    Ok(traced.map(|t| {
        let [pa, pb] = t.pcurves;
        Ok(Some((
            Arc::unwrap_or_clone(t.curve),
            [Curve2::Nurbs(pa), Curve2::Nurbs(pb)],
            t.gap,
        )))
    }))
}

/// [`first_meeting`](super::first_meeting) as the pin's `rail_crossing_nearest` meets the rail
/// with the face (`Surface::global_curve_intersect`): the meetings by the global solver's seeds
/// and Newton ([`scx_surface::intersect_curve_seeded`]), not isolated, so a meeting no seed
/// reaches is missed. Of those, the one nearest the rail's `from` end, as the Prove arm reads
/// it. The search's refusal (the budget, the stop) rides in the value, refused by the caller
/// as the Prove arm's.
// the fork's arm returns its result (research 105 §4, L7); the search's refusal is the value's
#[allow(clippy::unnecessary_wraps)]
pub(super) fn first_meeting(
    lic: &Licence<'_>,
    (curve, over, from, cut, res): MeetAsk<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Result<Option<Meeting>, CornerError>>, Infallible> {
    Ok(
        match scx_surface::intersect_curve_seeded(
            lic, curve, &over, cut.0, &cut.1, res, budget, stop,
        ) {
            Ok(hits) => hits.map(|h| Ok(super::first_of(h, from))),
            Err(e) => lic.unproved(Err(super::meeting_refused(e))),
        },
    )
}

/// [`marched_mitre`](super::marched_mitre)'s rib as the pin's `srf_srf_intersection` first
/// takes it (`two_pnts_intersection`, `fillet_geom/p1.rs`): the curve of the two nets traced
/// from the side point, headed for the shared rails' crossing, to where it reaches A's shared
/// row ([`scx_ssi::two_point::between`]) to the
/// resolution's approximation tolerance, by the pin's steps and span samples. The pin's
/// threshold for touching nets is its rounding (`EFF_ZERO_RAD`), not the march's thousandth of
/// a radian, so a rib whose nets meet nearly tangent at the side point (a crease's chamfers,
/// `creased_island`) is traced where the march declines. `None` where the rails do not cross
/// within `reach`, a foot is undecided, the trace neither reaches A's shared row nor lands on
/// the rails' crossing there (where that is on both nets), or its end there stands off a
/// shared rail by more than `reach`; the budget's and the stop's refusals ride in the value,
/// refused by the caller as the Prove arm's.
// the fork's arm returns its result (research 105 §4, L7); the search's refusal is the value's
#[allow(clippy::unnecessary_wraps)]
pub(super) fn two_point_mitre(
    lic: &Licence<'_>,
    n: &Nets<'_>,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Result<Option<Mitre>, CornerError>>, Infallible> {
    let ends = match super::mitre_ends(n, reach, budget, stop) {
        Ok(Some((_, ends))) => ends,
        Ok(None) => return Ok(lic.unproved(Ok(None))),
        Err(e) => return Ok(lic.unproved(Err(e))),
    };
    let [(x, from), (c, at_c)] = ends;
    // the rib ends on the pin's X where it is read (row PF4598): the one ball both rounds
    // hold, as the pin's `calc_rail_int_rail_with_solvers` solves it; beside a fold the
    // shared rails run nearly together and their fitted crossing `c` stands off it
    let rail_x = match super::rail_x(n, budget, stop) {
        Ok(x) => x,
        Err(e) => return Ok(lic.unproved(Err(e))),
    };
    let tol = res.approx().mm();
    // the way into the band between the first net's rails, as the march takes it
    let way = n
        .band(&ends, reach)
        .and_then(|band| crate::rib_march::way_into(n.s, n.d.map(Some), ends, tol, reach, &band));
    let traced = if let Some((_, to)) = rail_x {
        // X lies on both rounds' shared rails, where both nets are tangent to the shared
        // face: a tangent node of the two, whatever angle the nets' fits read there (row
        // PF5456)
        two_point::between_points(
            lic, n.s[0], &n.d[0], n.s[1], &n.d[1], from, to, true, way, tol, budget, stop,
        )
    } else {
        // else it ends where it reaches A's shared row, as the intersector's branch is cut
        // there (`traced_mitre`), `c` heading the trace; where `c` lies on both nets to the
        // tolerance it is the pin's tsect point on that row (A's domain edge meeting B), which
        // the pin's trace ends on by `TestPoint`: the nets, both tangent to the shared face
        // there, meet nearly tangent at `c`, and the curve may pass within the widened
        // tolerance of it and turn back short of the row (16936 r5, row PF4724)
        let row = Row {
            side: 0,
            axis: 1,
            at: n.row_a,
        };
        let toward = way.map_or(c, |way| x + way);
        let known = (n.s[0].point(at_c[0]).distance(n.s[1].point(at_c[1])) <= tol).then_some(at_c);
        two_point::between(
            lic, n.s[0], &n.d[0], n.s[1], &n.d[1], from, toward, row, known, tol, budget, stop,
        )
    };
    let traced = match traced {
        Ok(t) => t,
        Err(BetweenMiss::Miss) => return Ok(lic.unproved(Ok(None))),
        Err(BetweenMiss::Exhausted(x)) => return Ok(lic.unproved(Err(CornerError::Exhausted(x)))),
        Err(BetweenMiss::Stopped) => return Ok(lic.unproved(Err(CornerError::Stopped))),
    };
    Ok(traced.map(|t| {
        let over = t.curve.domain();
        let end = t
            .curve
            .point(over.max(), Approach::Below)
            .map_err(|_| CornerError::Shape)?;
        let end = Point3::new(end[0], end[1], end[2]);
        let [[a0, a1], [b0, b1]] = n.rails;
        let (ta, da) = super::rail_foot(a0, end, budget, stop)?;
        let (tb, db) = super::rail_foot(b0, end, budget, stop)?;
        if !(da <= reach && db <= reach) {
            return Ok(None);
        }
        let (sa, _) = super::rail_foot(a1, x, budget, stop)?;
        let (sb, _) = super::rail_foot(b1, x, budget, stop)?;
        // the rib's pcurves stand off it where the nets part (their fits apart near X by more
        // than the trace's gap, row PF4598), most toward the ends, which stand halfway between
        // the nets' points: the certified gap's upper end, to a hundredth of the zone, both of
        // the rib's uses record (as the pin's edge tolerance takes it). Two nets of a law, or
        // of unlike radii, have no one ball to end the rib on (`rail_x` none) and part there
        // the same (row PF6661)
        // perf: one certified gap search on each net, a mitre
        let mut ends_gap = 0.0_f64;
        let curve = Curve::Nurbs(Arc::clone(&t.curve));
        let aim = Aim::Width(0.01 * res.zone().mm());
        for (s, pc) in n.s.into_iter().zip(&t.pcurves) {
            let pc = Curve2::Nurbs(Arc::clone(pc));
            let b = match pcurve_edge_gap(s, &pc, &curve, &over, aim, budget, stop) {
                Ok(b) => b,
                Err(GapError::Undecided {
                    why: Short::Exhausted(e),
                    ..
                }) => return Err(CornerError::Exhausted(e)),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(CornerError::Stopped),
                Err(GapError::Undecided { reached, .. }) => reached,
                Err(_) => return Err(CornerError::Shape),
            };
            ends_gap = ends_gap.max(b.upper());
        }
        let acc = Accuracy::new(Length::from_mm(t.gap.max(ends_gap).max(f64::EPSILON)))
            .ok_or(CornerError::Shape)?;
        let [pa, pb] = t.pcurves;
        Ok(Some(Mitre {
            curve: Curve::Nurbs(t.curve),
            over,
            on: [Curve2::Nurbs(pa), Curve2::Nurbs(pb)],
            ts: [[ta, sa], [tb, sb]],
            sampled: Some(Arc::new(Recorded {
                acc,
                basis: lic.site().basis(),
            })),
            stands: (ends_gap > t.gap && ends_gap > res.zone().mm())
                .then(|| Length::from_mm(ends_gap)),
        }))
    }))
}

/// A side-face turn's cut and the basis its rib records ([`side_cut`]).
pub(super) type SideCut = (Marched, Basis);

/// The cut of a side-face turn's large round `blend` by the small round's side face `side`
/// from `x` (the small side rail's meeting with the round) to `low` (the large side rail's
/// end), as the pin traces its `SM_FE_FILLET_X_SIDE_FACE` edge
/// (`calc_fillet_int_side_face_with_context_and_error_info`, `fillet_geom/p5.rs`) by its
/// two-point intersection with an end point (`two_pnts_intersection`, `fillet_geom/p1.rs`,
/// [`scx_ssi::two_point::between_points`]): each end dropped onto both surfaces by the pin's
/// point solve and kept as given, not solved onto their crossing, the spans between by the
/// pin's steps and samples to the resolution's approximation tolerance. The round meets the
/// side face at a grazing angle beside the sharp edge, where an end that a sampled rail leaves
/// a hair off the side face is far from its solved place, and the march declines it (row
/// PF4526). So the march runs first ([`crate::corner::side_march`], within `reach`), its cut
/// kept with its own basis where it builds, and the trace only where it declines, its rib
/// recorded with the site's basis. The curve's ends within `100 tol` of the given points, as the pin's
/// `srf_srf_intersection_with_context` checks them (`at_start`, `near_end`). The trace stays
/// in the box of the ends' feet on each surface widened by its diagonal each way (the pin's
/// are the surfaces' own domains, the side surface extended by ten gaps: a cut between two
/// close points that leaves that box is not this cut). `None` where a foot is undecided, the
/// trace does not land on the end or an end stands off; the budget's and the stop's refusals
/// ride in the value, refused by the caller as the Prove arm's.
// the fork's arm returns its result (research 105 §4, L7); the search's refusal is the value's
#[allow(clippy::unnecessary_wraps)]
pub(super) fn side_cut(
    lic: &Licence<'_>,
    [blend, side]: [&Surface; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Result<Option<SideCut>, CornerError>>, Infallible> {
    match crate::corner::side_march(blend, side, ends, reach, res, budget, stop) {
        Ok(None) => {}
        done => {
            return Ok(lic.unproved(done.map(|m| {
                m.map(|m| {
                    let owed = m.owed.unwrap_or(Owed::SideFaceTurn);
                    (m, Basis::Sampled { owed })
                })
            })));
        }
    }
    let basis = lic.site().basis();
    let tol = res.approx().mm();
    // each end's feet on the round and on the side face, as the pin drops them
    let mut feet = [[Point2::new(0.0, 0.0); 2]; 2];
    for (q, uv) in ends.iter().zip(&mut feet) {
        for (slot, s) in uv.iter_mut().zip([blend, side]) {
            let foot = s.invert_in_arm(lic, *q, None, None, tol, budget, stop);
            match crate::foot::on_surface(foot) {
                Ok(Some(i)) => *slot = i.into_foot().at,
                Ok(None) => return Ok(lic.unproved(Ok(None))),
                Err(e) => return Ok(lic.unproved(Err(e.into()))),
            }
        }
    }
    let [from, to] = feet;
    let held = |k: usize| -> Option<Extent2d> {
        let (a, b) = (*from.get(k)?, *to.get(k)?);
        let w = (b - a).length().max(tol);
        let lo = Point2::new(a.x.min(b.x) - w, a.y.min(b.y) - w);
        let hi = Point2::new(a.x.max(b.x) + w, a.y.max(b.y) + w);
        Extent2d::from_corners(lo, hi)
    };
    let (Some(be), Some(se)) = (held(0), held(1)) else {
        return Ok(lic.unproved(Err(CornerError::Shape)));
    };
    let traced = match two_point::between_points(
        lic, blend, &be, side, &se, from, to, false, None, tol, budget, stop,
    ) {
        Ok(t) => t,
        Err(BetweenMiss::Miss) => return Ok(lic.unproved(Ok(None))),
        Err(BetweenMiss::Exhausted(x)) => {
            return Ok(lic.unproved(Err(CornerError::Exhausted(x))));
        }
        Err(BetweenMiss::Stopped) => return Ok(lic.unproved(Err(CornerError::Stopped))),
    };
    Ok(traced.map(|t| {
        let over = t.curve.domain();
        let at = |u: f64, side: Approach| -> Result<Point3, CornerError> {
            let p = t.curve.point(u, side).map_err(|_| CornerError::Shape)?;
            Ok(Point3::new(p[0], p[1], p[2]))
        };
        let [p0, p1] = ends;
        // the pin's check of the curve's ends against the given points (`100 approx_tol`)
        let near = 100.0 * tol;
        if !(at(over.min(), Approach::Above)?.distance(p0) < near
            && at(over.max(), Approach::Below)?.distance(p1) < near)
        {
            return Ok(None);
        }
        let [pa, pb] = t.pcurves;
        Ok(Some((
            Marched {
                curve: Curve::Nurbs(t.curve),
                over,
                on: [Curve2::Nurbs(pa), Curve2::Nurbs(pb)],
                gap: t.gap,
                tangent_end: false,
                owed: None,
                standoff: None,
                corner: None,
            },
            basis,
        )))
    }))
}
