// Written for solidcorex. Apache-2.0.

//! Where a chamfer of unequal sizes takes its offsets on a chain of curved supports
//! (research 80 row `BL54b`).
//!
//! A chamfer's sizes are turned into fixed offsets once, at its chain's wedge
//! ([`crate::chain::measure_chain`]). On curved supports the wedge changes along the chain,
//! and the setbacks with it: measured at wedge `a`, the setback along the first face at wedge
//! `w` is `(d_1 - d_2 cos a + (d_2 - d_1 cos a) cos w) / (sin a sin w)`, which falls as `w`
//! grows. Equal sizes never fold, but unequal ones can reach zero, then turn negative, where
//! the wedge opens past the measured one. The chamfer is then measured at the least wedge past
//! the chain's at which no station folds, found from a certified upper bound on the widest
//! wedge along the chain ([`widest_wedge`]): the pin's rule, rewritten here over scx's
//! enclosures. A closed chain on curved supports is first measured where its wedge is
//! narrowest along its links ([`narrowest_station`], pin #25530), not at its links' middles,
//! which a closed face's seam places.

use core::cell::OnceCell;
use core::convert::Infallible;
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::sync::Arc;

use scx_brep::record::UseGeom;
use scx_brep::{Brep, EdgeId, EdgeSide, EdgeTurn, FaceId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::CurveJet;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{RailSpan, Section, Spine};

use crate::TraceError;
use crate::chain::{Chain, Measured, accuracy, curve_of};
use crate::retried::Retried;
use crate::size::{Chamfer, Size};

/// The most pieces [`widest_wedge`] splits an edge into. A piece's enclosure narrows in
/// proportion to its length, so a bound that has not met its gap by then is taken as it
/// is: still proved, only less tight.
const MAX_PIECES: usize = 1 << 12;

/// How many of a chain's edge tolerances the smallest setback keeps at the widest wedge.
const FOLD_MARGIN: f64 = 1000.0;

/// Each of `chain`'s links measured ([`crate::chain::measure_chain`]) and unfolded
/// ([`unfold`]) along its chamfer's wedge chain ([`Chain::wedge`]), as the pin's
/// `two_offsets` measures one chamfer along a `chains_among` chain (row `PF2754`): a link
/// mitred at a sharp side edge to one that runs on into it within the tangency tolerance
/// takes its wedge, closed or not, planar anchor and held setbacks from both.
///
/// # Errors
///
/// Those of [`unfold`].
pub(crate) fn measured(
    body: &Brep,
    chain: &Chain,
    asked: &Size,
    section: Section,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Vec<Measured>>, TraceError> {
    let along = chain.wedge().unwrap_or(chain);
    let m = crate::chain::measure_chain(body, along, asked.scale().mm(), budget, stop);
    let unfolded = unfold(body, along, asked, section, m, budget)?;
    if chain.wedge().is_none() {
        return Ok(unfolded);
    }
    let Retried { value, retried } = unfolded;
    // the chain's own links, in its order (its wedge chain runs its direction)
    let mut own = Vec::with_capacity(chain.links().len());
    for link in chain.links() {
        let k = along
            .links()
            .iter()
            .position(|l| link.pieces().same(l.pieces()))
            .ok_or_else(|| TraceError::NoEdge { edge: link.lead() })?;
        own.push(
            value
                .get(k)
                .copied()
                .ok_or_else(|| TraceError::NoEdge { edge: link.lead() })?,
        );
    }
    Ok(Retried {
        value: own,
        retried,
    })
}

/// `measured` with each link's chamfer wedge moved past where unequal sizes fold: every link
/// of unequal setbacks on a chain with no link between planes is measured at
/// [`unfolded_wedge`] of the chain's widest wedge. A link of unequal setbacks on a chain with
/// a planar link keeps the planar wedge, which the sizes must hold on the planes (the pin has
/// no fold check there either; a fold along the march is refused by its run). Every link
/// then takes fixed offsets at its wedge, except a conflicting link of equal setbacks, which
/// keeps its own wedge and is held (research 80, row `BL54c`). A link whose size does not convert
/// at its wedge is left as it is, for its run to refuse.
///
/// A closed chain with no link between planes has no point of its own but where its wedge
/// is narrowest: its links' middles are where its vertices put them, and a closed face's
/// seam places those. It is measured at the least wedge along its links
/// ([`narrowest_station`]), so the chamfer is the same wherever the seam lies (pin #25530,
/// `two_offsets::prepare_chamfers_along`), then unfolded as any other chain. Where its links'
/// own wedges take an equal chamfer of chords to offsets more than half the zone apart, no
/// one offset keeps the asked setback on every link: each link keeps its own wedge and is
/// held at every station ([`Measured::varies`], pin #30528).
///
/// # Errors
///
/// [`TraceError::WedgeUnbounded`] where an edge's widest wedge cannot be bounded; the
/// budget's.
pub(crate) fn unfold(
    body: &Brep,
    chain: &Chain,
    asked: &Size,
    section: Section,
    mut measured: Vec<Measured>,
    budget: &mut Budget,
) -> Result<Retried<Vec<Measured>>, TraceError> {
    // only a chamfer's sizes turn into offsets at a wedge
    let Size::Chamfer(chamfer) = asked else {
        return Ok(Retried::clean(measured));
    };
    // row PF1992 (D70 = B): a chamfer of distances on the chord profile is held at every
    // station on every link ([`Size::held_law`]): no wedge of the chain's (its run's middle,
    // planar anchor, closed chain's narrowest station or unfolding) decides its section
    if asked.held_law(section) {
        for m in &mut measured {
            m.holds = true;
        }
        return Ok(Retried::clean(measured));
    }
    let mut retried = None;
    // each link's first face on the chain's side (#24995)
    let sizes = chain.link_sizes(body, asked);
    let zone = body.resolution().zone().mm();
    let planar = measured.iter().any(|m| m.between_planes);
    let links = chain.links();
    if let Some(anchor) = planar_anchor(chain, &sizes, section, &measured, 0.5 * zone) {
        for m in &mut measured {
            if m.wedge.is_some() {
                m.wedge = Some(anchor);
                m.conflicting = false;
            }
        }
    }
    // a chain's sizes are held at every station only where it may hold them (the pin's
    // `equal_chamfer`, #34313, `two_offsets.rs` `ChamferSize::Distances` only): equal
    // setbacks, or two distances that differ whose offsets are both positive at every link's
    // own wedge (a wedge sharper than `acos(smaller / larger)` puts one at or below zero, where
    // no ball touches both feet, #31223: there the chain keeps its one pair of offsets). A
    // distance and angle (its second setback follows the wedge) or explicit offsets never
    // hold: they keep the chain's one wedge and its unfolding. Its links' wedges: each
    // conflicting link's own, else the chain's (a held chain's links all conflict, or the
    // chain's planar wedges were taken as one within the tolerance), or the closed chain's
    // narrowest along each link (below)
    let holds_at = |measured: &[Measured], own: &[Option<f64>]| {
        equal(chamfer)
            || (matches!(chamfer, Chamfer::Distances { .. })
                && positive_at(chain, &sizes, section, measured, own))
    };
    let own: Vec<Option<f64>> = measured.iter().map(|m| m.wedge).collect();
    let holds = holds_at(&measured, &own);
    for m in &mut measured {
        m.holds = holds;
    }
    if chain.is_closed() && !planar {
        let own;
        (retried, own) = narrowest(body, chain, reach(chamfer), &mut measured, budget)?;
        // a chamfer of chords whose links' own wedges take offsets apart past the tolerance
        // holds its setbacks at every station, each link at its own wedge (pin #30528,
        // `two_offsets::prepare_sized_offsets`): one offset at the narrowest wedge would
        // shrink the wider links' setbacks (hell.sc F20, row PF4066); equal setbacks or two
        // that differ (pin #34313, row PF5512)
        let holds = holds_at(&measured, &own);
        for m in &mut measured {
            m.holds = holds;
        }
        if section == Section::Chord && holds {
            let offsets: Vec<f64> = links
                .iter()
                .zip(&measured)
                .zip(&own)
                .zip(&sizes)
                .filter_map(|(((link, m), w), asked)| {
                    let (Ok(reading), Some(w)) = (&m.reading, *w) else {
                        return None;
                    };
                    let at = asked
                        .at_wedge(link.lead(), reading.faces, w, section)
                        .ok()?;
                    Some(first_offset(asked, reading.faces, at.offsets))
                })
                .collect();
            if offsets_vary(&offsets, 0.5 * zone) {
                for (m, w) in measured.iter_mut().zip(own) {
                    if let Some(w) = w {
                        m.wedge = Some(w);
                        m.varies = true;
                    }
                }
            }
        }
    }
    let tolerance = links
        .iter()
        .flat_map(|l| l.pieces().iter())
        .filter_map(|e| body.edge(e))
        .map(|e| accuracy(body, e))
        .fold(zone, f64::max);
    let margin = FOLD_MARGIN * tolerance;
    let mut opens: Option<f64> = None;
    for (k, link) in links.iter().enumerate() {
        let Some(m) = measured.get(k).copied() else {
            continue;
        };
        // a link held at every station keeps its own wedge (the pin sets a varying chain's
        // wedge back to the edge's own after unfolding)
        let (Ok(reading), Some(wedge), false, false) =
            (m.reading, m.wedge, m.conflicting, m.varies)
        else {
            continue;
        };
        let Some(asked) = sizes.get(k) else {
            continue;
        };
        let Ok(at) = asked.at_wedge(link.lead(), reading.faces, wedge, section) else {
            continue;
        };
        let moved = if at.setbacks[0] == at.setbacks[1] {
            Some(wedge)
        } else if planar {
            None
        } else {
            let [d1, d2] = at.setbacks;
            let widest = if let Some(w) = opens {
                w
            } else {
                // the chain's widest wedge, bounded once: every link is measured at the same
                // narrowest wedge. A link may stop as soon as its bound is clear of the fold:
                // the chain's is the widest of the links', and a bound past the fold is
                // brought to the gap. The bound's gap moves the fold test's numerator by at
                // most `|d_2 - d_1 cos a| <= d_1 + d_2` times it: one tolerance, a thousandth
                // of the margin.
                let clear = |w: f64| unfolded_wedge(wedge, [d1, d2], w, margin) <= wedge;
                let gap = tolerance / (d1 + d2);
                let mut w = wedge;
                for (j, l) in links.iter().enumerate() {
                    if measured.get(j).is_some_and(|o| o.wedge.is_some()) {
                        for e in l.pieces().iter() {
                            w = w.max(widest_wedge(body, e, gap, &clear, budget)?);
                        }
                    }
                }
                opens = Some(w);
                w
            };
            Some(unfolded_wedge(wedge, [d1, d2], widest, margin))
        };
        if let (Some(slot), Some(w)) = (measured.get_mut(k), moved) {
            slot.wedge = Some(w);
        }
    }
    Ok(Retried {
        value: measured,
        retried,
    })
}

/// The wedge every link of `chain` is measured at where its links between planes have wedges
/// that differ past an angle's rounding ([`crate::chain::measure_chain`]'s conflict) but
/// whose offsets for `asked` all lie within `tol` of the first planar link's (the pin's
/// `planar_anchor_within_tolerance`, row `NG9`): that first planar link's wedge. Plane-normal
/// noise from a sketch or a Boolean can part two planar wedges by more than the rounding
/// while moving the offsets by far less than the body's tolerance; the chain then keeps one
/// pair of constant offsets (its exact surfaces) rather than each link its own wedge.
/// `None` where the planar wedges agree within the rounding, where some planar link's
/// offsets lie farther than `tol` from the first's, or where a planar link's size does not
/// convert at its wedge.
fn planar_anchor(
    chain: &Chain,
    sizes: &[Size],
    section: Section,
    measured: &[Measured],
    tol: f64,
) -> Option<f64> {
    let mut planes = Vec::new();
    for ((link, m), asked) in chain.links().iter().zip(measured).zip(sizes) {
        let (Ok(reading), Some(w), true) = (m.reading, m.wedge, m.between_planes) else {
            continue;
        };
        let at = asked
            .at_wedge(link.lead(), reading.faces, w, section)
            .ok()?;
        planes.push((w, at.offsets));
    }
    anchor_within(&planes, tol)
}

/// [`planar_anchor`] over the planar links' wedges and their offsets, in chain order.
fn anchor_within(planes: &[(f64, [f64; 2])], tol: f64) -> Option<f64> {
    let mut anchor: Option<(f64, [f64; 2])> = None;
    let mut conflict = false;
    for &(w, offsets) in planes {
        match anchor {
            None => anchor = Some((w, offsets)),
            Some((a, [a0, a1])) => {
                // the rounding of an angle measured from two unit vectors, as measure_chain's
                conflict |= (a - w).abs() > 64.0 * f64::EPSILON / fmath::sin(w);
                let [o0, o1] = offsets;
                if !((a0 - o0).abs() <= tol && (a1 - o1).abs() <= tol) {
                    return None;
                }
            }
        }
    }
    anchor.filter(|_| conflict).map(|(w, _)| w)
}

/// How far a chamfer's sizes reach from its edge between faces at a right angle (the pin's
/// `ChamferSize::right_wedge_reach`): the larger distance, or the distance's reach along
/// the other face at its angle.
fn reach(chamfer: &Chamfer) -> f64 {
    match *chamfer {
        Chamfer::Equal(d) => d.mm(),
        // (at a right wedge a point's setback along one face is its offset from the other)
        Chamfer::Distances { first, second, .. } | Chamfer::Offsets { first, second, .. } => {
            first.mm().max(second.mm())
        }
        Chamfer::DistanceAngle {
            distance, angle, ..
        } if angle < std::f64::consts::FRAC_PI_2 => {
            distance.mm().max(distance.mm() * fmath::tan(angle))
        }
        Chamfer::DistanceAngle { distance, .. } => distance.mm(),
    }
}

/// `measured`'s links of a closed chain with no link between planes, each measured at the
/// chain's narrowest wedge (pin #25530, `two_offsets::narrowest_wedge`): each link's own wedge
/// is its [`narrowest_station`]'s where that lies past its middle's by more than the search's
/// gap or an angle's rounding, else its middle's, and the chain takes the least of them. The
/// search's gap on the cosine is the edge's accuracy over twice the chamfer's `reach`, about
/// one accuracy of its offsets. A link whose search does not close (a face with no
/// pcurve, a normal not enclosed) keeps its middle's, as the pin's does (`Err(_) => return
/// Ok(None)`, RD16): the pin's own swallow, so the chain owes
/// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry), returned for the caller to note,
/// with each link's own wedge.
///
/// # Errors
///
/// The budget's.
fn narrowest(
    body: &Brep,
    chain: &Chain,
    reach: f64,
    measured: &mut [Measured],
    budget: &mut Budget,
) -> Result<Narrowest, TraceError> {
    let mut least: Option<f64> = None;
    let mut retried = None;
    let mut owns = Vec::with_capacity(measured.len());
    for (link, m) in chain.links().iter().zip(measured.iter()) {
        let (Ok(reading), Some(_), false) = (&m.reading, m.wedge, m.conflicting) else {
            owns.push(None);
            continue;
        };
        let [b0, b1] = reading.into;
        let middle = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
        let own = match link.along(body)?.accuracy(body).map(|a| a / (2.0 * reach)) {
            Some(gap) if gap.is_finite() && gap > 0.0 => {
                // the narrower of a pair's two; where one's search refuses, so does the link's
                let least = link.pieces().iter().try_fold(f64::INFINITY, |w: f64, e| {
                    Ok(w.min(narrowest_station(body, e, gap, budget)?))
                });
                match least {
                    // the search's gap or the rounding of an angle from two unit vectors:
                    // an edge whose wedge is constant to within either keeps its middle's
                    Ok(w) if w < middle - gap.max(64.0 * f64::EPSILON) / fmath::sin(middle) => w,
                    Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                    Ok(_) => middle,
                    // the pin's own swallow: the link keeps its middle's wedge (RD16)
                    Err(_) => {
                        retried = Some(scx_num::cert::Owed::PinRetry);
                        middle
                    }
                }
            }
            _ => middle,
        };
        least = Some(least.map_or(own, |l: f64| l.min(own)));
        owns.push(Some(own));
    }
    if let Some(w) = least {
        for m in measured.iter_mut() {
            if m.wedge.is_some() && !m.conflicting {
                m.wedge = Some(w);
            }
        }
    }
    Ok((retried, owns))
}

/// [`narrowest`]'s result: the owed swallow, if any, and each link's own wedge (its
/// narrowest station's or its middle's; `None` for a link that takes no part).
type Narrowest = (Option<scx_num::cert::Owed>, Vec<Option<f64>>);

/// Whether a chamfer chain's links need offsets `offsets` (each link's at its own wedge) that
/// lie more than `tol` apart (the pin's `unanchored_chain_offsets_vary`, #30528): within it
/// (a constant wedge, or fitting noise on a curved rim) the chain keeps one offset; past it
/// no one offset keeps the asked setbacks on every link.
fn offsets_vary(offsets: &[f64], tol: f64) -> bool {
    let (lo, hi) = offsets
        .iter()
        .filter(|r| r.is_finite())
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &r| {
            (lo.min(r), hi.max(r))
        });
    lo.is_finite() && hi.is_finite() && hi - lo > tol
}

/// Whether `chain`'s sizes (`sizes`, one per link) take offsets that are both positive at
/// every link's own wedge `own` (the pin's `equal_chamfer` for two setbacks that differ,
/// #34313): links with no wedge (a cusp, a reading that failed) take no part, as the pin's
/// knife edges; a size that does not convert at a link's wedge does not hold.
fn positive_at(
    chain: &Chain,
    sizes: &[Size],
    section: Section,
    measured: &[Measured],
    own: &[Option<f64>],
) -> bool {
    chain
        .links()
        .iter()
        .zip(measured)
        .zip(own)
        .zip(sizes)
        .all(|(((link, m), w), asked)| {
            let (Ok(reading), Some(w)) = (&m.reading, *w) else {
                return true;
            };
            asked
                .at_wedge(link.lead(), reading.faces, w, section)
                .is_ok_and(|at| at.offsets.iter().all(|r| *r > 0.0))
        })
}

/// Of a link's `offsets` in its faces' order `faces`, the one on the face its size `asked`
/// names first (the pin compares a chain's offsets in the requested size order, before a
/// link's supports are swapped to its fins, `unanchored_chain_offsets_vary`): links whose
/// fins run in opposite orders then compare the same side, so two setbacks that differ at
/// one wedge never read as offsets that vary. Only equal setbacks (whose offsets are equal)
/// and two distances reach the check ([`unfold`]); equal setbacks take the first.
fn first_offset(asked: &Size, faces: [FaceId; 2], offsets: [f64; 2]) -> f64 {
    match asked {
        Size::Chamfer(Chamfer::Distances { along, .. }) if faces[1] == *along => offsets[1],
        _ => offsets[0],
    }
}

/// Whether `chamfer` asks the same setback along both faces.
fn equal(chamfer: &Chamfer) -> bool {
    match *chamfer {
        Chamfer::Equal(_) => true,
        Chamfer::Distances { first, second, .. } => first == second,
        _ => false,
    }
}

/// The wedge a chamfer of setbacks `setbacks` is measured at, on a chain measured at
/// `narrowest` whose faces open to at most `widest`: `narrowest`, or the least wedge past it
/// at which no setback falls below `margin`. Measured at `a`, the setback along a face at
/// wedge `w` is `(d_1 - d_2 cos a + (d_2 - d_1 cos a) cos w) / (sin a sin w)`, which falls as
/// `w` grows; `sin a <= 1`, so it is at least `margin` where the numerator is at least
/// `margin sin w`, a bound on `cos a` for each face. Equal setbacks never fold. The bound
/// stops at `widest`, where the setbacks are as asked.
pub(crate) fn unfolded_wedge(narrowest: f64, setbacks: [f64; 2], widest: f64, margin: f64) -> f64 {
    let [d1, d2] = setbacks;
    let (sin_w, cos_w) = (fmath::sin(widest), fmath::cos(widest));
    let mut most = 1.0_f64;
    for (a, b) in [(d1, d2), (d2, d1)] {
        let across = b + a * cos_w;
        if across > 0.0 {
            most = most.min((a + b * cos_w - margin * sin_w) / across);
        }
    }
    // clamp: constant bounds, the lower below the upper (cannot panic)
    let least = fmath::acos(most.clamp(-1.0, 1.0));
    narrowest.max(least.min(widest))
}

/// A piece of an edge's parameter with the lower end of its enclosed key (the wedge's
/// cosine for [`widest_wedge`], its negation for [`narrowest_wedge`]).
struct Piece {
    lo: f64,
    a: f64,
    z: f64,
}

impl PartialEq for Piece {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Piece {}

impl PartialOrd for Piece {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Piece {
    // the lowest key first: the widest wedge, or the narrowest
    fn cmp(&self, other: &Self) -> Ordering {
        other.lo.total_cmp(&self.lo)
    }
}

/// The widest wedge between the faces of edge `e` anywhere along it (radians, the angle
/// between the directions into the faces, as a reading's `into` give it).
///
/// Across the edge, the directions into the faces are the faces' normals turned a quarter
/// about the tangent, each by its use's sense, so the wedge's cosine is `s_0 s_1 n_0 . n_1 /
/// (|n_0| |n_1|)` with `n` the natural normals `S_u x S_v` and `s` the uses' senses. Each
/// piece of the edge's interval encloses it from the faces' normals over the box its
/// pcurves reach there ([`Surface::normal_direction_over`], [`Curve2::enclose_over`]); the
/// piece with the lowest lower end is halved until that end is within `gap` of the least cosine
/// enclosed at a single parameter, until `clear` holds of the bound so far, or until
/// [`MAX_PIECES`] are reached. The bound is the wedge of the lowest lower end, rounded up,
/// so it holds wherever along the edge the widest wedge lies.
///
/// # Errors
///
/// [`TraceError::WedgeUnbounded`] for an edge without two pcurve uses, or one whose least
/// cosine is not enclosed above -1 (normals not enclosed clear of zero length in the pieces
/// allowed); the budget's (one unit per enclosure).
pub(crate) fn widest_wedge(
    body: &Brep,
    e: EdgeId,
    gap: f64,
    clear: &dyn Fn(f64) -> bool,
    budget: &mut Budget,
) -> Result<f64, TraceError> {
    widest_wedge_seen(body, e, gap, clear, budget).map(|w| w.bound)
}

/// A wedge search's answer: `bound`, the bound proved along the whole edge, and `seen`, the
/// wedge proved at one parameter of it, so the edge's extreme wedge lies between the two.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct WedgeEnd {
    /// The bound along the whole edge (above every wedge for the widest, below for the
    /// narrowest).
    pub(crate) bound: f64,
    /// A wedge the edge has at a single parameter, rounded toward the bound: at most the
    /// widest (for the widest), at least the narrowest (for the narrowest).
    pub(crate) seen: f64,
}

/// [`widest_wedge`] with the widest wedge proved at a single parameter beside it
/// ([`WedgeEnd`]).
///
/// # Errors
///
/// As [`widest_wedge`].
pub(crate) fn widest_wedge_seen(
    body: &Brep,
    e: EdgeId,
    gap: f64,
    clear: &dyn Fn(f64) -> bool,
    budget: &mut Budget,
) -> Result<WedgeEnd, TraceError> {
    let bound_of = |lo: f64| round_up(fmath::acos(lo.max(-1.0))).min(std::f64::consts::PI);
    let (least, most) = least_key(body, e, 1.0, gap, &|lo, _| clear(bound_of(lo)), budget)?;
    Ok(WedgeEnd {
        bound: bound_of(least),
        // the least cosine's upper end at one parameter: the widest wedge is at least its
        // angle
        seen: round_down(fmath::acos(most.clamp(-1.0, 1.0))).max(0.0),
    })
}

/// The narrowest wedge between the faces of edge `e` anywhere along it, proved, with the
/// narrowest proved at a single parameter beside it ([`WedgeEnd`]): `bound` is a lower bound
/// on every wedge read along it ([`widest_wedge`]'s search on the cosine's upper ends, the
/// highest first, halved until within `gap` of the greatest cosine enclosed at a single
/// parameter, until `enough` holds of the search so far (a [`WedgeEnd`] of the bound so far
/// and the wedge seen so far: a caller whose answer the remaining precision cannot change
/// stops there, the bound still a bound) or until [`MAX_PIECES`]; rounded down).
///
/// # Errors
///
/// [`TraceError::WedgeUnbounded`] for an edge without two pcurve uses, or one whose greatest
/// cosine is not enclosed below 1; the budget's (one unit per enclosure).
pub(crate) fn narrowest_wedge(
    body: &Brep,
    e: EdgeId,
    gap: f64,
    enough: &dyn Fn(WedgeEnd) -> bool,
    budget: &mut Budget,
) -> Result<WedgeEnd, TraceError> {
    let end_of = |lo: f64, most: f64| WedgeEnd {
        bound: round_down(fmath::acos((-lo).min(1.0))).max(0.0),
        // the greatest cosine's lower end at one parameter: the narrowest wedge is at most
        // its angle
        seen: round_up(fmath::acos((-most).clamp(-1.0, 1.0))).min(std::f64::consts::PI),
    };
    let (least, most) = least_key(
        body,
        e,
        -1.0,
        gap,
        &|lo, most| enough(end_of(lo, most)),
        budget,
    )?;
    Ok(end_of(least, most))
}

/// The least of `sign` times the wedge's cosine along edge `e`, enclosed from below (the
/// search [`widest_wedge`] documents, on the cosine for `sign` 1 and on its negation for
/// `sign` -1); `clear` of a piece's lower end and the least key proved at one parameter so
/// far stops the halving. Returns the least and that key at one parameter.
///
/// # Errors
///
/// As [`widest_wedge`]: the least is not enclosed above -1.
fn least_key(
    body: &Brep,
    e: EdgeId,
    sign: f64,
    gap: f64,
    clear: &dyn Fn(f64, f64) -> bool,
    budget: &mut Budget,
) -> Result<(f64, f64), TraceError> {
    let unbounded = TraceError::WedgeUnbounded { edge: e };
    let sides = Sides::of(body, e)?;
    let [t0, t1] = sides.t;
    let mut key_over = |a: f64, z: f64| {
        sides.cos_over(a, z, budget).map(|c| {
            if sign > 0.0 {
                c
            } else {
                Ivl::new(-c.hi, -c.lo)
            }
        })
    };
    // the least key proved at one parameter: an upper bound on the least of all
    let mut most = key_over(0.5 * (t0 + t1), 0.5 * (t0 + t1))?.hi;
    let mut pieces = BinaryHeap::new();
    pieces.push(Piece {
        lo: key_over(t0, t1)?.lo,
        a: t0,
        z: t1,
    });
    while pieces.len() <= MAX_PIECES {
        let Some(piece) = pieces.pop() else {
            break;
        };
        let m = 0.5 * (piece.a + piece.z);
        // halved while it is past the gap, its bound not yet clear, and its middle splits it
        let open = most - piece.lo > gap && !clear(piece.lo, most);
        if !(open && piece.a < m && m < piece.z) {
            pieces.push(piece);
            break;
        }
        most = most.min(key_over(m, m)?.hi);
        for (a, z) in [(piece.a, m), (m, piece.z)] {
            pieces.push(Piece {
                lo: key_over(a, z)?.lo,
                a,
                z,
            });
        }
    }
    let least = pieces.iter().fold(f64::INFINITY, |l, p| l.min(p.lo));
    // a key not enclosed above -1 leaves the wedge unbounded (below pi, or above 0)
    if !(least.is_finite() && least > -1.0) {
        return Err(unbounded);
    }
    Ok((least, most))
}

/// An edge's two faces as [`widest_wedge`] and [`narrowest_station`] enclose them: each
/// face's surface, its use's pcurve and sense, and the edge's parameter interval in order.
pub(crate) struct Sides<'a> {
    faces: [(&'a Surface, &'a Curve2); 2],
    /// Which way each use runs along the edge, the face to its left.
    runs: [Sense; 2],
    /// `1` where the uses run the same way, `-1` where they run against each other.
    sign: f64,
    t: [f64; 2],
    /// How far the cosine can move anywhere over the two surfaces ([`spread`]), only where it
    /// is constant but for rounding (at most [`CONSTANT_SPREAD`]): a piece's enclosure is then
    /// also the cosine at its start widened by it, not only the one from its faces' normals
    /// over the piece's box. Every other pair reads its boxes alone, as before row PF4182.
    spread: Option<f64>,
    /// The box of each pcurve's poles ([`pole_box`]), read once.
    hulls: [OnceCell<Option<[Ivl; 2]>>; 2],
}

/// The most [`spread`] a pair of faces may have for [`Sides::cos_over`] to read it: a cosine
/// constant but for the rounding of the surfaces' axes and normals. A wider spread (a plane
/// tilted to the axis, whose wedge truly varies) would move where the search for the widest
/// or narrowest wedge reads it, by the piece's start, so those pairs keep the boxes alone.
const CONSTANT_SPREAD: f64 = 1e-12;

/// How far the cosine between the normals of `a` and `b` can move over the whole of both
/// surfaces, where one is a plane and the other a plane, or a cylinder or cone whose axis
/// stands square to it (a rim on its top): `0` between planes; else `2 s` rounded up, `s` the
/// length of the part of the plane's unit normal `n` square to the axis `z`. The axial
/// surface's unit normal is `a z + b r` with `a`, `b` fixed by its slope, `|b| <= 1` and `r` a
/// unit direction square to `z`, so its cosine with `n` is `a (n . z) + b (n . r)`, and
/// `|n . r| <= s` for every such `r`. With `z` along `n` that is a constant only the rounding
/// widens, where the normals' enclosure over a box narrows only in proportion to the box, so
/// a constant wedge would be halved to [`MAX_PIECES`] (row PF4182). `None` for any other
/// pair.
fn spread(a: &Surface, b: &Surface) -> Option<f64> {
    let unit = |v: Vec3| {
        let v = Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
        let l = length(v);
        Vec3::new(v.x / l, v.y / l, v.z / l)
    };
    let tilt = |n, z| {
        let (n, z): (Vec3<Ivl>, Vec3<Ivl>) = (unit(n), unit(z));
        let d = n.x * z.x + n.y * z.y + n.z * z.z;
        let s = length(Vec3::new(n.x - z.x * d, n.y - z.y * d, n.z - z.z * d)).hi;
        s.is_finite().then(|| round_up(2.0 * s))
    };
    let axis = |s: &Surface| match s {
        Surface::Cylinder(c) => Some(c.frame().z().as_vec()),
        Surface::Cone(c) => Some(c.frame().z().as_vec()),
        _ => None,
    };
    match (a, b) {
        (Surface::Plane(_), Surface::Plane(_)) => Some(0.0),
        (Surface::Plane(p), s) | (s, Surface::Plane(p)) => tilt(p.frame().z().as_vec(), axis(s)?),
        _ => None,
    }
}

impl<'a> Sides<'a> {
    /// The sides of edge `e`.
    ///
    /// # Errors
    ///
    /// [`TraceError::WedgeUnbounded`] for an edge without two pcurve uses;
    /// [`TraceError::NoEdge`] and the curve's.
    pub(crate) fn of(body: &'a Brep, e: EdgeId) -> Result<Self, TraceError> {
        let unbounded = TraceError::WedgeUnbounded { edge: e };
        let (_, [t0, t1]) = curve_of(body, e)?;
        let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
        let mut sides: Vec<(&Surface, &Curve2, Sense)> = Vec::with_capacity(2);
        for u in edge.uses() {
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return Err(unbounded);
            };
            sides.push((u.face().surface(), curve, u.sense()));
        }
        let [(s0, p0, e0), (s1, p1, e1)] = sides.as_slice() else {
            return Err(unbounded);
        };
        Ok(Self {
            faces: [(*s0, *p0), (*s1, *p1)],
            runs: [*e0, *e1],
            sign: if e0 == e1 { 1.0 } else { -1.0 },
            t: [t0.min(t1), t0.max(t1)],
            spread: spread(s0, s1).filter(|w| *w <= CONSTANT_SPREAD),
            hulls: Default::default(),
        })
    }

    /// Two faces given by hand, whose uses run against each other over `0..1`.
    #[cfg(test)]
    pub(crate) fn on(faces: [(&'a Surface, &'a Curve2); 2]) -> Self {
        Self {
            faces,
            runs: [Sense::Forward, Sense::Reversed],
            sign: -1.0,
            t: [0.0, 1.0],
            spread: None,
            hulls: Default::default(),
        }
    }

    /// The two faces' surfaces, each with the edge's pcurve on it.
    pub(crate) const fn faces(&self) -> [(&'a Surface, &'a Curve2); 2] {
        self.faces
    }

    /// Reads what the enclosures of the normals keep of the pcurves on procedural faces, the box of
    /// their poles, for a caller that pays: `pay` is told how many numbers are read next, before they
    /// are. Nothing where that is read.
    ///
    /// # Errors
    ///
    /// The one `pay` gives; that box is not kept then.
    pub(crate) fn read_hulls<E>(
        &self,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        for ((s, p), kept) in self.faces.iter().zip(&self.hulls) {
            if matches!(s, Surface::Procedural(_)) && kept.get().is_none() {
                let hull = pole_box(p, &mut pay)?;
                kept.get_or_init(|| hull);
            }
        }
        Ok(())
    }

    /// `of` the two faces, each with the edge's pcurve on it.
    pub(crate) fn meeting<T>(&self, of: impl FnOnce([(&Surface, &Curve2); 2]) -> T) -> T {
        of(self.faces)
    }

    /// How far, in radians, a chamfer of depth `d` (mm) has its feet run off to one side at `t`
    /// for `bend` (the edge's curvature vector as its curve gives it, whose unit direction is
    /// `along`) not being the one the two faces meet with there; the larger of the two feet's.
    /// `None` where a face has no normal or curvature at the point, or the faces are tangent.
    ///
    /// A foot held at `d` along a face runs along the edge at the rate `1 - d k`, `k` the edge's
    /// curvature towards the face, and leaves the face's tangent plane at the edge at the rate
    /// `d m`, `m` the face's own twist along the edge (its second form on `along` and the way into
    /// it): to first order in `d`, its path is turned from the edge's by `atan(d m / (1 - d k))`.
    /// The twist is the face's and does not know the edge's curve. `k` is read from the curve and
    /// from the faces, whose crossing bends by what makes its curvature along each normal that
    /// face's own (`k_n = II(T, T)`), and the two angles are compared.
    pub(crate) fn runs_off(
        &self,
        (t, side): (f64, Approach),
        (along, bend): (Vec3, Vec3),
        d: f64,
    ) -> Option<f64> {
        let read = |i: usize| {
            let (s, p) = *self.faces.get(i)?;
            let jet = p.jet::<1>(t, side);
            let (uv, way) = (jet.point, jet.d[0]);
            // the side of the face's own knot lines the edge runs on
            let on = |w: f64| match (side, w < 0.0) {
                (Approach::Above, false) | (Approach::Below, true) => Approach::Above,
                _ => Approach::Below,
            };
            let sides = [on(way.x), on(way.y)];
            let n = s.normal(uv, sides)?.as_vec();
            let run = if *self.runs.get(i)? == Sense::Forward {
                1.0
            } else {
                -1.0
            };
            let into = (n.cross(along) * run).normalized()?.as_vec();
            let bends = |w: Vec3| Some(s.normal_curvature(uv, sides, w)?.along);
            // by polarization: `II(T, w) = (k(T + w) - k(T - w)) / 2` for unit `T` square to `w`
            let twist = 0.5 * (bends(along + into)? - bends(along - into)?);
            Some((n, into, bends(along)?, twist))
        };
        let (n0, w0, a0, m0) = read(0)?;
        let (n1, w1, a1, m1) = read(1)?;
        let c = n0.dot(n1);
        let off = |w: Vec3, across: f64, [near, far]: [f64; 2], m: f64| {
            let own = (far - c * near) / across;
            let turn = |k: f64| fmath::atan2(d * m, 1.0 - d * k);
            (turn(bend.dot(w)) - turn(own)).abs()
        };
        let most = off(w0, n1.dot(w0), [a0, a1], m0).max(off(w1, n0.dot(w1), [a1, a0], m1));
        most.is_finite().then_some(most)
    }

    /// The wedge's cosine enclosed over the edge's parameters `[a, z]` (at `a` alone where
    /// `z <= a`), from the faces' normals over the box their pcurves reach there; `[-1, 1]`
    /// where a normal is not enclosed clear of zero length. One budget unit, two where the
    /// pair has a spread.
    fn cos_over(&self, a: f64, z: f64, budget: &mut Budget) -> Result<Ivl, TraceError> {
        let c = self.cos_over_box(a, z, budget)?;
        // perf: a plane and a plane, or an axial surface square to it: the cosine at the
        // piece's start widened by the pair's spread ([`spread`]) holds it too, so the two
        // enclosures' common part does, and a rim's constant wedge is not halved to
        // [`MAX_PIECES`] on its faces' enclosures, which narrow only with the piece (row
        // PF4182); a pair whose cosine varies has no spread here and reads its boxes alone
        let Some(w) = self.spread.filter(|_| a < z) else {
            return Ok(c);
        };
        let at = self.cos_over_box(a, a, budget)?;
        if at == Ivl::new(-1.0, 1.0) {
            return Ok(c);
        }
        let read = at + Ivl::new(-w, w);
        let (lo, hi) = (c.lo.max(read.lo), c.hi.min(read.hi));
        Ok(if lo <= hi { Ivl::new(lo, hi) } else { c })
    }

    /// Whether the faces are proved to fold by more than `fold` (radians, off running straight
    /// on into each other) at every one of the edge's parameters `[a, z]` (at `a` alone where
    /// `z <= a`), by either of two bounds: the wedge below `pi - fold`, as its cosine is above
    /// `fold^2 / 2 - 1 >= -cos fold`; or its sine above `fold >= sin fold`, from the normals'
    /// cross product. The cosine alone does not show it over a knot line where a net's speed
    /// jumps, however short the piece: the normals' lengths on its two sides do not cancel
    /// there, where their directions still stand apart. A cusp is no straight run on (its wedge
    /// is 0). `false` proves nothing.
    ///
    /// # Errors
    ///
    /// A spent budget.
    pub(crate) fn sharp_over(
        &self,
        a: f64,
        z: f64,
        fold: f64,
        budget: &mut Budget,
    ) -> Result<bool, TraceError> {
        let least = round_up(round_up(round_up(fold * fold) * 0.5) - 1.0);
        if self.cos_over(a, z, budget)?.lo > least {
            return Ok(true);
        }
        budget.charge(1)?;
        let Some([n0, n1]) = self.normals_over(a, z) else {
            return Ok(false);
        };
        let (cross, lengths) = (length(n0.cross(n1)), length(n0) * length(n1));
        Ok(cross.lo > round_up(fold * lengths.hi))
    }

    /// [`Sides::cos_over`] from the faces' normals over the box their pcurves reach alone.
    fn cos_over_box(&self, a: f64, z: f64, budget: &mut Budget) -> Result<Ivl, TraceError> {
        budget.charge(1)?;
        // a piece whose normals are not enclosed clear of zero length holds every cosine:
        // it is halved until they are, or the search ends
        let anything = Ivl::new(-1.0, 1.0);
        let Some([n0, n1]) = self.normals_over(a, z) else {
            return Ok(anything);
        };
        let (l0, l1) = (length(n0), length(n1));
        if !(l0.lo > 0.0 && l1.lo > 0.0) {
            return Ok(anything);
        }
        let c = n0.dot(n1) / (l0 * l1);
        Ok(if self.sign > 0.0 { c } else { -c })
    }

    /// The faces' natural normals over the box their pcurves reach over the edge's parameters
    /// `[a, z]` (at `a` alone where `z <= a`); `None` where one is not enclosed.
    fn normals_over(&self, a: f64, z: f64) -> Option<[Vec3<Ivl>; 2]> {
        let normal = |(s, p): (&Surface, &Curve2), hull: &OnceCell<Option<[Ivl; 2]>>| {
            let uv = if a < z {
                p.enclose_over(a, z)
            } else {
                p.point_over(Ivl::from(a))
            };
            let box_of = |x: Ivl| Extent1d::new(x.lo, x.hi);
            let uv = match s {
                Surface::Procedural(_) => {
                    let hull = hull.get_or_init(|| {
                        let Ok(hull) = pole_box(p, &mut |_| Ok::<_, Infallible>(()));
                        hull
                    });
                    hull.map_or(uv, |hull| on_poles(hull, uv))
                }
                _ => uv,
            };
            s.normal_direction_over(Extent2d::from_intervals(box_of(uv.x)?, box_of(uv.y)?))
        };
        let ([a, b], [on_a, on_b]) = (self.faces, &self.hulls);
        Some([normal(a, on_a)?, normal(b, on_b)?])
    }
}

/// The shortest piece [`keeps_side`] and [`PastEnd::reach`] halve to, of the edge's interval.
const LEAST_PIECE: f64 = 1.0 / 67_108_864.0;

/// Proves that the wedge between the faces of edge `e` does not turn over along it: `(n_0 x
/// n_1) . C'` keeps one sign, with `n_k` the faces' normals at the edge's own points (enclosed
/// over the box their pcurves reach) and `C'` the edge's derivative. A chamfer held from the
/// edge ([`scx_surface::blend::Size::Chords`]) asks this of its edge once, in place of the
/// test a chamfer of held setbacks asks of its feet at every span (`Tracer::in_wedge`, row
/// `PF6216`).
///
/// Halved where a piece does not settle the sign, until [`MAX_PIECES`] are read or a piece is
/// [`LEAST_PIECE`] of the edge. At an end where the crease closes the product falls to zero, and
/// no enclosure settles its sign there: such a piece is settled by its slope
/// ([`Sides::closing`]), never by how short it is. Whether an end was: where none is, the faces
/// are proved to cross at every point of the edge.
///
/// perf: kept on `body` for the next that asks ([`Brep::edge_side`]), who is charged the same: a contact
/// looked for station by station asks it of its edge again for every one.
///
/// # Errors
///
/// [`TraceError::LeavesWedge`], `turns` where two pieces are proved of opposite signs, not
/// where a piece does not settle; as [`Sides::of`]; the budget's (one unit per enclosure) and a
/// stop.
pub(crate) fn keeps_side(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    if let Some(kept) = body.edge_side(e) {
        stop.check()?;
        budget.charge(kept.work)?;
        return kept.closes.map_err(|EdgeTurn { over, turns }| {
            let t = over;
            TraceError::LeavesWedge { edge: e, t, turns }
        });
    }
    let before = budget.used();
    let sides = Sides::of(body, e)?;
    let (curve, _) = curve_of(body, e)?;
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    // in the order of `Sides::t`: the edge's interval runs from its start to its end
    let ends = [edge.start().point(), edge.end().point()];
    let zone = body.resolution().zone().mm();
    let found = sides.keep_side(e, curve, (ends, zone), budget, stop);
    let closes = match found {
        Ok(closes) => Ok(closes),
        Err(TraceError::LeavesWedge { t, turns, .. }) => Err(EdgeTurn { over: t, turns }),
        // cut short: nothing is known
        Err(_) => return found,
    };
    let work = budget.used() - before;
    body.keep_edge_side(e, EdgeSide { closes, work });
    found
}

/// Whether the two faces of the edges `[a, b]`, which a seam parts at the vertex `a` ends and `b`
/// starts at, are proved to cross at both ends of each, by more than the angle of a smooth joint
/// ([`PARALLEL_ANGLE_RAD`]), and with one side on both edges beside that vertex (row `PF7118`). A
/// round or a chamfer over the two as one edge is then no blend that closes to a point at an end
/// or at the seam, and the proofs of side [`keeps_side`] makes on each edge by itself are of one
/// side: it lets the sign change only within the body's zone of a vertex, and the side read here
/// holds from the vertex to a point farther off than that. `false` where any of it is not proved.
///
/// The two edges run along one curve and list the same faces in the same order, each used the
/// same way ([`crate::link_edge::LinkEdge::of`]), so the two signs are of one product.
///
/// # Errors
///
/// As [`Sides::of`], but for an edge without two pcurve uses; the budget's (one unit per
/// enclosure) and a stop.
pub(crate) fn crosses_through(
    body: &Brep,
    [a, b]: [EdgeId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let zone = body.resolution().zone().mm();
    let mut side = [None; 2];
    for ((e, at_end), side) in [(a, true), (b, false)].into_iter().zip(&mut side) {
        let sides = match Sides::of(body, e) {
            Err(TraceError::WedgeUnbounded { .. }) => return Ok(false),
            sides => sides?,
        };
        budget.charge(2)?;
        if !sides.t.iter().all(|t| sides.crosses_at(*t)) {
            return Ok(false);
        }
        let (curve, _) = curve_of(body, e)?;
        let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
        let joint = if at_end { edge.end() } else { edge.start() };
        *side = sides.side_beside(curve, at_end, (joint.point(), zone), budget, stop)?;
    }
    let [a, b] = side;
    Ok(a.is_some() && a == b)
}

impl Sides<'_> {
    /// Whether the faces are proved to cross at the edge's parameter `t` by more than
    /// [`PARALLEL_ANGLE_RAD`]. Neither tangent faces nor a cusp's do.
    fn crosses_at(&self, t: f64) -> bool {
        self.normals_over(t, t).is_some_and(|[n0, n1]| {
            let least = round_up(PARALLEL_ANGLE_RAD * (length(n0) * length(n1)).hi);
            length(n0.cross(n1)).lo > least
        })
    }

    /// The side the wedge is proved to have from the edge's last parameter (`at_end`), else its
    /// first, to a point of it farther than `zone` (mm) from `vertex`, the vertex there: the
    /// longest of the edge's halves toward that end whose one enclosure settles it. `None` where
    /// none so long does.
    fn side_beside(
        &self,
        curve: &Curve,
        at_end: bool,
        (vertex, zone): (Point3, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, TraceError> {
        let [mut a, mut z] = self.t;
        loop {
            stop.check()?;
            budget.charge(1)?;
            let inner = if at_end { a } else { z };
            let p = curve
                .jet_over::<Ivl, 0>(Ivl::from(inner), Approach::Above)
                .point;
            let clear = length(p - lift_point(vertex)).lo > zone;
            let tangent = curve.enclose_jet_over(a, z).d[0];
            let side = (self.normals_over(a, z)).and_then(|[n0, n1]| wedge_sign(n0, n1, tangent));
            if side.is_some() || !clear {
                return Ok(side.filter(|_| clear));
            }
            let m = 0.5 * (a + z);
            if !(a < m && m < z) {
                return Ok(None);
            }
            if at_end {
                a = m;
            } else {
                z = m;
            }
        }
    }

    /// [`keeps_side`] of the edge `e` on `curve`, from the first of its vertices to the second, in
    /// a body whose points closer than `zone` (mm) are one.
    fn keep_side(
        &self,
        e: EdgeId,
        curve: &Curve,
        ([v0, v1], zone): ([Point3; 2], f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let [t0, t1] = self.t;
        let mut closes = false;
        let least = LEAST_PIECE * (t1 - t0);
        let leaves = |t, turns| TraceError::LeavesWedge { edge: e, t, turns };
        let mut side: Option<bool> = None;
        let mut unsettled: Option<[f64; 2]> = None;
        let mut pieces = vec![[t0, t1]];
        let mut read = 0_usize;
        while let Some([a, z]) = pieces.pop() {
            read += 1;
            stop.check()?;
            budget.charge(1)?;
            let tangent = curve.enclose_jet_over(a, z).d[0];
            let mut sign = self
                .normals_over(a, z)
                .and_then(|[n0, n1]| wedge_sign(n0, n1, tangent));
            // a piece at one end of the edge, where the crease may close
            if sign.is_none() && (a == t0) != (z == t1) {
                budget.charge(3)?;
                let (ends, vertex) = if a == t0 { ([a, z], v0) } else { ([z, a], v1) };
                sign = self.closing(curve, ends, vertex, zone);
                closes |= sign.is_some();
            }
            match (sign, side) {
                (Some(s), Some(first)) if s != first => return Err(leaves([a, z], true)),
                (Some(s), _) => side = Some(s),
                (None, _) => {
                    let m = 0.5 * (a + z);
                    if z - a > least && read <= MAX_PIECES && a < m && m < z {
                        pieces.push([m, z]);
                        pieces.push([a, m]);
                    } else {
                        unsettled = Some([a, z]);
                    }
                }
            }
        }
        // read last: a turn proved elsewhere on the edge refuses the input
        unsettled.map_or(Ok(closes), |t| Err(leaves(t, false)))
    }

    /// The side the wedge keeps over the piece from the edge's end `end` to `inner`, where the
    /// crease may close at `end` (row `PF6216`). With `f = (N_0 x N_1) . C'`, `N_k` the faces'
    /// `S_u x S_v` at the pcurves' points: `f'` proved of one sign over the piece makes `f`
    /// monotone there, so with `f` proved nonzero at `inner` it passes zero at most once, and
    /// only toward `end`. Where it falls toward `end`, `f` enclosed at `end` reaches at most
    /// some `h` past zero, so the crossing, if there is one, lies within `h / min |f'|` of `end`
    /// in the parameter. The crossing is let stand only where every point of that stretch of the
    /// edge is proved nearer than `zone` to `vertex`, the body's own vertex there: the stretch's
    /// length and how far the curve's end stands from the vertex ([`Sides::turned`]). It is then
    /// inside the vertex, whose points are one point in the body, and there is no edge between
    /// the crossing and the vertex to chamfer. `None` where any of it is not proved: a longer
    /// stretch turned over is no closing.
    fn closing(&self, curve: &Curve, ends: [f64; 2], vertex: Point3, zone: f64) -> Option<bool> {
        let (side, turned) = self.turned(curve, ends, vertex)?;
        turned.is_none_or(|far| far < zone).then_some(side)
    }

    /// The side the wedge has at `inner`, and an upper bound on how far from `vertex` the edge may
    /// have the other one, between `inner` and `end`: `None` where it has it nowhere there.
    fn turned(
        &self,
        curve: &Curve,
        [end, inner]: [f64; 2],
        vertex: Point3,
    ) -> Option<(bool, Option<f64>)> {
        let [_, slope] = self.product_over(curve, end.min(inner), end.max(inner))?;
        let [at_inner, _] = self.product_over(curve, inner, inner)?;
        let [at_end, _] = self.product_over(curve, end, end)?;
        let side = sign_of(at_inner)?;
        // rising away from the end
        let rises = sign_of(slope)? == (inner > end);
        let past = if side { -at_end.lo } else { at_end.hi };
        // the product grows toward the end, or does not reach zero: it keeps the inner end's sign
        if rises != side || past < 0.0 {
            return Some((side, None));
        }
        let speed = length(curve.enclose_jet_over(end.min(inner), end.max(inner)).d[0]);
        let stretch = Ivl::from(past) / Ivl::from(slope.mig()) * speed;
        let at = curve
            .jet_over::<Ivl, 0>(Ivl::from(end), Approach::Above)
            .point;
        let gap = length(at - lift_point(vertex));
        Some((side, Some((stretch + gap).hi)))
    }

    /// `f = (N_0 x N_1) . C'` and its derivative over the edge's parameters `[a, z]` (at `a`
    /// alone where `z <= a`), each enclosed; `None` where a face has no second partials
    /// enclosed there.
    fn product_over(&self, curve: &Curve, a: f64, z: f64) -> Option<[Ivl; 2]> {
        let t = Ivl::new(a, z.max(a));
        let normal = |s: &Surface, p: &Curve2| {
            let p = if a < z {
                p.enclose_jet_over(a, z)
            } else {
                p.jet_over::<Ivl, 1>(t, Approach::Above)
            };
            let box_of = |x: Ivl| Extent1d::new(x.lo, x.hi);
            let uv = Extent2d::from_intervals(box_of(p.point.x)?, box_of(p.point.y)?);
            let j = s.swept_jet_over(uv)?;
            let along = |x: Vec3<Ivl>, y: Vec3<Ivl>| x * p.d[0].x + y * p.d[0].y;
            let n = j.su.cross(j.sv);
            let dn = along(j.suu, j.suv).cross(j.sv) + j.su.cross(along(j.suv, j.svv));
            Some((n, dn))
        };
        let [(s0, p0), (s1, p1)] = self.faces;
        let ((n0, d0), (n1, d1)) = (normal(s0, p0)?, normal(s1, p1)?);
        let c = curve.enclose_derivs_over::<2>(t);
        let n = n0.cross(n1);
        let f = n.dot(c.d[0]);
        let df = (d0.cross(n1) + n0.cross(d1)).dot(c.d[0]) + n.dot(c.d[1]);
        (f.is_finite() && df.is_finite()).then_some([f, df])
    }
}

/// The wedge a chamfer held from an edge ([`scx_surface::blend::Size::Chords`]) starts in,
/// followed past one end of the edge, where [`keeps_side`] does not read (row `PF6216`). There
/// each section starts on two faces: the next link's where the run rolled off it, else the
/// edge's own, carried on ([`Start`]), whose surface the spine may leave. `(n_0 x n_1) . C'` is
/// read with their normals where the sections start ([`Begins`]) and must keep the sign it has at
/// the edge's end. A face rolled off is turned to agree with the edge's own there, where the two
/// are tangent (its natural normal may point the other way).
///
/// Each start is followed from the edge's end outward, never found anew ([`Foot::follow`]): a
/// face that comes near the spine twice is read on the sheet the chamfer starts on. So the
/// proof runs from the end outward without a gap, one span of the march after the other
/// ([`PastEnd::reach`]).
pub(crate) struct PastEnd {
    edge: EdgeId,
    starts: [Start; 2],
    joint: f64,
    /// The starts at the edge's end.
    first: [Foot; 2],
    /// The pieces proved, from the edge's end outward, each meeting the one before it.
    proved: Vec<Proved>,
    /// The sign to keep, in `starts`' order and natural normals.
    side: bool,
    /// Whether it runs on past the edge's greater end.
    after: bool,
    least: f64,
    /// How far the edge may stand from its faces.
    near: f64,
}

/// A piece [`PastEnd::reach`] proved.
#[derive(Clone, Copy)]
struct Proved {
    /// The end nearer the edge, and the other one.
    t: [f64; 2],
    /// The starts anywhere in it, and at its far end.
    over: [Foot; 2],
    end: [Foot; 2],
}

/// The face a section past an edge's end starts on ([`PastEnd`]).
#[derive(Clone)]
pub(crate) struct Start {
    /// Its surface.
    pub(crate) surface: Arc<Surface>,
    /// Where it is the next link's, rolled off across a seam: its parameters at the vertex, from
    /// the next edge's own use, which holds the spine there. `None` for the edge's own face,
    /// whose use on the edge gives them.
    pub(crate) led: Option<Point2>,
    /// Whether it is a face rolled off, which holds the spine as far as the sections start on it:
    /// the next link's past the edge's end, or the edge's own along a roll-on piece.
    pub(crate) holds: bool,
}

/// The points of a run's feet, enclosed: of side `k` (0 or 1) over spine parameters `[a, z]`.
pub(crate) type FeetOver<'a> = &'a dyn Fn(usize, [f64; 2]) -> Option<Vec3<Ivl>>;

/// The feet of the sections of `span` on `surfaces` ([`FeetOver`]): the stored rail over the
/// part, by its Bézier points there, as far round it as the feet may stand.
pub(crate) fn feet_over(
    span: &RailSpan,
    surfaces: [&Surface; 2],
    k: usize,
    [a, z]: [f64; 2],
) -> Option<Vec3<Ivl>> {
    let [t0, t1] = span.t();
    let part = |t: f64| (Ivl::from(t) - Ivl::from(t0)) / (Ivl::from(t1) - Ivl::from(t0));
    let ends = [part(a), part(z)];
    let [u, v] = [|p: Point2| p.x, |p: Point2| p.y].map(|of: fn(Point2) -> f64| -> Option<Ivl> {
        let b = span.controls().get(k)?.map(|p| Ivl::from(of(p)));
        // the blossom at the part's ends: its Bézier points
        let blossom = |s: [Ivl; 3]| {
            let mut b = b.to_vec();
            for s in s {
                b = b
                    .windows(2)
                    .filter_map(|w| Some(*w.first()? + (*w.last()? - *w.first()?) * s))
                    .collect();
            }
            b.first().copied()
        };
        let [s0, s1] = ends;
        let first = blossom([s0, s0, s0])?;
        [[s0, s0, s1], [s0, s1, s1], [s1, s1, s1]]
            .into_iter()
            .try_fold(first, |hull, s| Some(hull.hull(blossom(s)?)))
    });
    let off = |i: usize| span.deviation().get(2 * k + i).map(|&d| Ivl::new(-d, d));
    let uv = [u? + off(0)?, v? + off(1)?];
    surfaces.get(k)?.jet1_over(box_of(uv)?).map(|j| j.p)
}

/// Where a section starts on its face, at spine parameters enclosed.
///
/// The station holds a foot `F` at its distance along its face's section, whose length it reads
/// from the spine's point `c` as a graph over the chord `e = F - c`
/// (`scx_surface::blend::station`'s `section_arc`): the section's point at `tau` solves
/// `(S - c) . D = 0`, `(S - c) . e = tau |e|^2`, `D` the spine's derivative, so the section
/// starts at `tau = 0`. That is `c` itself where `c` is on the face, and a point beside it
/// where the spine has left the face.
#[derive(Clone, Copy)]
struct Begins {
    /// The spine's point.
    c: Point3<Ivl>,
    /// `D` and `e`. `None` on a face rolled off, whose chord to the seam shrinks to nothing at
    /// the vertex: the face holds the spine, so the section starts at `c`, read as its foot
    /// along the face's normal, `(S - c) . S_u = (S - c) . S_v = 0`.
    across: Option<[Vec3<Ivl>; 2]>,
}

impl PastEnd {
    /// The wedge at the edge's end at `joint`, to be followed over the spine beyond it (`after`
    /// its greater end; the edge's own parameter there is the second of `e`), along a run whose feet are `feet`. `starts` are in the edge's uses'
    /// order, or swapped where `swapped`.
    ///
    /// # Errors
    ///
    /// [`TraceError::LeavesWedge`] at the end, not `turns`, where a face's parameters are not
    /// proved there or the crease is closed: it has no wedge to run on; as [`Sides::of`]; the
    /// budget's.
    pub(crate) fn new(
        body: &Brep,
        (e, own_t): (EdgeId, f64),
        spine: &Spine,
        (joint, after): (f64, bool),
        (starts, swapped): ([Start; 2], bool),
        feet: FeetOver<'_>,
        budget: &mut Budget,
    ) -> Result<Self, TraceError> {
        let at = || TraceError::LeavesWedge {
            edge: e,
            t: [joint; 2],
            turns: false,
        };
        let sides = Sides::of(body, e)?;
        // how far the edge, so its end, may stand from its faces
        let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
        let near = accuracy(body, edge);
        budget.charge(3)?;
        let own = sides.normals_over(own_t, own_t).ok_or_else(at)?;
        // the edge's own tangent there, from its own side: the spine may only be tangent to it
        let (from, on) = if after {
            (Approach::Below, Approach::Above)
        } else {
            (Approach::Above, Approach::Below)
        };
        let here = spine.jet_over::<1>(Ivl::from(joint), from);
        let mut side = wedge_sign(own[0], own[1], here.d[0]).ok_or_else(at)?;
        // the run's first section past the end
        let here = spine.jet_over::<1>(Ivl::from(joint), on);
        let uses = if swapped { [1, 0] } else { [0, 1] };
        side ^= swapped;
        let mut first = Vec::with_capacity(2);
        for (k, (start, of)) in starts.iter().zip(uses).enumerate() {
            let (Some((_, pcurve)), Some(own)) = (sides.faces.get(of), own.get(of)) else {
                return Err(at());
            };
            let uv = match start.led {
                Some(uv) => Point2::new(Ivl::from(uv.x), Ivl::from(uv.y)),
                None => pcurve.point_over(Ivl::from(own_t)),
            };
            let begins = start
                .begins(here.point, here.d[0], k, [joint; 2], feet)
                .ok_or_else(at)?;
            // the vertex is on the face: its foot starts the right sheet
            let on = Foot([uv.x, uv.y])
                .follow(&start.surface, &begins, &begins)
                .filter(|f| f.off <= near)
                .ok_or_else(at)?;
            if start.led.is_some() {
                side ^= !sign_of(on.normal.dot(*own)).ok_or_else(at)?;
            }
            first.push(on.end);
        }
        Ok(Self {
            edge: e,
            starts,
            joint,
            first: <[Foot; 2]>::try_from(first).map_err(|_| at())?,
            proved: Vec::new(),
            side,
            after,
            least: LEAST_PIECE * (sides.t[1] - sides.t[0]),
            near,
        })
    }

    /// The starts at the far end of what is proved, by their enclosed parameters.
    #[cfg(test)]
    pub(crate) fn proved_out_to(&self) -> Option<(f64, [[Ivl; 2]; 2])> {
        let last = self.proved.last()?;
        Some((last.t[1], last.end.map(|Foot(uv)| uv)))
    }

    /// Whether it follows these faces.
    pub(crate) fn starts_on(&self, starts: &[Start; 2]) -> bool {
        self.starts.iter().zip(starts).all(|(a, b)| {
            a.led == b.led
                && a.holds == b.holds
                && (Arc::ptr_eq(&a.surface, &b.surface) || a.surface == b.surface)
        })
    }

    /// The starts at `t`, enclosed, and the pieces proved up to it alone kept; whether `t` lies
    /// inside a piece, so that they are enclosed only as anywhere over it. `None` where `t` lies
    /// past what is proved.
    fn back_to(&mut self, t: f64) -> Option<([Foot; 2], bool)> {
        if t == self.joint {
            self.proved.clear();
            return Some((self.first, false));
        }
        let holds = |p: &Proved| {
            let [near, far] = p.t;
            (t - near) * (far - t) >= 0.0
        };
        let k = self.proved.iter().position(holds)?;
        self.proved.truncate(k + 1);
        let last = self.proved.last_mut()?;
        let inside = last.t[1] != t;
        if inside {
            // inside the piece: anywhere the starts are over it
            last.t[1] = t;
            last.end = last.over;
        }
        Some((last.end, inside))
    }

    /// Proves the wedge kept over the run's span from `near` to `to`, whose feet are `feet`,
    /// followed from where it is proved at `near`: a march that tries a span again, or goes on
    /// from inside one, is read from there. Halved as [`keeps_side`] halves, each piece followed
    /// from the one before it.
    ///
    /// # Errors
    ///
    /// [`TraceError::LeavesWedge`] at the piece, `turns` where its sign is proved the other one,
    /// and where nothing is proved out to `near`; the budget's and a stop. What was proved
    /// before the piece is kept.
    pub(crate) fn reach(
        &mut self,
        spine: &Spine,
        [near, to]: [f64; 2],
        feet: FeetOver<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), TraceError> {
        let edge = self.edge;
        let leaves = |near: f64, far: f64, turns| TraceError::LeavesWedge {
            edge,
            t: [near.min(far), near.max(far)],
            turns,
        };
        if to == near || (to > near) != self.after {
            return Ok(());
        }
        let (mut at, inside) = self.back_to(near).ok_or_else(|| leaves(near, to, false))?;
        if inside {
            budget.charge(2)?;
            let leaving = if self.after {
                Approach::Above
            } else {
                Approach::Below
            };
            let on = spine.jet_over::<1>(Ivl::from(near), leaving);
            for (k, (at, start)) in at.iter_mut().zip(&self.starts).enumerate() {
                if let Some(b) = start.begins(on.point, on.d[0], k, [near; 2], feet) {
                    *at = at.narrowed(&start.surface, &b);
                }
            }
        }
        let mut unsettled: Option<[f64; 2]> = None;
        // each from the end nearer the edge, the nearest last
        let mut pieces = vec![[near, to]];
        let mut read = 0_usize;
        while let Some([near, far]) = pieces.pop() {
            read += 1;
            stop.check()?;
            budget.charge(2)?;
            let sections = Sections::over(spine, [near, far]);
            let read_on = self.follow(&at, &sections, feet);
            let sign = read_on
                .as_ref()
                .and_then(|[f0, f1]| wedge_sign(f0.normal, f1.normal, sections.d));
            if sign.is_some_and(|s| s != self.side) {
                return Err(leaves(near, far, true));
            }
            let m = 0.5 * (near + far);
            let split = (far - near).abs() > self.least
                && read <= MAX_PIECES
                && near.min(far) < m
                && m < near.max(far);
            match read_on {
                None if split => pieces.extend([[m, far], [near, m]]),
                // nothing beyond a piece not followed is known to be on the same sheet
                None => {
                    let [near, far] = unsettled.unwrap_or([near, far]);
                    return Err(leaves(near, far, false));
                }
                Some(_) if sign.is_none() && split => pieces.extend([[m, far], [near, m]]),
                Some(on) => {
                    at = [on[0].end, on[1].end];
                    if sign.is_none() {
                        unsettled = unsettled.or(Some([near, far]));
                    } else if unsettled.is_none() {
                        self.proved.push(Proved {
                            t: [near, far],
                            over: [on[0].over, on[1].over],
                            end: at,
                        });
                    }
                }
            }
        }
        // read last, as in [`keeps_side`]: a turn proved farther on refuses the input
        unsettled.map_or(Ok(()), |[near, far]| Err(leaves(near, far, false)))
    }

    /// Both starts followed over a piece from `at`, its near end's.
    fn follow(
        &self,
        at: &[Foot; 2],
        sections: &Sections,
        feet: FeetOver<'_>,
    ) -> Option<[Followed; 2]> {
        let follow = |k: usize| {
            let start = self.starts.get(k)?;
            let [near, far] = sections.t;
            let (a, z) = (near.min(far), near.max(far));
            let over = start.begins(sections.c, sections.d, k, [a, z], feet)?;
            let end = start.begins(sections.at.point, sections.at.d[0], k, [far; 2], feet)?;
            let on = at.get(k)?.follow(&start.surface, &over, &end)?;
            // a face rolled off holds the spine; where it does not, its start is not known
            (!start.holds || on.off <= self.near).then_some(on)
        };
        Some([follow(0)?, follow(1)?])
    }
}

/// The section planes over a piece of the spine, and at its far end as the piece reaches it.
struct Sections {
    t: [f64; 2],
    c: Point3<Ivl>,
    d: Vec3<Ivl>,
    at: CurveJet<1, Ivl>,
}

impl Sections {
    fn over(spine: &Spine, [near, far]: [f64; 2]) -> Self {
        let over = spine.enclose_jet_over(near.min(far), near.max(far));
        let arriving = if far > near {
            Approach::Below
        } else {
            Approach::Above
        };
        Self {
            t: [near, far],
            c: over.point,
            d: over.d[0],
            at: spine.jet_over::<1>(Ivl::from(far), arriving),
        }
    }
}

impl Start {
    /// Where the sections through `c` square to `d`, over the parameters `t`, start on side `k`.
    fn begins(
        &self,
        c: Point3<Ivl>,
        d: Vec3<Ivl>,
        k: usize,
        t: [f64; 2],
        feet: FeetOver<'_>,
    ) -> Option<Begins> {
        let across = if self.holds {
            None
        } else {
            Some([d, feet(k, t)? - Vec3::new(c.x, c.y, c.z)])
        };
        Some(Begins { c, across })
    }
}

/// How often [`Foot::follow`]'s box is grown before it gives up.
const GROWN: usize = 6;

/// How often [`Foot::narrowed`] reads its box again at most.
const NARROWED: usize = 8;

/// The inverse of the middle of the Jacobian `j`, by rows.
fn inverse(j: [[Ivl; 2]; 2]) -> Option<[[Ivl; 2]; 2]> {
    let [[a, b], [c, d]] = j.map(|r| r.map(Ivl::mid));
    let det = a * d - b * c;
    let y = [[d / det, -b / det], [-c / det, a / det]];
    y.iter()
        .flatten()
        .all(|x| x.is_finite())
        .then(|| y.map(|r| r.map(Ivl::from)))
}

/// The matrix `y` (by rows) times `g`.
fn times(y: [[Ivl; 2]; 2], g: [Ivl; 2]) -> [Ivl; 2] {
    y.map(|r| r[0] * g[0] + r[1] * g[1])
}

/// The parameters of a section's start on its face ([`Begins`]), enclosed.
#[derive(Debug, Clone, Copy)]
struct Foot([Ivl; 2]);

/// What [`Foot::follow`] proves of a piece.
struct Followed {
    /// The surface's normal at the starts over the piece.
    normal: Vec3<Ivl>,
    /// The starts anywhere in the piece, and at its far end.
    over: Foot,
    end: Foot,
    /// How far the far end's start stands from the spine's point there, at most.
    off: f64,
}

/// `(u, v)` as a box.
fn box_of([u, v]: [Ivl; 2]) -> Option<Extent2d> {
    let side = |x: Ivl| Extent1d::new(x.lo, x.hi);
    Some(Extent2d::from_intervals(side(u)?, side(v)?))
}

fn lift_point(p: Point3) -> Point3<Ivl> {
    Point3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z))
}

impl Begins {
    /// The equations' values `g` at a point `p` of the surface whose partials are `su`, `sv`.
    fn value(&self, p: Vec3<Ivl>, [su, sv]: [Vec3<Ivl>; 2]) -> [Ivl; 2] {
        let q = p - Vec3::new(self.c.x, self.c.y, self.c.z);
        let [a, b] = self.across.unwrap_or([su, sv]);
        [q.dot(a), q.dot(b)]
    }

    /// `g` and its Jacobian, by rows, over the box `uv` of `s`.
    fn over(&self, s: &Surface, uv: Extent2d) -> Option<([Ivl; 2], [[Ivl; 2]; 2])> {
        if let Some([d, e]) = self.across {
            let j = s.jet1_over(uv)?;
            let rows = [d, e].map(|a| [j.su.dot(a), j.sv.dot(a)]);
            return Some((self.value(j.p, [j.su, j.sv]), rows));
        }
        let j = s.swept_jet_over(uv)?;
        let q = j.p - Vec3::new(self.c.x, self.c.y, self.c.z);
        let m = j.su.dot(j.sv) + q.dot(j.suv);
        let rows = [
            [j.su.dot(j.su) + q.dot(j.suu), m],
            [m, j.sv.dot(j.sv) + q.dot(j.svv)],
        ];
        Some((self.value(j.p, [j.su, j.sv]), rows))
    }
}

impl Foot {
    /// This foot, which holds the start `begins` states on `s`, enclosed more closely: each
    /// Krawczyk box `m - Y g(m) + (1 - Y g'(X)) (X - m)` holds every zero of `g` in `X`, so
    /// what it shares with `X` holds this one. As it is where a box does not read.
    fn narrowed(self, s: &Surface, begins: &Begins) -> Self {
        let once = |x: [Ivl; 2]| {
            let m = x.map(Ivl::mid);
            let (g, j) = begins.over(s, Extent2d::from_point(Point2::new(m[0], m[1]))?)?;
            let y = inverse(j)?;
            let step = times(y, g);
            let (_, j) = begins.over(s, box_of(x)?)?;
            let off = [x[0] - Ivl::from(m[0]), x[1] - Ivl::from(m[1])];
            let moved = times(y, times(j, off));
            let k = [0, 1].map(|i: usize| -> Option<Ivl> {
                let (x, off) = (x.get(i)?, off.get(i)?);
                let k = Ivl::from(*m.get(i)?) - *step.get(i)? + (*off - *moved.get(i)?);
                let (lo, hi) = (k.lo.max(x.lo), k.hi.min(x.hi));
                (lo <= hi).then(|| Ivl::new(lo, hi))
            });
            let [u, v] = k;
            Some([u?, v?])
        };
        let mut x = self.0;
        for _ in 0..NARROWED {
            match once(x) {
                Some(k) if k != x => x = k,
                _ => break,
            }
        }
        Self(x)
    }

    /// The starts of the sections `over` a piece that runs from this one to `end`, on `s`.
    /// `None` where they are not proved to run on from this one without a break.
    ///
    /// They are the zeros of `g`, the section's own equations ([`Begins`]): the same functions of
    /// the spine's parameter in every piece, whatever box or preconditioner proves them. Where
    /// the Krawczyk box `K = m - Y g(m) + (1 - Y g'(X)) (X - m)` lies inside `X`, `Y` the inverse
    /// of `g'` at `m`, `g` has exactly one zero in `X` for each parameter of the piece, it lies in
    /// `K`, and it moves without a jump along the piece. `X` is taken to hold this foot, which
    /// holds the piece before's zero at the parameter the two share: so that zero is the one in
    /// `X`, and along this piece the zeros are those that run on from it. Another sheet's lie
    /// outside `X`.
    ///
    /// `X` is not cut to a NURBS surface's domain, on whose boundary an edge of a face often
    /// runs: past it the surface is its end pieces' polynomials carried on, the ones the
    /// traces read there, so the enclosures and the proof are of one smooth map through the
    /// boundary.
    fn follow(&self, s: &Surface, over: &Begins, end: &Begins) -> Option<Followed> {
        let at = |m: [f64; 2]| over.over(s, Extent2d::from_point(Point2::new(m[0], m[1]))?);
        // `m` a step of Newton from this foot toward the piece's middle
        let mut m = self.0.map(Ivl::mid);
        let (g, j) = at(m)?;
        let step = times(inverse(j)?, g);
        m = [m[0] - step[0].mid(), m[1] - step[1].mid()];
        let (g, j) = at(m)?;
        let y = inverse(j)?;
        // the equations at `m`, over the piece and at its far end
        let there = s.jet1_over(Extent2d::from_point(Point2::new(m[0], m[1]))?)?;
        let g_end = end.value(there.p, [there.su, there.sv]);
        let steps = [g, g_end].map(|g| times(y, g).map(|x| -x));
        let shift = |x: [Ivl; 2]| [Ivl::from(m[0]) + x[0], Ivl::from(m[1]) + x[1]];
        // the Krawczyk boxes about `m`, of the piece and of its far end, over the box `m + x`
        let image = |x: [Ivl; 2]| {
            let (_, j) = over.over(s, box_of(shift(x))?)?;
            let one = Ivl::from(1.0);
            let y_j = |r: usize, c: usize| {
                let (r, [j0, j1]) = (y.get(r)?, j);
                Some(r[0] * *j0.get(c)? + r[1] * *j1.get(c)?)
            };
            let rest = [
                (one - y_j(0, 0)?) * x[0] - y_j(0, 1)? * x[1],
                (one - y_j(1, 1)?) * x[1] - y_j(1, 0)? * x[0],
            ];
            Some(steps.map(|step| [step[0] + rest[0], step[1] + rest[1]]))
        };
        let from = [self.0[0] - Ivl::from(m[0]), self.0[1] - Ivl::from(m[1])];
        // a quarter past the reach of the step, and just past this foot's
        let grow = |k: [Ivl; 2]| {
            let mut x = k;
            for (x, f) in x.iter_mut().zip(from) {
                let r = (1.25 * x.mag()).max(1.0625 * f.mag()) + f64::MIN_POSITIVE;
                *x = Ivl::new(-r, r);
            }
            x
        };
        let mut x = grow(steps[0]);
        for _ in 0..GROWN {
            let [k, _] = image(x)?;
            if !k.iter().all(|k| k.is_finite()) {
                return None;
            }
            let inside = |(k, x): (&Ivl, &Ivl)| x.lo < k.lo && k.hi < x.hi;
            if k.iter().zip(&x).all(inside) && from.iter().zip(&x).all(inside) {
                // the far end's start, a zero in `k`, once more about `m`
                let [_, far] = image(k)?;
                let (over, far) = (shift(k), shift(far));
                let c = Vec3::new(end.c.x, end.c.y, end.c.z);
                let off = length(s.jet1_over(box_of(far)?)?.p - c).hi;
                return Some(Followed {
                    normal: s.normal_direction_over(box_of(over)?)?,
                    over: Self(over),
                    end: Self(far),
                    off,
                });
            }
            x = grow(k);
        }
        None
    }
}

/// The sign of `x` where it holds no zero (`true` above it).
fn sign_of(x: Ivl) -> Option<bool> {
    if x.lo > 0.0 {
        Some(true)
    } else if x.hi < 0.0 {
        Some(false)
    } else {
        None
    }
}

/// The sign of `(n0 x n1) . tan` where the enclosure proves one (`true` above zero), `None`
/// where it holds zero.
pub(crate) fn wedge_sign(n0: Vec3<Ivl>, n1: Vec3<Ivl>, tan: Vec3<Ivl>) -> Option<bool> {
    sign_of(n0.cross(n1).dot(tan))
}

/// The most pieces [`narrowest_station`] splits an edge into (the pin's `NARROWEST_PIECES`):
/// fewer than a bound's, as a station only measures the wedge, which is flat in the
/// parameter at its least, and a constant wedge on faces whose enclosures are loose would
/// otherwise halve to [`MAX_PIECES`] on every edge chamfered.
const NARROWEST_PIECES: usize = 1 << 8;

/// The wedge between the faces of edge `e` where it is narrowest along the edge (pin #25530,
/// `chamfer_side::narrowest_wedge_station` and `two_offsets::narrowest_wedge`), to within
/// `gap` of the greatest cosine read at a single parameter where [`NARROWEST_PIECES`] allows:
/// [`widest_wedge`]'s branch and bound run on the cosine's negative, the edge's middle and
/// ends read first, then each run of pieces that may hold the greatest searched by golden
/// section, so the station is the same to rounding wherever the edge's parameter starts
/// (scx's own refinement, kept from its earlier widest station). A station, not a bound: where a piece's enclosure is the whole range (a
/// normal that vanishes) or the pieces run out, the station is still one the faces have, so
/// the wedge read there is one the edge has. Where the search meets its gap, the wedge does
/// not depend on where the edge's vertices lie, which a closed face's seam places.
///
/// # Errors
///
/// As [`Sides::of`]; the budget's (one unit per enclosure).
pub(crate) fn narrowest_station(
    body: &Brep,
    e: EdgeId,
    gap: f64,
    budget: &mut Budget,
) -> Result<f64, TraceError> {
    let sides = Sides::of(body, e)?;
    let [t0, t1] = sides.t;
    let mid = 0.5 * (t0 + t1);
    // the greatest cosine proved at one parameter: a lower bound on the greatest of all
    let (mut most, mut best) = (f64::NEG_INFINITY, f64::NAN);
    for t in [mid, t0, t1] {
        let c = sides.cos_over(t, t, budget)?;
        if c.lo > most {
            (most, best) = (c.lo, 0.5 * (c.lo + c.hi));
        }
    }
    // the pieces by the upper end of their cosine, greatest first (a [`Piece`] keeps the
    // lowest `lo` first, so each holds its upper end negated)
    let mut pieces = BinaryHeap::new();
    pieces.push(Piece {
        lo: -sides.cos_over(t0, t1, budget)?.hi,
        a: t0,
        z: t1,
    });
    while pieces.len() <= NARROWEST_PIECES {
        let Some(piece) = pieces.pop() else {
            break;
        };
        let m = 0.5 * (piece.a + piece.z);
        // halved while it is past the gap and its middle splits it
        if !(-piece.lo - most > gap && piece.a < m && m < piece.z) {
            break;
        }
        let c = sides.cos_over(m, m, budget)?;
        if c.lo > most {
            (most, best) = (c.lo, 0.5 * (c.lo + c.hi));
        }
        for (a, z) in [(piece.a, m), (m, piece.z)] {
            pieces.push(Piece {
                lo: -sides.cos_over(a, z, budget)?.hi,
                a,
                z,
            });
        }
    }
    // the runs of pieces that may hold the greatest cosine, in order along the edge, each
    // searched (golden section on the cosine read at single parameters): the station then
    // depends on the edge's geometry to rounding, not on where its parameter starts
    let mut held: Vec<(f64, f64)> = pieces
        .into_iter()
        .filter(|p| -p.lo >= most)
        .map(|p| (p.a, p.z))
        .collect();
    held.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for (a, z) in held {
        match runs.last_mut() {
            Some(run) if run.1 == a => run.1 = z,
            _ => runs.push((a, z)),
        }
    }
    let mut read = |t: f64| sides.cos_over(t, t, budget).map(|c| -0.5 * (c.lo + c.hi));
    for (a, z) in runs {
        best = best.max(-golden(&mut read, a, z)?);
    }
    if !best.is_finite() {
        return Err(TraceError::WedgeUnbounded { edge: e });
    }
    Ok(fmath::acos(best.clamp(-1.0, 1.0)))
}

/// The least of `f` found on `[a, z]` by golden section, its ends included; the search
/// stops when the bracket no longer narrows in floating point.
fn golden(
    f: &mut dyn FnMut(f64) -> Result<f64, TraceError>,
    a: f64,
    z: f64,
) -> Result<f64, TraceError> {
    const R: f64 = 0.618_033_988_749_894_8;
    let (mut a, mut z) = (a, z);
    let (fa, fz) = (f(a)?, f(z)?);
    let (mut x, mut y) = (z - R * (z - a), a + R * (z - a));
    let (mut fx, mut fy) = (f(x)?, f(y)?);
    let mut least = fa.min(fz);
    // a cosine read the same to rounding at four points across the run is taken as level
    // there: any station in it reads that wedge
    let spread = fa.max(fz).max(fx).max(fy) - least.min(fx).min(fy);
    if spread <= 4.0 * f64::EPSILON {
        return Ok(least.min(fx).min(fy));
    }
    for _ in 0..200 {
        if !(a < x && x < y && y < z) {
            break;
        }
        if fx <= fy {
            z = y;
            (y, fy) = (x, fx);
            x = z - R * (z - a);
            fx = f(x)?;
        } else {
            a = x;
            (x, fx) = (y, fy);
            y = a + R * (z - a);
            fy = f(y)?;
        }
    }
    least = least.min(fx).min(fy);
    Ok(least)
}

/// The most numbers of a pcurve read on one payment ([`pole_box`]).
const POLES_AT_ONCE: usize = 512;

/// The box of the poles of `p`, which holds the curve where the weights are positive; `None` where one is
/// not, and for a curve with no poles of its own. `pay` is told how many numbers are read next.
fn pole_box<E>(
    p: &Curve2,
    pay: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Option<[Ivl; 2]>, E> {
    let Curve2::Nurbs(c) = p else {
        return Ok(None);
    };
    for some in c.weights().unwrap_or_default().chunks(POLES_AT_ONCE) {
        pay(some.len())?;
        if !some.iter().all(|&w| w > 0.0) {
            return Ok(None);
        }
    }
    let mut spans = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    for some in c.points().chunks(POLES_AT_ONCE / 2) {
        pay(2 * some.len())?;
        for q in some {
            for ([lo, hi], x) in spans.iter_mut().zip(q) {
                (*lo, *hi) = (lo.min(*x), hi.max(*x));
            }
        }
    }
    Ok(Some(spans.map(|[lo, hi]| Ivl::new(lo, hi))))
}

/// `uv`, an enclosure of values of a pcurve, cut to the box of its poles ([`pole_box`]): along a side
/// of its surface's box the enclosure rounds past it, and an offset has its normal from its base only
/// over the box.
fn on_poles(hull: [Ivl; 2], uv: Point2<Ivl>) -> Point2<Ivl> {
    let cut = |x: Ivl, hull: Ivl| {
        let (a, b) = (x.lo.max(hull.lo), x.hi.min(hull.hi));
        if a <= b { Ivl::new(a, b) } else { x }
    };
    let [u, v] = hull;
    Point2::new(cut(uv.x, u), cut(uv.y, v))
}

/// The length of `n`, enclosed: each component's square never below zero (`x * x` takes its
/// factors as independent, so where `x` holds zero its lower end would be negative).
pub(crate) fn length(n: Vec3<Ivl>) -> Ivl {
    (n.x.square() + n.y.square() + n.z.square()).sqrt()
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, EdgeId};
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_make::{Path, PathFrame, Piece, Shape, sweep};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::{Frame, Sense};
    use scx_num::interval::Ivl;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_planar::{Region, Segment};
    use scx_surface::Surface;
    use scx_surface::blend::Spine;

    use super::{Begins, Foot, PastEnd, Sides, Start, keeps_side};
    use crate::TraceError;

    fn lift(v: Vec3) -> Vec3<Ivl> {
        Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
    }

    /// Two tubes of radius 5 mitred square, along z then x: the mitre is one ellipse, its seam
    /// at `y = 5`, where the tubes are tangent, as they are at `y = -5`; between the two it is
    /// convex on the outside of the elbow and concave on its inside.
    fn mitred_tubes(doc: Document) -> (Brep, EdgeId) {
        let seam = Point2::new(0.0, 5.0);
        let circle = Segment::circle_seamed_at(Point2::ORIGIN, 5.0, seam, Sense::Forward).unwrap();
        let disc = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
        let corner = Point3::new(0.0, 0.0, 20.0);
        let line = |from, to| Piece::Line { from, to };
        let pieces = [
            line(Point3::ORIGIN, corner),
            line(corner, Point3::new(20.0, 0.0, 20.0)),
        ];
        let b = sweep(
            &disc,
            &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            &Path::new(&pieces, doc.resolution()).unwrap(),
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let tube = |f| matches!(b.face(f).unwrap().surface(), Surface::Cylinder(_));
        let mitre: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                let mut on: Vec<_> = e.fins().map(|f| f.face).collect();
                on.dedup();
                on.len() == 2 && on.into_iter().all(tube)
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(mitre.len(), 1, "the mitre in one piece");
        (b, mitre[0])
    }

    /// Row `PF6216`: the mitre of two tubes turns over inside its one edge (at `y = -5`), so a
    /// chamfer held from it is refused; cut there, each half closes at both its vertices and
    /// keeps its side between them.
    #[test]
    fn a_crease_that_turns_over_is_refused_and_one_closing_at_its_vertices_is_not() {
        let (b, e) = mitred_tubes(Document::default());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = keeps_side(&b, e, &mut budget, &stop);
        assert!(
            matches!(got, Err(TraceError::LeavesWedge { turns: true, edge, .. }) if edge == e),
            "{got:?}"
        );
        // the ellipse starts at one closing, so the other is half its period on
        let (_, [t0, t1]) = crate::chain::curve_of(&b, e).unwrap();
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let cut = scx_local::split_edge(&b, e, 0.5 * (t0 + t1), &mut cx.cx(&doc));
        let cut = cut.unwrap().done.body;
        let tube = |f| matches!(cut.face(f).unwrap().surface(), Surface::Cylinder(_));
        let halves: Vec<_> = cut
            .edges()
            .filter(|x| {
                let mut on: Vec<_> = x.fins().map(|f| f.face).collect();
                on.dedup();
                on.len() == 2 && on.into_iter().all(tube)
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(halves.len(), 2);
        for h in halves {
            keeps_side(&cut, h, &mut budget, &stop).unwrap();
        }
        // cut a little past the closing (7e-3 along the ellipse), one half holds the turn
        let past = 0.5 * (t0 + t1) + 1e-3;
        let cut = scx_local::split_edge(&b, e, past, &mut cx.cx(&doc));
        let cut = cut.unwrap().done.body;
        let got: Vec<_> = cut
            .edges()
            .filter(|x| {
                x.uses()
                    .all(|u| matches!(u.face().surface(), Surface::Cylinder(_)))
            })
            .filter(|x| x.start().point().y.min(x.end().point().y) < -4.0)
            .map(|x| keeps_side(&cut, x.id(), &mut budget, &stop))
            .collect();
        assert_eq!(got.iter().filter(|g| g.is_ok()).count(), 1, "{got:?}");
        assert!(
            got.iter()
                .any(|g| matches!(g, Err(TraceError::LeavesWedge { turns: true, .. }))),
            "{got:?}"
        );
    }

    /// An edge's side is kept on the body: asked again it is the same answer for the same work, a turn as
    /// well as a side kept; a question cut short keeps nothing (#2080).
    #[test]
    fn a_side_asked_again_is_the_same_for_the_same_work() {
        let (b, turned) = mitred_tubes(Document::default());
        let other = b.edges().map(scx_brep::Edge::id).find(|&e| {
            let got = keeps_side(&b, e, &mut Budget::unlimited(), &Stop::new());
            e != turned && got.is_ok()
        });
        for e in [turned, other.unwrap()] {
            // (one body keeps nothing of another made alike)
            let (b, _) = mitred_tubes(Document::default());
            let stopped = Stop::new();
            stopped.set();
            let cut = keeps_side(&b, e, &mut Budget::unlimited(), &stopped);
            assert_eq!(cut, Err(TraceError::Stopped));
            let cut = keeps_side(&b, e, &mut Budget::new(0), &Stop::new());
            assert!(matches!(cut, Err(TraceError::Exhausted(_))), "{cut:?}");
            assert!(b.edge_side(e).is_none());
            let (mut first, mut again) = (Budget::unlimited(), Budget::unlimited());
            let got = keeps_side(&b, e, &mut first, &Stop::new());
            assert!(b.edge_side(e).is_some());
            assert_eq!(keeps_side(&b, e, &mut again, &Stop::new()), got);
            assert!(first.used() > 0);
            assert_eq!(first.used(), again.used());
            let short = keeps_side(&b, e, &mut Budget::new(first.used() - 1), &Stop::new());
            assert!(matches!(short, Err(TraceError::Exhausted(_))), "{short:?}");
            let cut = keeps_side(&b, e, &mut Budget::unlimited(), &stopped);
            assert_eq!(cut, Err(TraceError::Stopped));
        }
    }

    /// Row `PF6216` (t2 1222aU): the zone is the body's own. The mitre cut 3e-6 mm past its closing
    /// (the ellipse's half axis there is `5 sqrt 2`) leaves one half turned over within that of its
    /// vertex: inside the vertex of a body made at the default zone of 1e-5, not of one made at 1e-6.
    #[test]
    fn the_closing_is_judged_by_the_bodys_own_zone() {
        for (zone, inside) in [(1e-5, true), (1e-6, false)] {
            let resolution = Resolution::new(Length::from_mm(zone)).unwrap();
            let doc = Document::with_resolution(resolution);
            let (b, e) = mitred_tubes(doc);
            assert_eq!(b.resolution().zone().mm(), zone);
            let (_, [t0, t1]) = crate::chain::curve_of(&b, e).unwrap();
            let past = 0.5 * (t0 + t1) + 3e-6 / (5.0 * std::f64::consts::SQRT_2);
            let mut cx = PlainCx::new();
            let cut = scx_local::split_edge(&b, e, past, &mut cx.cx(&doc));
            let cut = cut.unwrap().done.body;
            let got: Vec<_> = cut
                .edges()
                .filter(|x| {
                    x.uses()
                        .all(|u| matches!(u.face().surface(), Surface::Cylinder(_)))
                })
                .filter(|x| x.start().point().y.min(x.end().point().y) < -4.0)
                .map(|x| keeps_side(&cut, x.id(), &mut Budget::unlimited(), &Stop::new()))
                .collect();
            assert_eq!(got.len(), 2);
            let kept = got.iter().filter(|g| g.is_ok()).count();
            assert_eq!(kept, if inside { 2 } else { 1 }, "{zone}: {got:?}");
        }
    }

    /// The bilinear patch on the corners `net`, its `u` from the first two to the last two.
    fn patch(net: [Point3; 4]) -> Surface {
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = net.map(|p| [p.x, p.y, p.z]).to_vec();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), Net::new(2, 2, net).unwrap(), None).unwrap(),
        ))
    }

    /// The ruled patch along x from `at` over 10, its ruling there the direction `from` to `to`
    /// in proportion, on both sides of the line or (`half`) on one, the line its boundary.
    fn twisted(at: Point3, from: Vec3, to: Vec3, half: bool) -> (Surface, Point2) {
        let far = at + Vec3::X * 10.0;
        if half {
            return (patch([at, at + from, far, far + to]), Point2::new(0.0, 0.0));
        }
        (
            patch([at - from, at + from, far - to, far + to]),
            Point2::new(0.0, 0.5),
        )
    }

    /// [`keeps_side`] of a straight edge of `length` (mm), its parameter over `[0, 1]`, between
    /// the plane `z = 0` and a ruled side whose ruling `(0, 1, t - root)` passes through the
    /// plane at `root`: the signed product is a positive multiple of `t - root`. `see` takes its
    /// sides and curve.
    fn tilted<R>(length: f64, root: f64, see: impl FnOnce(&Sides<'_>, &Curve) -> R) -> R {
        let o = Point3::ORIGIN;
        let end = Point3::new(length, 0.0, 0.0);
        let up = |t: f64| Vec3::new(0.0, 1.0, t - root);
        let ruled = patch([o - up(0.0), o + up(0.0), end - up(1.0), end + up(1.0)]);
        let flat = patch([o - Vec3::Y, o + Vec3::Y, end - Vec3::Y, end + Vec3::Y]);
        // both patches run along the edge at the middle of their rulings
        let middle = Line2::new(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.0)).unwrap();
        let middle = Curve2::Line(middle);
        let sides = Sides {
            faces: [(&flat, &middle), (&ruled, &middle)],
            runs: [Sense::Forward; 2],
            sign: 1.0,
            t: [0.0, 1.0],
            spread: None,
            hulls: Default::default(),
        };
        let curve = Curve::Line(Line::new(o, Vec3::X * length).unwrap());
        see(&sides, &curve)
    }

    /// [`keeps_side`] of [`tilted`], its vertices `gap` (mm) beyond the curve's ends.
    fn tilting(length: f64, root: f64, gap: f64) -> Result<(), TraceError> {
        let ends = [
            Point3::new(-gap, 0.0, 0.0),
            Point3::new(length + gap, 0.0, 0.0),
        ];
        let zone = Document::default().resolution().zone().mm();
        let e = EdgeId::from_raw(0);
        let budget = &mut Budget::unlimited();
        tilted(length, root, |sides, curve| {
            sides
                .keep_side(e, curve, (ends, zone), budget, &Stop::new())
                .map(drop)
        })
    }

    /// Row `PF6216` (t2 1222aU): the stretch turned over must be shorter than the zone, not as
    /// long, at either end; and it is read from the body's vertex, so an edge whose curve stops
    /// short of its vertex has that much less of the zone left.
    #[test]
    fn a_stretch_turned_over_must_be_nearer_the_vertex_than_the_zone() {
        // a sixteenth of an edge of 16 mm: 1 mm turned over
        for (root, ends, vertex) in [
            (1.0 / 16.0, [0.0, 0.5], 0.0),
            (15.0 / 16.0, [1.0, 0.5], 16.0),
        ] {
            let vertex = Point3::new(vertex, 0.0, 0.0);
            tilted(16.0, root, |sides, curve| {
                let (side, far) = sides.turned(curve, ends, vertex).unwrap();
                let far = far.unwrap();
                // the slope's least over the piece: the product is `t - root` times 16
                assert!((far - 1.0).abs() < 1e-9, "{far}");
                let closing = |zone| sides.closing(curve, ends, vertex, zone);
                assert_eq!(closing(far.next_up()), Some(side));
                assert_eq!(closing(far), None);
                assert_eq!(closing(far.next_down()), None);
            });
        }
        // 2.4e-6 mm turned over, in a zone of 1e-5
        let near = 1.0 / 4_194_304.0;
        for root in [near, 1.0 - near] {
            tilting(10.0, root, 7e-6).unwrap();
            assert!(tilting(10.0, root, 8e-6).is_err(), "{root}");
        }
    }

    /// Row `PF6216` (t2 1221zzWL): a crease that turns over just inside its end is no crease that
    /// closes there, however small a part of the edge the turn is from the end. At `2^-22` of an
    /// edge of 100 mm it is 2.4e-5 from the vertex, outside its zone of 1e-5, and is refused as a
    /// turn; closed exactly at the vertex, either way round, the crease keeps its side. On an edge
    /// of 10 mm the same turn is 2.4e-6 from the vertex: inside the vertex, where the body has
    /// no edge.
    #[test]
    fn a_crease_turned_over_just_inside_its_end_is_refused() {
        let near = 1.0 / 4_194_304.0;
        for root in [near, 1.0 - near] {
            let got = tilting(100.0, root, 0.0);
            assert!(
                matches!(got, Err(TraceError::LeavesWedge { turns: true, .. })),
                "{root} {got:?}"
            );
            tilting(10.0, root, 0.0).unwrap();
        }
        for closed in [0.0, 1.0] {
            tilting(100.0, closed, 0.0).unwrap();
        }
        assert!(tilting(10.0, 0.5, 0.0).is_err());
    }

    /// Row `PF6216` (t2 1221zzWL): a face that passes the curve twice is read on the sheet the
    /// chamfer starts on. The surface is the loop `(y, z) = (s^3 - s / 16, s^2 - 1 / 16)`, `s`
    /// from -1/2 to 1/2, along x: it crosses itself at `s = -1/4` and `1/4`, all along the x axis,
    /// so a search for the axis's nearest point has two answers at every station. From each
    /// one's own parameters the foot stays on its sheet, whose normal leans its own way.
    #[test]
    fn a_foot_followed_along_a_double_line_keeps_its_sheet() {
        // the loop's Bezier points, by its blossom at s = -1/2 and 1/2
        let at = |a: f64, b: f64, c: f64| {
            (
                a * b * c - (a + b + c) / 48.0,
                (a * b + b * c + c * a) / 3.0 - 1.0 / 16.0,
            )
        };
        let (l, h) = (-0.5, 0.5);
        let row = [at(l, l, l), at(l, l, h), at(l, h, h), at(h, h, h)];
        let net: Vec<[f64; 3]> = [0.0, 10.0]
            .into_iter()
            .flat_map(|x| row.map(|(y, z)| [x, y, z]))
            .collect();
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let round = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(along, round, Net::new(2, 4, net).unwrap(), None).unwrap(),
        ));
        // the parameter over [0, 1] is s + 1/2; the sheet's direction there is (1/8, 2 s), which
        // a section on it runs along; a face rolled off is read along its normal
        for chord in [true, false] {
            let mut leans = Vec::new();
            for v in [0.25, 0.75] {
                let across = chord.then(|| [Vec3::X, Vec3::new(0.0, 0.125, 2.0 * v - 1.0)]);
                let on = |x: Ivl| Begins {
                    c: Point3::new(x, Ivl::from(0.0), Ivl::from(0.0)),
                    across: across.map(|a| a.map(lift)),
                };
                let mut foot = Foot([Ivl::from(0.0), Ivl::from(v)]);
                let mut lean = None;
                for k in 0..10 {
                    let (a, z) = (f64::from(k), f64::from(k + 1));
                    let got = foot
                        .follow(&s, &on(Ivl::new(a, z)), &on(Ivl::from(z)))
                        .unwrap();
                    assert!(got.off < 1e-9, "{}", got.off);
                    let far = got.end;
                    assert!(far.0[1].lo > v - 1e-9 && far.0[1].hi < v + 1e-9, "{far:?}");
                    // its normal's y is of sign -s
                    lean = super::sign_of(got.normal.y);
                    foot = far;
                }
                leans.push(lean.unwrap());
            }
            assert_ne!(leans[0], leans[1]);
        }
    }

    /// The trough `S(u, v) = (u, v, u^2)` over `u` in `[-2, 2]`, `v` in `[0, 1]`; its parameters
    /// `[u, v]` at a point of it.
    fn trough() -> (Surface, impl Fn(f64, f64) -> [f64; 2]) {
        let net = [[-2.0, 4.0], [0.0, -4.0], [2.0, 4.0]];
        let net: Vec<[f64; 3]> = net
            .into_iter()
            .flat_map(|[x, z]| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let round = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(round, along, Net::new(3, 2, net).unwrap(), None).unwrap();
        (Surface::Nurbs(Arc::new(s)), |x, y| [0.25 * (x + 2.0), y])
    }

    /// Where a section starts, by its spine parameters.
    type Rule<'a> = &'a dyn Fn(Ivl) -> Begins;

    /// The starts followed on the [`trough`] from `x` over `t` in `[0, 1]`, cut in `n`; the last
    /// one's `x`, enclosed.
    fn follow_on(from: Ivl, n: u32, begins: Rule<'_>) -> Option<Ivl> {
        let (s, at) = trough();
        let ends = [from.lo, from.hi].map(|x| at(x, 0.0)[0]);
        let mut foot = Foot([Ivl::new(ends[0], ends[1]), Ivl::from(0.0)]);
        for k in 0..n {
            let (a, z) = (f64::from(k) / f64::from(n), f64::from(k + 1) / f64::from(n));
            let got = foot.follow(&s, &begins(Ivl::new(a, z)), &begins(Ivl::from(z)))?;
            foot = got.end;
        }
        // read again at the far end alone, to a point
        let last = begins(Ivl::from(1.0));
        for _ in 0..4 {
            foot = foot.follow(&s, &last, &last)?.end;
        }
        let four = Ivl::from(4.0);
        Some(foot.0[0] * four - Ivl::from(2.0))
    }

    /// The root of the rising `f` in `[a, b]`.
    fn root(f: impl Fn(f64) -> f64, [mut a, mut b]: [f64; 2]) -> f64 {
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            if f(m) < 0.0 { a = m } else { b = m }
        }
        a
    }

    /// Row `PF6216` (t2 1222aU): off a curved face the start is the section's own, whatever box
    /// it is proved over. The spine `(0.3 t, t, 0.1 + 0.05 t)` stands off the trough `z = x^2`; the
    /// section starts where its plane `y = t` holds a point of the trough square to the chord to
    /// its foot, `(1, t, 1)`: `(x - 0.3 t)(1 - 0.3 t) + (x^2 - z)(1 - z) = 0`; a face rolled off
    /// is read along its normal, `x - 0.3 t + 2 x (x^2 - z) = 0`. Cut in two, three
    /// or eight, from the start's own point or from a box beside whose middle it lies, the
    /// far end's start is that root and no other. The rival, the section's second root at about
    /// `x = -1.1`, is followed to itself, and from a box that holds both nothing is.
    #[test]
    fn a_start_off_a_curved_face_is_the_sections_own_in_every_piece() {
        let spine = |t: Ivl| {
            let k = |x: f64| Ivl::from(x);
            Point3::new(k(0.3) * t, t, k(0.1) + k(0.05) * t)
        };
        let chord = |t: Ivl| {
            let (c, one) = (spine(t), Ivl::from(1.0));
            let e = Vec3::new(one - c.x, Ivl::from(0.0), one - c.z);
            Begins {
                c,
                across: Some([lift(Vec3::Y), e]),
            }
        };
        let normal = |t: Ivl| Begins {
            c: spine(t),
            across: None,
        };
        let on_chord = |t: f64| {
            let (x0, z0) = (0.3 * t, 0.1 + 0.05 * t);
            move |x: f64| (x - x0) * (1.0 - x0) + (x * x - z0) * (1.0 - z0)
        };
        let on_normal = |t: f64| {
            let (x0, z0) = (0.3 * t, 0.1 + 0.05 * t);
            move |x: f64| x - x0 + 2.0 * x * (x * x - z0)
        };
        let near = [-0.3, 1.0];
        let checks: [(Rule<'_>, f64, f64, [u32; 3]); 2] = [
            (
                &chord,
                root(on_chord(0.0), near),
                root(on_chord(1.0), near),
                [2, 3, 8],
            ),
            (
                &normal,
                root(on_normal(0.0), near),
                root(on_normal(1.0), near),
                [3, 5, 8],
            ),
        ];
        // the two rules part here, so neither can pass for the other
        assert!((checks[0].2 - checks[1].2).abs() > 0.01);
        for (begins, from, want, cuts) in checks {
            for n in cuts {
                for wide in [[0.0, 0.0], [-0.01, 0.03], [-0.03, 0.01]] {
                    let from = Ivl::new(from + wide[0], from + wide[1]);
                    let got = follow_on(from, n, begins).unwrap();
                    assert!(
                        got.lo <= want && want <= got.hi,
                        "{n} {wide:?} {got:?} {want}"
                    );
                    assert!(got.hi - got.lo < 1e-9, "{n} {got:?}");
                }
            }
        }
        // the rival: falling there, so by the negative
        let far = |t: f64| root(|x| -on_chord(t)(x), [-2.0, -0.6]);
        for n in [3, 8] {
            let got = follow_on(Ivl::from(far(0.0)), n, &chord).unwrap();
            assert!(got.lo <= far(1.0) && far(1.0) <= got.hi, "{got:?}");
        }
        let both = Ivl::new(far(0.0), checks[0].1);
        assert!(follow_on(both, 8, &chord).is_none());
    }

    /// The trough's normals to the point `(0, 0.1)`, off it by 0.1 (t2 1222aU): a rule whose
    /// equation is fixed at the box's middle finds `x = 0` from there and `x = 0.01992` from
    /// a box about 0.1; the foot is at 0 from both.
    #[test]
    fn a_normal_foot_does_not_move_with_its_box() {
        let still = |t: Ivl| Begins {
            c: Point3::new(Ivl::from(0.0), t, Ivl::from(0.1)),
            across: None,
        };
        for from in [Ivl::from(0.0), Ivl::new(-0.01, 0.21)] {
            for n in [1, 2] {
                let got = follow_on(from, n, &still).unwrap();
                assert!(got.lo <= 0.0 && got.hi >= 0.0, "{got:?}");
                assert!(got.hi - got.lo < 1e-9, "{got:?}");
            }
        }
    }

    /// Row `PF6216`: past the end of a block's edge along x (between its bottom and its
    /// front) the wedge is read on the faces the sections start on. The faces carried on keep it;
    /// a next face that starts tangent to the bottom and twists about the edge keeps it until its
    /// ruling passes the front's, 5 past the end, and is refused beyond, whichever way its own
    /// normal points, whether the edge runs inside it or is its boundary, and whether the
    /// stretch is read at once or span by span. A next face that does not twist is read past its
    /// own far end, 10 past the edge's.
    #[test]
    fn past_the_edges_end_the_wedge_is_read_on_the_faces_its_sections_start_on() {
        let doc = Document::default();
        let mm = |x| Length::from_mm(x);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let size = [mm(10.0); 3];
        let b = scx_make::block(&frame, size, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        // the edge along x with the least y and z
        let low = |at: fn(Point3) -> f64| {
            let all = b.vertices().map(|v| at(v.point()));
            all.fold(f64::INFINITY, f64::min)
        };
        let (y, z) = (low(|p| p.y), low(|p| p.z));
        let e = b
            .edges()
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| v.point().y == y && v.point().z == z)
            })
            .unwrap();
        let (curve, [t0, t1]) = crate::chain::curve_of(&b, e.id()).unwrap();
        let spine = Spine::from(curve.clone());
        let (p0, p1) = (curve.point(t0), curve.point(t1));
        // the end at the greater x
        let (joint, out) = if p1.x > p0.x { (t1, 1.0) } else { (t0, -1.0) };
        let end = curve.point(joint);
        // the edge's parameter is not its length
        let speed = (p1 - p0).length() / (t1 - t0);
        let faces: Vec<_> = e
            .uses()
            .map(|u| Arc::new(u.face().surface().clone()))
            .collect();
        let bottom = faces
            .iter()
            .position(|s| matches!(&**s, Surface::Plane(p) if p.frame().z().z.abs() > 0.5))
            .unwrap();
        // to the ends of the spans, one after the other, in the uses' order or swapped
        let read = |led: Option<&(Surface, Point2)>, lengths: &[f64], swapped: bool| {
            let start = |k: usize| match led.filter(|_| k == bottom) {
                Some((s, uv)) => Start {
                    surface: Arc::new(s.clone()),
                    led: Some(*uv),
                    holds: true,
                },
                None => Start {
                    surface: Arc::clone(&faces[k]),
                    led: None,
                    holds: false,
                },
            };
            let starts = if swapped {
                [start(1), start(0)]
            } else {
                [start(0), start(1)]
            };
            let budget = &mut Budget::unlimited();
            let at = (joint, out > 0.0);
            // each foot stands 10 from the spine along its face, square to the edge
            let feet = |k: usize, [a, z]: [f64; 2]| {
                let on_bottom = (k == bottom) != swapped;
                let c = spine.enclose_jet_over(a, z).point;
                let c = if a < z {
                    c
                } else {
                    spine.jet_over::<1>(Ivl::from(a), Approach::Above).point
                };
                let off = if on_bottom { Vec3::Y } else { Vec3::Z } * 10.0;
                Some(Vec3::new(c.x, c.y, c.z) + lift(off))
            };
            let starts = (starts, swapped);
            let mut past = PastEnd::new(&b, (e.id(), at.0), &spine, at, starts, &feet, budget)?;
            let mut near = joint;
            lengths.iter().try_for_each(|l| {
                let to = joint + out * l / speed;
                // a span that goes on from inside the last one, as a shorter step tried again
                let from = near;
                near = joint + out * (l - 0.25) / speed;
                past.reach(&spine, [from, to], &feet, budget, &Stop::new())
            })
        };
        let (up, down) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, -1.0, 2.0));
        for swapped in [false, true] {
            read(None, &[9.0], swapped).unwrap();
            for half in [false, true] {
                read(Some(&twisted(end, up, up, half)), &[14.0], swapped).unwrap();
                for next in [twisted(end, up, down, half), twisted(end, -up, -down, half)] {
                    read(Some(&next), &[4.9], swapped).unwrap();
                    read(Some(&next), &[1.0, 0.5, 3.0, 4.9], swapped).unwrap();
                    for lengths in [&[9.0][..], &[2.0, 4.9, 9.0]] {
                        let got = read(Some(&next), lengths, swapped);
                        assert!(
                            matches!(got, Err(TraceError::LeavesWedge { turns: true, .. })),
                            "{got:?}"
                        );
                    }
                }
            }
        }
    }

    /// The pin's `planar_wedge_noise_within_tolerance_keeps_the_constant_offset_anchor`
    /// (row `NG9`): plane-normal noise of 2.5e-11 radians parts two planar wedges past an
    /// angle's rounding but moves a 0.2 chamfer's offsets by about 5e-12, far within half a
    /// 1e-5 tolerance, so the chain keeps the first planar wedge; a cut slanted by 0.075 moves
    /// them past it, and the links keep their own; wedges within the rounding are no conflict.
    #[test]
    fn planar_wedge_noise_within_tolerance_keeps_the_constant_offset_anchor() {
        use scx_brep::{EdgeId, FaceId};
        use scx_num::units::Length;
        use scx_surface::blend::Section;

        use crate::size::{Chamfer, Size};

        let size = Size::Chamfer(Chamfer::Equal(Length::from_mm(0.2)));
        let faces = [FaceId::from_raw(0), FaceId::from_raw(1)];
        let at = |w: f64| {
            let got = size.at_wedge(EdgeId::from_raw(0), faces, w, Section::Chord);
            (w, got.unwrap().offsets)
        };
        let right = 0.5 * core::f64::consts::PI;
        let tol = 0.5e-5;
        let noisy = [at(right), at(right + 2.5e-11)];
        assert_eq!(super::anchor_within(&noisy, tol), Some(right));
        let slanted = [at(right), at(right + 0.075)];
        assert_eq!(super::anchor_within(&slanted, tol), None);
        let same = [at(right), at(right)];
        assert_eq!(super::anchor_within(&same, tol), None);
    }

    use super::unfolded_wedge;
    use scx_num::fmath::{cos, sin};

    /// The setback along the face of size `a` at wedge `w`, measured at `at`.
    fn setback(a: f64, b: f64, at: f64, w: f64) -> f64 {
        (a - b * cos(at) + (b - a * cos(at)) * cos(w)) / (sin(at) * sin(w))
    }

    /// The pin's `the_narrowest_wedge_of_the_crossing_curve_is_off_its_middle` (#25530): a
    /// cylinder r 15 along X joined to one r 10 along Z, its seam at 90 degrees. The top
    /// crossing curve's middle is at (0, -10, 11.18), where the faces open to 131.8 degrees;
    /// they meet square at (+-10, 0, 15), the narrowest station.
    #[test]
    fn the_narrowest_wedge_of_the_crossing_curve_is_off_its_middle() {
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::op::PlainCx;
        use scx_brep::{Document, EdgeShape};
        use scx_make::cylinder;
        use scx_num::budget::Budget;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::{Point3, Vec3};

        let doc = Document::default();
        let mm = Length::from_mm;
        let along_x = Frame::new(
            Point3::new(-30.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let along_z = Frame::new(
            Point3::new(0.0, 0.0, -30.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let x = cylinder(&along_x, mm(15.0), mm(60.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let z = cylinder(&along_z, mm(10.0), mm(60.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let body = boolean(
            &x.body,
            &z.body,
            BooleanOp::Union,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        // the top crossing curve: the one through (10 cos 20, 10 sin 20, z)
        let (c, s) = (
            10.0 * cos(20f64.to_radians()),
            10.0 * sin(20f64.to_radians()),
        );
        let on = Point3::new(c, s, (225.0 - s * s).sqrt());
        let e = body
            .edges()
            .find(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                (0..=4096).any(|i| {
                    let t =
                        interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4096.0;
                    (curve.point(t) - on).length() < 0.05
                })
            })
            .unwrap()
            .id();
        let mut budget = Budget::unlimited();
        let sides = Sides::of(&body, e).unwrap();
        let middle = sides
            .cos_over(
                0.5 * (sides.t[0] + sides.t[1]),
                0.5 * (sides.t[0] + sides.t[1]),
                &mut budget,
            )
            .unwrap();
        let middle = scx_num::fmath::acos(0.5 * (middle.lo + middle.hi)).to_degrees();
        assert!((middle - 90.0).abs() > 30.0, "the middle {middle}");
        let narrowest = super::narrowest_station(&body, e, 1e-9, &mut budget).unwrap();
        assert!(
            (narrowest.to_degrees() - 90.0).abs() < 1e-3,
            "the station {}",
            narrowest.to_degrees()
        );
        // the proved ends (`narrowest_wedge`, `widest_wedge`): at most the station's and at
        // least the middle's wedge, each within the search's gap of them
        let lo = super::narrowest_wedge(&body, e, 1e-9, &|_| false, &mut budget)
            .unwrap()
            .bound;
        assert!(lo <= narrowest && narrowest - lo < 1e-4, "{lo} {narrowest}");
        let hi = super::widest_wedge(&body, e, 1e-9, &|_| false, &mut budget).unwrap();
        assert!(
            hi.to_degrees() >= middle && hi.to_degrees() - middle < 1e-2,
            "{hi} {middle}"
        );
    }

    #[test]
    fn equal_setbacks_keep_the_narrowest_wedge() {
        let (lo, hi) = (70f64.to_radians(), 110f64.to_radians());
        assert_eq!(unfolded_wedge(lo, [1.0, 1.0], hi, 1e-2), lo);
    }

    #[test]
    fn unequal_setbacks_move_past_where_they_fold() {
        // the tilted bar's rim: measured at 70 degrees the second setback is gone by 110
        let (lo, hi, margin) = (70f64.to_radians(), 110f64.to_radians(), 1e-2);
        assert!(setback(0.6, 1.0, lo, hi) < 0.0);
        let at = unfolded_wedge(lo, [1.0, 0.6], hi, margin);
        assert!(lo < at && at < hi, "{at}");
        for w in [lo, 0.5 * (lo + hi), hi] {
            for (a, b) in [(1.0, 0.6), (0.6, 1.0)] {
                assert!(setback(a, b, at, w) >= margin * (1.0 - 1e-12), "{w} {a}");
            }
        }
        // the least such wedge: the smaller setback's numerator meets the margin at the widest
        let met = setback(0.6, 1.0, at, hi) * sin(at) * sin(hi);
        assert!((met - margin * sin(hi)).abs() < 1e-9, "{met}");
    }

    /// Row PF4182: a plane and a cylinder whose axis stands square to it hold a constant
    /// cosine, which the spread holds to rounding (`spread`); a plane along the axis spreads
    /// the cosine to its whole width, and two cylinders have no spread.
    #[test]
    fn a_plane_square_to_an_axis_spreads_its_cosine_only_by_rounding() {
        use scx_num::frame::Frame;
        use scx_num::frame::Sense;
        use scx_num::units::Length;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_surface::{Cylinder, Plane, Surface};

        let frame = |z: Vec3, x: Vec3| Frame::new(Point3::new(1.0, 2.0, 3.0), z, x).unwrap();
        let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
        let cylinder = Surface::Cylinder(
            Cylinder::new(frame(z, x), Length::from_mm(8.0), Sense::Forward).unwrap(),
        );
        let square = Surface::Plane(Plane::new(frame(z, x)));
        let along = Surface::Plane(Plane::new(frame(x, y)));
        let w = super::spread(&square, &cylinder).unwrap();
        assert!((0.0..1e-13).contains(&w), "{w}");
        assert_eq!(super::spread(&cylinder, &square), Some(w));
        assert_eq!(super::spread(&square, &along), Some(0.0));
        assert!(super::spread(&along, &cylinder).unwrap() >= 2.0);
        assert_eq!(super::spread(&cylinder, &cylinder), None);
    }

    /// Row PF4182: a cylinder's top rim meets its faces square all round. Over the whole rim
    /// the cosine is enclosed at zero to rounding, where the faces' normals over the box the
    /// rim reaches hold every direction square to the axis; and the narrowest and widest
    /// wedges are found right in a few enclosures, not by halving the rim to `MAX_PIECES`.
    #[test]
    fn a_cylinder_rim_s_constant_wedge_is_read_in_few_pieces() {
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        use scx_make::cylinder;
        use scx_num::budget::Budget;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::{Point3, Vec3};

        let doc = Document::default();
        let along_z = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let body = cylinder(&along_z, mm(10.0), mm(10.0), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let e = body
            .edges()
            .find(|e| (e.start().point().z - 10.0).abs() < 1e-9)
            .unwrap()
            .id();
        let mut budget = Budget::unlimited();
        let sides = Sides::of(&body, e).unwrap();
        let whole = sides.cos_over(sides.t[0], sides.t[1], &mut budget).unwrap();
        assert!(whole.lo <= 0.0 && 0.0 <= whole.hi, "{whole:?}");
        assert!(whole.hi - whole.lo < 1e-12, "{whole:?}");
        let mut budget = Budget::unlimited();
        let right = 0.5 * core::f64::consts::PI;
        let lo = super::narrowest_wedge(&body, e, 1e-9, &|_| false, &mut budget)
            .unwrap()
            .bound;
        let hi = super::widest_wedge(&body, e, 1e-9, &|_| false, &mut budget).unwrap();
        assert!(
            (lo - right).abs() < 1e-9 && (hi - right).abs() < 1e-9,
            "{lo} {hi}"
        );
        assert!(budget.used() < 64, "{} enclosures", budget.used());
    }

    /// The pin's `unanchored_chain_wedge_variation_triggers_stationwise_past_tolerance`
    /// (#30528): a 0.2 chamfer on a chain of constant wedge, or noise of 1e-8 radians, keeps
    /// one offset; a rim crossing from a flat top (90 deg) onto rounds narrowing to 31.79 deg
    /// varies far past half a 1e-5 tolerance and is held at every station.
    #[test]
    fn unanchored_chain_wedge_variation_triggers_stationwise_past_tolerance() {
        use scx_brep::{EdgeId, FaceId};
        use scx_num::units::Length;
        use scx_surface::blend::Section;

        use crate::size::{Chamfer, Size};

        let size = Size::Chamfer(Chamfer::Equal(Length::from_mm(0.2)));
        let faces = [FaceId::from_raw(0), FaceId::from_raw(1)];
        let offsets = |ws: &[f64]| -> Vec<f64> {
            ws.iter()
                .map(|&w| {
                    let at = size.at_wedge(EdgeId::from_raw(0), faces, w, Section::Chord);
                    at.unwrap().offsets[0]
                })
                .collect()
        };
        let right = 0.5 * core::f64::consts::PI;
        let tol = 0.5e-5;
        assert!(!super::offsets_vary(
            &offsets(&[right, right + 1e-8, right]),
            tol
        ));
        let rim = [right, right, 31.79_f64.to_radians()];
        assert!(super::offsets_vary(&offsets(&rim), tol));
        assert!(!super::offsets_vary(&[], tol));
    }

    /// Two links of one chain whose fins run in opposite orders, at one wedge, under two
    /// distances that differ: their offsets in fin order differ, but read on the face the
    /// size names first (as the pin compares them, in the requested size order before the
    /// supports are swapped, `unanchored_chain_offsets_vary`) they are one offset, so the
    /// chain's offsets do not vary (review 1218zz51).
    #[test]
    fn links_of_reversed_fins_compare_the_side_the_size_names_first() {
        use scx_brep::{EdgeId, FaceId};
        use scx_num::units::Length;
        use scx_surface::blend::Section;

        use crate::size::{Chamfer, Size};

        let [a, b] = [FaceId::from_raw(0), FaceId::from_raw(1)];
        let size = Size::Chamfer(Chamfer::Distances {
            first: Length::from_mm(0.2),
            second: Length::from_mm(0.16),
            along: a,
        });
        let w = 1.3_f64;
        let read = |faces: [FaceId; 2]| {
            let at = size
                .at_wedge(EdgeId::from_raw(0), faces, w, Section::Chord)
                .unwrap();
            (at.offsets, super::first_offset(&size, faces, at.offsets))
        };
        let (forward, f) = read([a, b]);
        let (reversed, r) = read([b, a]);
        assert_eq!(forward, [reversed[1], reversed[0]]);
        let tol = 0.5e-5;
        assert!(super::offsets_vary(&[forward[0], reversed[0]], tol));
        assert_eq!(f.to_bits(), r.to_bits());
        assert!(!super::offsets_vary(&[f, r], tol));
        // the offset on `a`, the face of the first distance: `(d2 - d1 cos w) / sin w`
        let truth = (0.16 - 0.2 * cos(w)) / sin(w);
        assert!((f - truth).abs() < 1e-12, "{f} {truth}");
    }

    /// Distances on the chord profile are held at every station on every link (row PF1992,
    /// D70 = B), read before any corner is solved, on the closed tangent rim of
    /// `closed_tangent_rim::holed(1.0, 1.66)`: five links tangent at each joint, along the
    /// bore, whose own wedges take a chamfer's offsets apart. Distances 0.2 / 0.16, 0.2 / 0.19
    /// and 0.2 / 0.02 all hold, no wedge deciding their sections: there is no two-distance gate (the
    /// pin's `equal_chamfer`, #34313, row PF5512, holds 0.2 / 0.02 to one common wedge, where
    /// an offset at the sharpest link's 84.3 degrees falls to zero; a held foot is measured
    /// along its face's section, so both distances stay positive). A distance and angle never
    /// holds (its second setback follows the wedge), nor do explicit offsets: they keep one
    /// common wedge (review 1218zz51).
    #[test]
    fn distances_hold_every_link_of_a_tangent_rim_and_other_sizes_keep_one_wedge() {
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::op::PlainCx;
        use scx_brep::{Document, EdgeId, FaceId};
        use scx_num::budget::{Budget, Stop};
        use scx_num::fmath::hypot;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector2d::Point2;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_surface::blend::Section;
        use scx_testkit::bodies::made::{self, Region, Segment, Span};

        use crate::chain::Chain;
        use crate::size::{Chamfer, Size};
        use crate::{BlendAsk, BlendOptions, blend_with};

        let doc = Document::default();
        let mm = Length::from_mm;
        // closed_tangent_rim.rs `grooved`: a prism whose top slopes `z = y + 15`, a groove of
        // radius 3 along the slope, its two rims rounded at 1
        let p = Point2::new;
        let profile = [
            p(-10.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 15.0),
            p(0.0, 15.0),
            p(-10.0, 5.0),
        ];
        let segs = profile
            .iter()
            .zip(profile.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let side = Frame::new(
            Point3::new(-10.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let prism = made::extrude(&region, &side, Span::new(mm(0.0), mm(20.0)), &doc)
            .unwrap()
            .body;
        let h = 0.5_f64.sqrt();
        let o = Point3::new(0.0, -10.0 - 12.5 * h, 5.0 - 7.5 * h);
        let groove_axis = Frame::new(o, Vec3::new(0.0, h, h), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let groove = made::cylinder(&groove_axis, mm(3.0), mm(40.0), &doc)
            .unwrap()
            .body;
        let cut = boolean(
            &prism,
            &groove,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let x = (9.0_f64 - 6.25).sqrt();
        let rims: Vec<EdgeId> = cut
            .edges()
            .filter(|e| {
                let ends = [e.start().point(), e.end().point()];
                (ends[0].x - ends[1].x).abs() < 1e-6
                    && ends
                        .iter()
                        .all(|p| (p.x.abs() - x).abs() < 1e-6 && (p.z - p.y - 15.0).abs() < 1e-6)
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(rims.len(), 2);
        let ask = BlendAsk {
            edges: rims,
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let part = blend_with(
            &cut,
            &[ask],
            &BlendOptions::default(),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .done
        .body;
        // `holed(1.0, 1.66)`: the hole of radius 1 straight down through (1.66, -5)
        let (r, x0) = (1.0, 1.66);
        let bore_axis = Frame::new(
            Point3::new(x0, -5.0, -4.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let hole = made::cylinder(&bore_axis, mm(r), mm(28.0), &doc)
            .unwrap()
            .body;
        let body = boolean(
            &part,
            &hole,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let off = |p: Point3| hypot(p.x - x0, p.y + 5.0);
        let rim: Vec<EdgeId> = body
            .edges()
            .filter(|e| {
                [e.start().point(), e.end().point()]
                    .iter()
                    .all(|&p| p.z > 2.0 && (off(p) - r).abs() < 1e-4)
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(rim.len(), 5, "the rim's links");
        // the bore: the one face every link of the rim holds
        let faces_of =
            |e: EdgeId| -> Vec<FaceId> { body.edge(e).unwrap().fins().map(|f| f.face).collect() };
        let bore = faces_of(rim[0])
            .into_iter()
            .find(|f| rim.iter().all(|&e| faces_of(e).contains(f)))
            .unwrap();
        // the rim in connected order, each link sharing a vertex with the one before
        let ends = |e: EdgeId| {
            let edge = body.edge(e).unwrap();
            [edge.start().id(), edge.end().id()]
        };
        let mut ordered = vec![rim[0]];
        let mut left: Vec<EdgeId> = rim[1..].to_vec();
        let mut at = ends(rim[0])[1];
        while let Some(k) = left.iter().position(|&e| ends(e).contains(&at)) {
            let e = left.remove(k);
            let [s, t] = ends(e);
            at = if s == at { t } else { s };
            ordered.push(e);
        }
        assert_eq!(ordered.len(), 5, "the rim is one loop");
        let chain = Chain::new(&body, &ordered).unwrap();
        let read = |size: Size| {
            super::measured(
                &body,
                &chain,
                &size,
                Section::Chord,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        };
        let distances = |first: f64, second: f64| {
            Size::Chamfer(Chamfer::Distances {
                first: mm(first),
                second: mm(second),
                along: bore,
            })
        };
        let spread = |m: &[super::Measured]| {
            let w: Vec<f64> = m.iter().map(|m| m.wedge.unwrap()).collect();
            let lo = w.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = w.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            hi - lo
        };
        for second in [0.16, 0.19, 0.02] {
            let m = read(distances(0.2, second));
            assert_eq!(m.len(), 5);
            assert!(m.iter().all(|m| m.holds), "0.2 / {second}: every link held");
            // no wedge of the chain's decides a held section
        }
        // a distance and an angle alike (row PF9077)
        let m = read(Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(0.2),
            angle: 0.65,
            along: bore,
        }));
        assert!(
            m.iter().all(|m| m.holds),
            "0.2 at 0.65 rad: every link held"
        );
        let common = |m: &[super::Measured], what: &str| {
            assert_eq!(m.len(), 5);
            assert!(
                m.iter().all(|m| !m.holds && !m.varies),
                "{what}: no link held"
            );
            assert_eq!(spread(m), 0.0, "{what}: one common wedge");
        };
        common(
            &read(Size::Chamfer(Chamfer::Offsets {
                first: mm(0.2),
                second: mm(0.16),
                along: bore,
            })),
            "offsets 0.2 / 0.16",
        );
    }
}
