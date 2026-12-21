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

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_brep::record::UseGeom;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;
use scx_surface::blend::Section;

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
            .position(|l| l.edge() == link.edge())
            .ok_or_else(|| TraceError::NoEdge { edge: link.edge() })?;
        own.push(
            value
                .get(k)
                .copied()
                .ok_or_else(|| TraceError::NoEdge { edge: link.edge() })?,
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
                        .at_wedge(link.edge(), reading.faces, w, section)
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
        .filter_map(|l| body.edge(l.edge()))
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
        let Ok(at) = asked.at_wedge(link.edge(), reading.faces, wedge, section) else {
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
                        w = w.max(widest_wedge(body, l.edge(), gap, &clear, budget)?);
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
            .at_wedge(link.edge(), reading.faces, w, section)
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
        let own = match body
            .edge(link.edge())
            .map(|e| accuracy(body, e) / (2.0 * reach))
        {
            Some(gap) if gap.is_finite() && gap > 0.0 => {
                match narrowest_station(body, link.edge(), gap, budget) {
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
                .at_wedge(link.edge(), reading.faces, w, section)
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
struct Sides<'a> {
    faces: [(&'a Surface, &'a Curve2); 2],
    /// `1` where the uses run the same way, `-1` where they run against each other.
    sign: f64,
    t: [f64; 2],
    /// How far the cosine can move anywhere over the two surfaces ([`spread`]), only where it
    /// is constant but for rounding (at most [`CONSTANT_SPREAD`]): a piece's enclosure is then
    /// also the cosine at its start widened by it, not only the one from its faces' normals
    /// over the piece's box. Every other pair reads its boxes alone, as before row PF4182.
    spread: Option<f64>,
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
    fn of(body: &'a Brep, e: EdgeId) -> Result<Self, TraceError> {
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
            sign: if e0 == e1 { 1.0 } else { -1.0 },
            t: [t0.min(t1), t0.max(t1)],
            spread: spread(s0, s1).filter(|w| *w <= CONSTANT_SPREAD),
        })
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

    /// [`Sides::cos_over`] from the faces' normals over the box their pcurves reach alone.
    fn cos_over_box(&self, a: f64, z: f64, budget: &mut Budget) -> Result<Ivl, TraceError> {
        budget.charge(1)?;
        let normal = |s: &Surface, p: &Curve2| {
            let uv = if a < z {
                p.enclose_over(a, z)
            } else {
                p.point_over(Ivl::from(a))
            };
            let box_of = |x: Ivl| Extent1d::new(x.lo, x.hi);
            let uv = match s {
                Surface::Procedural(_) => on_poles(p, uv),
                _ => uv,
            };
            s.normal_direction_over(Extent2d::from_intervals(box_of(uv.x)?, box_of(uv.y)?))
        };
        // a piece whose normals are not enclosed clear of zero length holds every cosine:
        // it is halved until they are, or the search ends
        let anything = Ivl::new(-1.0, 1.0);
        let [(s0, p0), (s1, p1)] = self.faces;
        let (Some(n0), Some(n1)) = (normal(s0, p0), normal(s1, p1)) else {
            return Ok(anything);
        };
        let (l0, l1) = (length(n0), length(n1));
        if !(l0.lo > 0.0 && l1.lo > 0.0) {
            return Ok(anything);
        }
        let c = n0.dot(n1) / (l0 * l1);
        Ok(if self.sign > 0.0 { c } else { -c })
    }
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

/// `uv`, an enclosure of values of `p`, cut to the box of its poles, which holds them all where
/// the weights are positive: along a side of its surface's box the enclosure rounds past it,
/// and an offset has its normal from its base only over the box.
fn on_poles(p: &Curve2, uv: Point2<Ivl>) -> Point2<Ivl> {
    let Curve2::Nurbs(c) = p else {
        return uv;
    };
    if c.weights().is_some_and(|w| !w.iter().all(|&w| w > 0.0)) {
        return uv;
    }
    let cut = |x: Ivl, k: usize| {
        let poles = c.points().iter().filter_map(|q| q.get(k));
        let (lo, hi) = poles.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &q| {
            (l.min(q), h.max(q))
        });
        let (a, b) = (x.lo.max(lo), x.hi.min(hi));
        if a <= b { Ivl::new(a, b) } else { x }
    };
    Point2::new(cut(uv.x, 0), cut(uv.y, 1))
}

/// The length of `n`, enclosed: each component's square never below zero (`x * x` takes its
/// factors as independent, so where `x` holds zero its lower end would be negative).
fn length(n: Vec3<Ivl>) -> Ivl {
    let sq = |x: Ivl| {
        let (least, most) = (x.mig(), x.mag());
        Ivl::checked(least * least, most * most)
    };
    (sq(n.x) + sq(n.y) + sq(n.z)).sqrt()
}

#[cfg(test)]
mod tests {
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
        let sides = super::Sides::of(&body, e).unwrap();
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
        let sides = super::Sides::of(&body, e).unwrap();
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

    /// The two-distance gate (the pin's `equal_chamfer`, #34313, row PF5512), read before
    /// any corner is solved, on the closed tangent rim of `closed_tangent_rim::holed(1.0,
    /// 1.66)`: five links tangent at each joint, along the bore, whose own wedges take a
    /// chamfer's offsets apart. Distances 0.2 / 0.16 and 0.2 / 0.19 hold (both offsets
    /// positive at every link's wedge): every link varies and keeps its own wedge. 0.2 / 0.02
    /// puts an offset at or below zero at the sharpest link (`acos(0.02 / 0.2)` is 84.3
    /// degrees), so the chain does not hold and all five keep one common unfolded wedge. A
    /// distance and angle never holds (its second setback follows the wedge), nor do
    /// explicit offsets: they keep the common wedge too (review 1218zz51).
    #[test]
    fn the_two_distance_gate_holds_a_tangent_rim_where_both_offsets_stay_positive() {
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
        for second in [0.16, 0.19] {
            let m = read(distances(0.2, second));
            assert_eq!(m.len(), 5);
            assert!(
                m.iter().all(|m| m.holds && m.varies),
                "0.2 / {second}: every link held"
            );
            // each link keeps its own wedge: the links' wedges differ
            assert!(spread(&m) > 1e-3, "0.2 / {second}: {}", spread(&m));
        }
        let common = |m: &[super::Measured], what: &str| {
            assert_eq!(m.len(), 5);
            assert!(
                m.iter().all(|m| !m.holds && !m.varies),
                "{what}: no link held"
            );
            assert_eq!(spread(m), 0.0, "{what}: one common wedge");
        };
        common(&read(distances(0.2, 0.02)), "0.2 / 0.02");
        common(
            &read(Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(0.2),
                angle: 0.65,
                along: bore,
            })),
            "0.2 at 0.65 rad",
        );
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
