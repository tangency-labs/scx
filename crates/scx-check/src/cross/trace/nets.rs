// Written for solidcorex. Apache-2.0.
//! The two surfaces a pair is asked on, a procedural face by its net, and what that leaves of the
//! allowance (module doc of [`cross`](crate::cross), "Procedural faces as their nets").

use core::f64::consts::FRAC_PI_2;
use std::borrow::Cow;
use std::collections::BTreeMap;

use scx_brep::{EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, coincident};
use scx_ssi::SsiError;
use scx_surface::Surface;

use crate::cross::meeting::{Ended, Kept, Meeting};
use crate::cross::{RIM, band, flank, grown, kept_net, net_accuracy, net_room, searched_accuracy};
use crate::findings::Undecided;
use crate::gaps::Found;

/// The two surfaces as the strips, the bands and the asks read them, and the room on each.
pub(in crate::cross) struct Nets<'n> {
    pub(in crate::cross) surfaces: [Cow<'n, Surface>; 2],
    /// How far each is from its face's own surface; 0 where it is that surface.
    pub(in crate::cross) pads: [f64; 2],
    /// Each face's accuracy as the intersector is asked at, its pad in it.
    pub(in crate::cross) asked_accs: [Accuracy; 2],
    /// How wide each face's narrow strips are, in mm.
    pub(in crate::cross) narrow: [f64; 2],
    /// Each face's accuracy on its net, in mm.
    pub(in crate::cross) on_net: [f64; 2],
    /// The speeds of each face's definition over its box, where its bands read that.
    pub(in crate::cross) own_speeds: [Option<band::AxisSpeeds>; 2],
    /// Whether a face has no room on its net and is left to its bands, read on its definition.
    pub(in crate::cross) lifted: [bool; 2],
}

impl<'n> Nets<'n> {
    /// Those of the pair `meeting`, which ends here where a face is refused as its surface would be.
    pub(in crate::cross) fn of<'b: 'n>(
        meeting: &Meeting<'b>,
        shared: &[EdgeId],
        kept: &mut Kept<'n, 'b>,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<Self, Ended> {
        let &Meeting {
            a,
            b,
            ia,
            ib,
            allowed,
            ..
        } = meeting;
        let asked = kept.asked;
        // Each face's surface as the general intersector is asked it: a blend as its exact
        // net (module doc, "Blend faces"), whose speeds and partials the strips and bands
        // read too, so all three are of the same points.
        let as_nets = (
            kept_net(asked, a, budget, stop),
            kept_net(asked, b, budget, stop),
        );
        let [(net_a, pad_a), (net_b, pad_b)] = match as_nets {
            (Ok(x), Ok(y)) => [x, y],
            (Err(h), _) | (_, Err(h)) => return meeting.halt(h, out),
        };
        let surfaces = [net_a, net_b];
        let pads = [pad_a, pad_b];
        let accs = searched(meeting, shared, pads, budget, stop, out)?;
        // A procedural face's net is within its bound of the face's surface (module doc,
        // "Procedural faces as their nets"): each face's accuracy as asked carries it. A face whose
        // grown accuracy is no accuracy is refused as its surface would be (PF1632).
        let asked_accs = match grown(accs, [pad_a, pad_b]) {
            Ok(asked) => asked,
            Err(operand) => {
                out.undecided.push(Undecided::SsiRefused {
                    a: ia,
                    b: ib,
                    cause: SsiError::Procedural { operand },
                });
                return Err(Ended::Answered);
            }
        };
        // Each face's strips, narrow ends and bands are read on its net, so every distance
        // they bound ends a pad from the face's points at each end (module doc, "Procedural
        // faces as their nets"): each narrow strip is narrower by twice its face's pad, and
        // each face's accuracy on its net is its own plus twice the pad (0 for a face asked as
        // itself or as its exact net).
        let narrow = pads.map(|pad| net_room(allowed * RIM, pad) / 3.0);
        let on_net = [(accs[0], pad_a), (accs[1], pad_b)]
            .map(|(acc, pad)| net_accuracy(acc.length().mm(), pad));
        let own_speeds = definitions(
            meeting,
            shared,
            (accs, pads, on_net),
            &mut kept.speeds,
            budget,
            stop,
            out,
        )?;
        let lifted = lifted(
            meeting,
            shared,
            (accs, asked_accs),
            (pads, on_net),
            own_speeds,
            out,
        )?;
        Ok(Self {
            surfaces,
            pads,
            asked_accs,
            narrow,
            on_net,
            own_speeds,
            lifted,
        })
    }
}

/// Each face's accuracy, `pads` the two nets' distances from their faces.
///
/// A face whose accuracy on its net reaches the allowance is refused after. Where that
/// accuracy is a gap its build left to samples, stated at twice what they saw, the gap is
/// searched first: the refusal is then for how far its trims stand, not for the doubling.
/// Only where no record is past the zone: one that is (a gap is left to samples up to its
/// edge's own reach) has widened `allowed` itself, and a gap found smaller is not to be
/// judged by the width its own record gave.
/// perf: such a pair was refused at once and is now asked, in every mode: the full check of a
/// coil of two turns joined through a cylinder's wall takes 53,452 units for 20,341.
fn searched(
    meeting: &Meeting<'_>,
    shared: &[EdgeId],
    pads: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<[Accuracy; 2], Ended> {
    let &Meeting {
        near,
        zone,
        allowed,
        ..
    } = meeting;
    let mut accs = meeting.accs;
    let unwidened = accs.iter().all(|acc| acc.length().mm() <= zone);
    if unwidened && (!shared.is_empty() || !meeting.corners().is_empty()) {
        for ((acc, pad), (face, rim)) in accs.iter_mut().zip(pads).zip(meeting.rimmed()) {
            let own = rim.accuracy == Some(*acc) && near.is_none_or(|n| n < *acc);
            let room = |gap| net_accuracy(gap, pad) < allowed;
            if pad > 0.0 && own && !room(acc.length().mm()) {
                match searched_accuracy(face, rim, room, zone, budget, stop) {
                    Ok(Some(found)) if found < *acc => {
                        *acc = near.filter(|&n| n > found).unwrap_or(found);
                    }
                    Ok(_) => {}
                    Err(h) => return meeting.halt(h, out),
                }
            }
        }
    }
    Ok(accs)
}

/// The speeds of each face's definition over its box, where its bands read that: a procedural face's
/// whose net leaves them no room, or leaves the pair refused. `accs`, `pads` and `on_net` are the
/// faces' accuracies, the nets' distances from them, and the two together.
fn definitions(
    meeting: &Meeting<'_>,
    shared: &[EdgeId],
    (accs, pads, on_net): ([Accuracy; 2], [f64; 2], [f64; 2]),
    speeds: &mut BTreeMap<(FaceId, bool), Option<band::AxisSpeeds>>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<[Option<band::AxisSpeeds>; 2], Ended> {
    let &Meeting {
        body,
        a,
        b,
        ia,
        ib,
        zone,
        allowed,
        ea,
        eb,
        ..
    } = meeting;
    let [pad_a, pad_b] = pads;
    // Where the nets' pads alone leave a shared edge no band (`band` module doc,
    // "Procedural definitions"), the bands read each fitted procedural face's definition
    // that encloses its partials over the face's box: its points are the face's, so its
    // bands carry no pad. Elsewhere they read the nets, a pad off (a drafted wall fitted
    // within 1e-6, whose definition's enclosures are wider than its net's). A straight
    // meridian flank whose net would be refused with the rim records included (#742)
    // can also use its definition. This only chooses what to try before an ask.
    // perf: one definition `axis_speeds` per such face (kept for its other pairs), and
    // the band proof's enclosures on the definition's formula in place of the net's, only
    // on pairs whose bands the nets are predicted not to prove (row PF2461).
    // The sharpest crease the pair shares as its edges' midpoint readings see it (`band`
    // module doc, "Sharp creases"); a right angle where none is read. It predicts when the
    // individual through-edge estimate consumes the allowance, to choose the surface the
    // band proof reads: it discards nothing, and the proof still settles every cut.
    let sharpest = shared
        .iter()
        .filter_map(|&e| crate::parting(body.edge(e)?, [ia, ib], zone))
        .fold(FRAC_PI_2, f64::min);
    let by_definition = !shared.is_empty() && band::pads_leave_no_band(pads, allowed, sharpest);
    let mut own_speeds = [None; 2];
    for (own, (f, bx, pad, acc, grown)) in own_speeds.iter_mut().zip([
        (a, ea, pad_a, accs[0], on_net[0]),
        (b, eb, pad_b, accs[1], on_net[1]),
    ]) {
        if pad <= 0.0 {
            continue;
        }
        // perf: such a pair was refused at once; its bands and asks now run (PF10904).
        let wall = !shared.is_empty()
            && grown >= allowed
            && acc.length().mm() < allowed
            && flank::is_meridian(f.surface(), zone);
        let key = (f.id(), true);
        *own = match speeds.get(&key) {
            Some(&kept) if by_definition || wall => kept,
            None if by_definition => *speeds
                .entry(key)
                .or_insert_with(|| band::axis_speeds(f.surface(), bx)),
            None if wall => match flank::speeds(f.surface(), bx, budget, stop) {
                Ok(read) => *speeds.entry(key).or_insert(read),
                Err(h) => return meeting.halt(h, out),
            },
            _ => None,
        };
    }
    Ok(own_speeds)
}

/// Whether each face has no room on its net and is left to its bands, read on its definition
/// (`own_speeds`); a face that has neither ends the pair, refused. `accs` are the faces' accuracies
/// and `asked_accs` those with the nets' `pads` in them, `on_net` the faces' on their nets.
fn lifted(
    meeting: &Meeting<'_>,
    shared: &[EdgeId],
    (accs, asked_accs): ([Accuracy; 2], [Accuracy; 2]),
    (pads, on_net): ([f64; 2], [f64; 2]),
    own_speeds: [Option<band::AxisSpeeds>; 2],
    out: &mut Found,
) -> Result<[bool; 2], Ended> {
    let &Meeting {
        ia,
        ib,
        res,
        allowed,
        ..
    } = meeting;
    let [pad_a, pad_b] = pads;
    // A face whose accuracy on its net reaches the allowance leaves no room under it:
    // no strip, band or claim read on the net can settle anything, so the pair is refused
    // as its surface would be, decided from the bounds before anything is asked (a draft
    // wall's fit at half the allowance: module doc, "Procedural faces as their nets").
    // Not where the face is read by its definition at the pair's shared edges and its own
    // accuracy is under the allowance (row PF2580, `band` module doc, "Procedural
    // definitions"): there the bands are proved on the definition, the strips read on
    // the net have no width, and the pair is refused as before unless every shared edge
    // is banded (below).
    // Nor on a pair that shares no edge and no vertex, where the two pads together are
    // within the ask's coincidence (row PF2671: opposite walls of a twisted sweep, 10 mm
    // apart): it has no strip, band or claim under the allowance to settle, only whether
    // the faces meet, and a common point of the faces has points of the two nets within
    // the pads' sum of each other, which the intersector does not drop (it drops a piece
    // pair only when proved apart by more than the coincidence) and so cannot answer
    // empty. It is asked on the nets as any pair is. Decided from the topology and the
    // bounds before anything is asked.
    let pads_within = (Ivl::from(pad_a) + Ivl::from(pad_b)).hi
        <= coincident(res, asked_accs[0], asked_accs[1]).mm();
    let apart = pads_within && shared.is_empty() && meeting.corners().is_empty();
    let [(held_a, lifted_a), (held_b, lifted_b)] = [
        (pads[0], on_net[0], own_speeds[0], accs[0]),
        (pads[1], on_net[1], own_speeds[1], accs[1]),
    ]
    .map(|(pad, on_net, own, acc)| {
        let held = pad > 0.0 && on_net >= allowed && !apart;
        (held, held && own.is_some() && acc.length().mm() < allowed)
    });
    let lifted = [lifted_a, lifted_b];
    if let Some(operand) = [held_a && !lifted_a, held_b && !lifted_b]
        .iter()
        .position(|&r| r)
    {
        out.undecided.push(Undecided::SsiRefused {
            a: ia,
            b: ib,
            cause: SsiError::Procedural { operand },
        });
        return Err(Ended::Answered);
    }
    Ok(lifted)
}
