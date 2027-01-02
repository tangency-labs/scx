// Written for solidcorex. Apache-2.0.
//! The traced answer of a pair no closed form answers: what the strips, the bands and the corners
//! leave of its faces' boxes, asked of the general intersector piece by piece (module doc of
//! [`cross`](super)).

use std::collections::BTreeMap;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_ssi::SsiError;
use scx_ssi::general::Traced;

use self::asking::{Asking, Terms};
use self::banding::Banding;
use self::clearing::Clearing;
use self::cuts::Cuts;
use self::nets::Nets;
use self::strips::Strips;
use super::band::crease::halves::HalvesEnd;
use super::corner::Local;
use super::joints::Joints;
use super::meeting::{Ended, Kept, Meeting, Question};
use super::{
    Halt, Tried, WITHIN, band, beside_owed, crease_clean, crown, keep_for_last, on_share, parting,
    widened,
};
use crate::error::CheckError;
use crate::findings::{Undecided, Why};
use crate::gaps::{Found, Lifts};

mod asking;
mod banding;
mod clearing;
mod cuts;
mod nets;
mod strips;

/// What the intersector answers of a pair; nothing where the pair is answered in closed form.
#[derive(Default)]
pub(super) struct Answers {
    /// The answer of each ask.
    pub(super) traced: Vec<Traced>,
    /// Where each traced answer's ask lies in space, for a shared piece it finds (module doc,
    /// "Coincident surfaces", "A shared piece found by an ask"): the images of the ask's two
    /// boxes (`None` where one is not enclosed), and the nets' pads.
    pub(super) scopes: Vec<([Option<Extent3d>; 2], f64)>,
    /// Whether an ask whose surfaces are proved apart in direction is left with a shared piece
    /// and no curve known (module doc, "Narrow asks across a crossing").
    pub(super) unsettled: bool,
    /// The curves two rounds with one crown plane share in an ask that found a shared piece, by the
    /// answer they belong to (module `crown`).
    pub(super) crowned: BTreeMap<usize, crown::Crowns>,
}

/// What was read of a pair before it was asked, for its scores to read again.
pub(super) struct Before {
    /// The balls proved about places inside a shared edge ([`band::graze`]).
    pub(super) grazes: Vec<Local>,
    /// How far the bands' dropped tube end runs reach from each of [`corners_in`](super::corners_in)
    /// (0 where none, and where nothing is traced).
    pub(super) runs: Vec<f64>,
    /// How far each laid edge's trims lie from it.
    pub(super) trims: band::Trims,
}

impl Before {
    /// That of a pair answered in closed form: its trims alone.
    pub(super) fn untraced(meeting: &Meeting<'_>, joints: &Joints) -> Self {
        Self {
            grazes: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::of(meeting.body, &joints.shared),
        }
    }
}

impl Answers {
    /// Takes the answer `asked` of one ask in; a refusal, or an end of the budget, ends the pair.
    fn take(
        &mut self,
        asking: &Asking<'_, '_, '_>,
        (ea, eb): (Extent2d, Extent2d),
        asked: Result<Traced, SsiError>,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<(), Ended> {
        let &Meeting {
            a,
            b,
            ia,
            ib,
            res,
            allowed,
            ..
        } = asking.meeting;
        let (meeting, [sa, sb]) = (asking.meeting, asking.surfaces);
        let ([ba, bb], shared) = (&meeting.bounds, &asking.joints.shared);
        let [pad_a, pad_b] = asking.nets.pads;
        match asked {
            // A net within a bound of its face widens each branch's distance from the
            // faces' intersection by both bounds (module doc, "Procedural faces as their nets").
            Ok(t) => {
                // The tangent curves are read as they stand; that the faces may meet beside
                // them is listed, not passed over (row PF7402).
                out.owed.extend(beside_owed(&t, [ia, ib]));
                // perf: two box enclosures per ask that finds a shared piece.
                let images = if t.coincident.is_empty() {
                    [None, None]
                } else {
                    [sa.box_over(ea), sb.box_over(eb)]
                };
                // perf: up to 512 chords, only for a shared piece of two tori.
                if !t.coincident.is_empty() {
                    match crown::Crowns::of([sa, sb], images, &t.coincident, allowed, budget, stop)
                    {
                        Ok(Some(c)) => {
                            self.crowned.insert(self.traced.len(), c);
                        }
                        Ok(None) => {}
                        Err(h) => return meeting.halt(h, out),
                    }
                }
                self.scopes.push((images, pad_a + pad_b));
                self.traced.push(widened(t, pad_a + pad_b));
            }
            Err(SsiError::Stopped) => return Err(CheckError::Cancelled.into()),
            Err(SsiError::Budget(_)) => {
                out.undecided.push(meeting.open(Why::Exhausted));
                return Err(Ended::Answered);
            }
            Err(cause) => {
                // Two faces proved to part from an edge they share cross nowhere, whatever the
                // tracer could not follow beside it (module `parting`, row PF13385).
                // perf: asked only for a pair that is undecided else.
                let part = !shared.is_empty()
                    && match parting::faces_only_part(
                        [a.surface(), b.surface()],
                        [&ba.list, &bb.list],
                        shared,
                        [allowed, res.zone().mm()],
                        budget,
                        stop,
                    ) {
                        Ok(part) => part,
                        Err(h) => return meeting.halt(h, out),
                    };
                if !part {
                    out.undecided.push(Undecided::SsiRefused {
                        a: ia,
                        b: ib,
                        cause,
                    });
                }
                return Err(Ended::Answered);
            }
        }
        Ok(())
    }
}

/// Asks the intersector what the proofs before it leave of the pair, one piece of either face's box
/// against one of the other's at a time. The pair ends here where a proof or an ask settles it,
/// refuses it, or runs out.
pub(super) fn trace<'n, 'b: 'n>(
    meeting: &Meeting<'b>,
    joints: &Joints,
    question: Question,
    mut tried: Tried,
    lifts: Lifts,
    kept: &mut Kept<'n, 'b>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(Answers, Before), Ended> {
    let &Meeting {
        a,
        b,
        zone,
        allowed,
        ..
    } = meeting;
    let whole = meeting.whole();
    let &Joints {
        ref shared, slow, ..
    } = joints;
    let check_contact = question.check_contact;
    // Two walls either side of a plane that the rims of both lie on, or of a surface through the rim
    // they share (module doc, "Either side of a plane"): every common point is within the allowance
    // of one of the rims, so no crossing farther from both than that.
    // Whether shells apart touch there is left to the search.
    // perf: the cells of two faces for a pair of analytic walls about to be traced.
    // perf: where the shared rim lies on no plane, its pieces and their pairs too, 1,000 to 7,100
    // units where two tubes were proved and 10,000 at most, proved or not; the pair is then not
    // traced where it is proved (PF11512).
    if !check_contact {
        match scx_bodyq::meet_at_rims_on_a_plane(a, b, allowed, budget, stop) {
            Ok(Some(near)) if near <= allowed => return Err(Ended::Answered),
            Ok(_) => {}
            Err(e) => return meeting.halt(e.into(), out),
        }
    }
    // A plane and a ring that no closed form answers, from the ring's heights over the plane.
    // perf: a pair the cells leave open pays for them, 4,096 at most, and is traced as before.
    if tried.ringed && !slow {
        tried.creased = true;
        let most = band::crease::Cells::Most;
        if crease_clean(
            whole,
            shared,
            zone,
            &mut kept.spans,
            most,
            budget,
            &mut out.asked,
        ) {
            return Err(Ended::Answered);
        }
    }
    let within = Length::from_mm(allowed * WITHIN);
    // The rim strips (module doc): two units, one a face.
    if budget.charge(2).is_err() {
        out.undecided.push(meeting.open(Why::Exhausted));
        return Err(Ended::Answered);
    }
    let nets = Nets::of(meeting, shared, kept, budget, stop, out)?;
    let strips = Strips::of(
        meeting,
        joints,
        check_contact,
        &nets,
        kept,
        budget,
        stop,
        out,
    )?;
    let (banding, mut corner_reads) = Banding::of(
        meeting, joints, &nets, &strips, within, lifts, kept, budget, stop, out,
    )?;
    let mut asked = banding.asks(meeting, strips.face_speeds[0].as_ref());
    let asking = Asking::of(meeting, joints, &nets, &banding);
    let mut cuts = Cuts::of(
        &asking,
        &mut corner_reads,
        &mut kept.hole_speeds,
        budget,
        stop,
        out,
    )?;
    cuts.out_of(banding.boxes, &mut asked);
    cuts::past_ends(&asking, &mut asked);
    cuts::vanishing(&asking, &mut asked, budget, stop, out);
    let terms = Terms::of(meeting, &nets, within);
    let mut clearing = Clearing::of(&asking, &strips.at_corners, check_contact, terms.reach);
    let formed = asking.formed(&asked, terms.reach);
    let mut answers = Answers {
        traced: Vec::with_capacity(formed.len()),
        ..Answers::default()
    };
    let Kept { spans, cells, .. } = kept;
    for (ea, eb) in formed {
        if clearing.clears(&asking, &cuts.balls, (ea, eb), budget, stop, out)? {
            continue;
        }
        // The crease proof where it was not tried before the strips (above).
        if !tried.creased {
            tried.creased = true;
            if crease_clean(
                whole,
                shared,
                zone,
                spans,
                band::crease::Cells::Most,
                budget,
                &mut out.asked,
            ) {
                return Err(Ended::Answered);
            }
        }
        // perf: charge the cell proof to the pair's existing share for
        // boundary proofs. Anything left open takes the usual ask.
        // perf: PF10001: a pair it does not settle pays for up to `Joint`'s cap of cell pairs
        // and is asked as before. PF10203: of 6,396 pairs of rounded segments whose cells run past
        // the 1,024th pair (radius 0.3 to 0.6), 19 are left so, none of them a torus's; the rest are settled
        // in about a third of the units and half of the time they took with the cells alone.
        if let Some(joint) = &mut cuts.tip
            && on_share(budget, &mut out.asked, |own| {
                joint.clear([a, b], [ea, eb], &mut clearing.sides, allowed, own, stop)
            })
            .is_some()
        {
            continue;
        }
        // What two nets that a plane may part keep of the grant for that proof, asked last
        // ([`HALVES_SHARE`]).
        if !tried.aside {
            tried.aside = true;
            match keep_for_last([a, b], shared, budget, stop, &mut out.asked) {
                Ok(()) => {}
                Err(HalvesEnd::Exhausted) => return meeting.halt(Halt::Exhausted, out),
                Err(HalvesEnd::Cancelled) => return meeting.halt(Halt::Cancelled, out),
            }
        }
        let asked = asking.ask(
            &terms,
            (ea, eb),
            cells,
            &mut answers.unsettled,
            budget,
            stop,
        );
        answers.take(&asking, (ea, eb), asked, budget, stop, out)?;
    }
    let before = Before {
        grazes: cuts.grazes,
        runs: cuts.runs,
        trims: banding.trims,
    };
    Ok((answers, before))
}
