// Written for solidcorex. Apache-2.0.
//! Rounds that run into chamfers at a corner, in two passes (rows `PF8759`, `PF8825`): the
//! chamfers first, then the rounds on what they leave of their edges, which end on them.
//!
//! **The corners.** A vertex where three or more blends of one convexity meet, rounds and
//! chamfers (or another chord) among them. A chamfer is a plane cut that no ball touches along
//! a tangent there, so a round ends where its surface runs out over the nearest chamfer, and
//! rounds that reach each other before it meet as they do on the chamfered body: the result
//! is the one the same asks give one after the other, chamfers first.
//!
//! **Against one patch.** The pin's kernel spans two rounds and a chamfer with one three-sided
//! patch through their rails' crossings (its convex N x N corner, row `PF2442`, which scx
//! followed until row `PF8825`). That patch stands out past the chamfer's own plane at every
//! size asked: by 0.008 at a chamfer of 0.1 beside rounds of 0.5, by 0.084 at 0.5, and at
//! large chamfers it adds to the body it should cut. The pin's own operation takes one kind of
//! blend a call and never makes it.
//!
//! A setback asked at the corner, by its style or as a distance, is kept: the corner is then
//! set back as asked. So is one with a round of a law, whose radii are placed from the vertex the
//! chamfers take away.
//!
//! **Which picks go first**: the chamfers of these corners, and every pick joined to them at a
//! vertex that is not one of these corners, so that no other corner is parted. Where that
//! brings in a round of one of these corners there is no order (row `PF9001`: an inside edge
//! chamfered between edges all rounded, which its far corner wants first and its near one
//! together with that corner's rounds; or a post's outer edge, the same the other way
//! round). Three such picks along lines between planes then keep the patch, with a warning
//! that names the corner ([`scx_brep::op::NotHonoured::RoundsNotOnChamfer`]); any other is
//! refused ([`crate::InsertError::MixedOrder`]). Such a corner's own chamfers stay with its
//! rounds, and so do the chamfers they are joined to; the others go first all the same.
//!
//! Decided from the plan and the body before anything is built. Work: a read of each corner's
//! asks, for each corner held a walk along the chamfers joined to it, and the scan of the asked
//! edges' ends for picks that conflict, again for each such corner.

use scx_brep::{Brep, EdgeId, VertexId};
use scx_surface::blend::Section;

use super::saddle::Saddle;
use super::{CornerRoute, ask_of};
use crate::plan::Plan;
use crate::{BlendAsk, BlendOptions, Corner, CornerChoice, CornerKind, Size};

/// The passes of `asks` planned as `plan` on `body` (module docs); `None` where no corner is
/// one, or none of them has an order and each keeps its patch.
///
/// # Errors
///
/// The vertex of the first of these corners that has no order and no patch either.
pub(crate) fn bevel_rim(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
) -> Result<Option<Saddle>, VertexId> {
    let chord = |e: EdgeId| ask_of(plan, asks, e).is_some_and(|a| a.section == Section::Chord);
    let law = |e: EdgeId| ask_of(plan, asks, e).is_some_and(|a| matches!(a.size, Size::Law(_)));
    let mut held: Vec<(&Corner, Vec<EdgeId>, Vec<EdgeId>)> = Vec::new();
    for c in plan.corners() {
        let v = c.vertex();
        if !matches!(c.kind(), CornerKind::Meet { bend: Some(_) })
            || opts.corner_style(v) == CornerChoice::Setback
            || c.blended().iter().any(|&e| opts.asked(e, v).is_some())
        {
            continue;
        }
        let (chords, rounds): (Vec<EdgeId>, Vec<EdgeId>) =
            c.blended().iter().partition(|&&e| chord(e));
        if c.blended().len() > 2
            && !rounds.is_empty()
            && !chords.is_empty()
            && !rounds.iter().any(|&e| law(e))
        {
            held.push((c, chords, rounds));
        }
    }
    let corners: Vec<VertexId> = held.iter().map(|(c, ..)| c.vertex()).collect();
    let with: Vec<Vec<EdgeId>> = held
        .iter()
        .map(|(_, chords, _)| joined(body, asks, chords.clone(), &corners))
        .collect();
    // no order: a round of one of these corners would go first, or a pick at a corner that is
    // itself without one (whose patch wants all three picks in one pass)
    let mut parted: Vec<bool> = with
        .iter()
        .map(|w| {
            held.iter()
                .any(|(_, _, rounds)| rounds.iter().any(|e| w.contains(e)))
        })
        .collect();
    loop {
        let more: Vec<bool> = with
            .iter()
            .zip(&parted)
            .map(|(w, &p)| {
                p || held
                    .iter()
                    .zip(&parted)
                    .any(|((c, ..), &p)| p && c.blended().iter().any(|e| w.contains(e)))
            })
            .collect();
        if more == parted {
            break;
        }
        parted = more;
    }
    let mut first: Vec<EdgeId> = Vec::new();
    for (((c, ..), w), parted) in held.iter().zip(with).zip(parted) {
        if !parted {
            for e in w {
                if !first.contains(&e) {
                    first.push(e);
                }
            }
        } else if !matches!(
            super::classify(body, plan, asks, c, opts),
            CornerRoute::ConvexNxN
        ) {
            return Err(c.vertex());
        }
    }
    if first.is_empty() {
        return Ok(None);
    }
    Ok(Some(Saddle {
        first,
        corners: Vec::new(),
        rolled: false,
        owed: Vec::new(),
        doubt: None,
        in_turn: true,
        used_up: Vec::new(),
        limits: Vec::new(),
    }))
}

/// `from`, and every edge asked joined to them at a vertex that is not one of `held`'s, each
/// once.
fn joined(body: &Brep, asks: &[BlendAsk], from: Vec<EdgeId>, held: &[VertexId]) -> Vec<EdgeId> {
    let (mut out, mut next) = (Vec::new(), from);
    while let Some(e) = next.pop() {
        if out.contains(&e) {
            continue;
        }
        out.push(e);
        let ends = body.edge(e).map_or_else(Vec::new, |x| x.ends().to_vec());
        for v in ends {
            if held.contains(&v) {
                continue;
            }
            if let Some(x) = body.vertex(v) {
                next.extend(
                    x.edges()
                        .map(scx_brep::Edge::id)
                        .filter(|o| asks.iter().any(|a| a.edges.contains(o))),
                );
            }
        }
    }
    out
}
