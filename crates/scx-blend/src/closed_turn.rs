// Written for solidcorex. Apache-2.0.
//! A closed edge meeting itself at an angle, split in two before the blend (row `PF1930`,
//! pin #2349's closed Turn, `SmFilletNx1ClosedCorner::MakeCornerTopology` and its
//! `need_split`).
//!
//! A closed edge whose two ends meet at its vertex with turned tangents (the pin's teardrop
//! prism: one cubic whose ends meet at a point, extruded, its rim one closed edge on one
//! wall with a seam) is no closed chain: its round cannot run on through the vertex. The pin
//! takes the vertex as a corner of the one edge's round with itself, Mitred: the round turns
//! there as two rounds turn at a side edge, the wall's seam the side edge, and the round is
//! split in two (`need_split`) so that its two ends are two faces meeting on the mitre.
//!
//! Here the edge itself is split in two first ([`scx_local::split_edge`]), at the middle of
//! its interval, the pin's split parameter where the edge's curve has no G1 knot
//! (`c1_collect_points`, `ivl.evaluate(0.5)`). The two halves are an ordinary chain of two
//! edges, open at the vertex, and the vertex an ordinary Turn of two rounds beside the
//! seam: the rails on the wall leave across its sharp seam ([`crate::leave`]'s seam
//! candidates) and the pair of faces at the turn is read beside the seam's face
//! ([`crate::turn`]'s `pair_at`). The halves' two rounds meet smoothly at the middle, so the
//! result has the pin's faces: the two round faces where the pin splits its one.
//!
//! **Differences from the pin.** Where the edge's curve has G1 knots, the pin splits at the
//! middle one of them, here at the interval's middle still: the split only places the
//! boundary between the two round faces, which meet tangentially across it.
//!
//! The split's changes are composed with the blend's, so the result's changes are told from
//! the body as given; the made half of each split edge is asked with the edge it came from.

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape};

use crate::plan::BlendAsk;
use crate::{Blended, InsertError, TraceError};

/// The body with each asked closed edge that turns at its vertex split in two, what that
/// changed, and the asks with each made half beside its edge.
pub(crate) struct Split {
    /// The body split.
    pub body: Brep,
    /// What the split changed.
    pub changes: Changes,
    /// The asks, each made half in its edge's ask.
    pub asks: Vec<BlendAsk>,
    /// Each made half and the edge it was split from.
    pub halves: Vec<(EdgeId, EdgeId)>,
}

/// [`Split`] of `body` for `asks`: `None` where no asked edge is closed and turns at its
/// vertex (module docs).
///
/// # Errors
///
/// [`InsertError::ClosedTurn`] where the split is refused; [`InsertError::Exhausted`] and
/// [`InsertError::Stopped`].
pub(crate) fn split(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Split>, InsertError> {
    let mut out: Option<Split> = None;
    for (i, ask) in asks.iter().enumerate() {
        for &e in &ask.edges {
            let on = out.as_ref().map_or(body, |s| &s.body);
            let Some(t) = turns_at(on, e, ask)? else {
                continue;
            };
            let split = scx_local::split_edge(on, e, t, cx)
                .map_err(|cause| InsertError::ClosedTurn { edge: e, cause })?;
            let scx_local::SplitAt::Made { edge: half, .. } = split.at else {
                // the middle of a closed edge's interval is no end of it
                continue;
            };
            let d = split.done;
            out = Some(match out.take() {
                None => {
                    let mut asks = asks.to_vec();
                    if let Some(a) = asks.get_mut(i) {
                        a.edges.push(half);
                    }
                    Split {
                        body: d.body,
                        changes: d.changes,
                        asks,
                        halves: vec![(half, e)],
                    }
                }
                Some(mut s) => {
                    if let Some(a) = s.asks.get_mut(i) {
                        a.edges.push(half);
                    }
                    s.halves.push((half, e));
                    Split {
                        changes: s.changes.then(d.changes, &d.body, |o| o),
                        body: d.body,
                        asks: s.asks,
                        halves: s.halves,
                    }
                }
            });
        }
    }
    Ok(out)
}

/// Where closed edge `e` of `ask` is split (the middle of its interval), where its ends meet
/// at its vertex turned, past the joint the ask's blend runs on through ([`crate::chain`]'s
/// joint test, as the plan reads a single closed edge's join); `None` for an edge that is
/// not closed, is collapsed, runs on into itself, or is not in the body (the plan refuses
/// that by name), and where the joint is not read: the plan reads it again, as it reads every
/// closed edge's join, and refuses by that cause, so nothing is split for it here.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
fn turns_at(body: &Brep, e: EdgeId, ask: &BlendAsk) -> Result<Option<f64>, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let v = edge.start().id();
    if edge.end().id() != v {
        return Ok(None);
    }
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(None);
    };
    match crate::chain::rolls_on(body, e, e, v, Some(ask.size.scale())) {
        Ok(false) => Ok(Some(interval.min() + 0.5 * interval.length())),
        Err(TraceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => Err(InsertError::Stopped),
        // runs on through, or not this edge's split to decide: the plan's own read of the
        // join refuses it
        Ok(true) | Err(_) => Ok(None),
    }
}

/// The blend `blended` of the split body as one of the body given (module docs): the split's
/// changes composed with the blend's, and each made half named by the edge it was split
/// from, in the faces made.
pub(crate) fn join(split: &Split, blended: Blended) -> Blended {
    let Blended {
        done,
        mut made,
        corners,
        ends: _,
    } = blended;
    let corners = crate::made_corner::traced(corners, &split.changes);
    let changes = split.changes.clone().then(done.changes, &done.body, |o| o);
    let of = |e: EdgeId| {
        split
            .halves
            .iter()
            .find(|(half, _)| *half == e)
            .map_or(e, |&(_, from)| from)
    };
    for m in &mut made {
        m.edge = of(m.edge);
    }
    Blended::new(
        scx_brep::op::Done::new(done.body, changes, done.report),
        made,
        corners,
    )
}
