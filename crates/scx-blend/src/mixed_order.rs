// Written for solidcorex. Apache-2.0.
//! The order in which one blend's chains are built where rounds of both bends meet (row
//! `PF7198`).
//!
//! The pin has no order: its one call builds every round and fills each corner by its own
//! patch (`SmFilletCorner::Create`, `FilletSession::create_corners`), so one corner never
//! changes another. Here a Mixed corner takes one of two ways:
//!
//! - **filled**: a post's foot, one convex upright between two concave foot edges (row
//!   `PF1712`), and the two corners of rows `PF2421` and `PF2424`. Its rounds are built in one
//!   call, its face the pin's concave N x N patch ([`crate::CornerRoute::ConcaveNxN`]);
//! - **wrapped**: a notch's corner, one concave upright between two convex edges (rows
//!   `BL11`, `BL32`). The concave round comes first and the convex one runs around it.
//!
//! **Per group.** Chains that meet at a corner form a group, and each group is decided from
//! its own corners alone, so no corner reads what is asked elsewhere on the body:
//!
//! 1. no Mixed corner, or only filled ones: one call;
//! 2. only wrapped ones: the concave chains, then the convex ones;
//! 3. both: chains that must share a call (at a filled corner, and at every corner that is
//!    not Mixed) are one part, and the parts are built in the order the wrapped corners ask;
//! 4. both, where that order runs in a circle (an L-shaped boss: its concave upright before
//!    its top edges, those with its convex uprights, those with its foot, that with the
//!    concave upright): one call, as the pin's, every Mixed corner of the group filled.
//!
//! Between planes the patch of a filled corner is the exact ring torus the wrap makes
//! (`crate::mixed::concave_nxn`), so 4 gives the solid the wrap would. Passes cannot stand in
//! for it: with one radius everywhere, whichever loop came after the finished uprights would
//! roll a ball in a round of its own radius, where the round shrinks to a point. A circle
//! through a Mixed corner that is not the pin's concave N x N corner has no order that is
//! right at every corner, and is refused before anything is built
//! ([`crate::InsertError::MixedOrder`]).

use std::collections::BTreeSet;

use scx_brep::{EdgeId, VertexId};
use scx_surface::blend::Section;

use crate::BlendAsk;
use crate::corner::{self, CornerEvent, CornerRoute};
use crate::plan::{Bend, Corner, Plan};

/// How a Mixed corner is built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Way {
    /// In one call with all its rounds, its face the pin's concave N x N patch.
    Filled {
        /// Whether its whole group goes with it in one call (rows `PF2421`, `PF2424`); a post's
        /// foot leaves the rest of its group its own order.
        all: bool,
    },
    /// The concave rounds first, the convex ones around them.
    Wrapped,
}

/// The pass each chain of a plan is built in, and the corners filled in their pass.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Order {
    pass: Vec<usize>,
    count: usize,
    filled: Vec<VertexId>,
}

impl Order {
    /// The number of passes.
    pub(crate) const fn count(&self) -> usize {
        self.count
    }

    /// Whether the corner at `v` is filled in one call with its rounds.
    pub(crate) fn fills(&self, v: VertexId) -> bool {
        self.filled.contains(&v)
    }

    /// The pass that builds the round on `e`.
    pub(crate) fn pass_of(&self, plan: &Plan, e: EdgeId) -> Option<usize> {
        chain_of(plan, e).and_then(|c| self.pass.get(c)).copied()
    }

    /// `asks` less every edge not built in `pass`, each ask's size and section kept; an ask
    /// with no edge in the pass is left out. An arc the plan bridges is on no chain (row
    /// `PF102`): it goes with the rounds beside it.
    pub(crate) fn asks_in(&self, plan: &Plan, asks: &[BlendAsk], pass: usize) -> Vec<BlendAsk> {
        // the bridged edges of the pass
        let bridged: Vec<EdgeId> = (plan.bridges().iter())
            .filter(|b| self.pass_of(plan, b.flanks[0]) == Some(pass))
            .flat_map(|b| b.edges.iter().copied())
            .collect();
        asks.iter()
            .enumerate()
            .filter_map(|(i, ask)| {
                let mut edges: Vec<EdgeId> = plan
                    .chains()
                    .iter()
                    .zip(&self.pass)
                    .filter(|(c, p)| c.ask() == i && **p == pass)
                    .flat_map(|(c, _)| c.chain().links().iter().flat_map(|l| l.pieces().iter()))
                    .collect();
                if !bridged.is_empty() {
                    let asked: BTreeSet<EdgeId> = ask.edges.iter().copied().collect();
                    edges.extend(bridged.iter().filter(|e| asked.contains(e)));
                }
                (!edges.is_empty()).then(|| BlendAsk {
                    edges,
                    size: ask.size.clone(),
                    section: ask.section,
                })
            })
            .collect()
    }
}

/// The chain of `plan` that holds `e`.
fn chain_of(plan: &Plan, e: EdgeId) -> Option<usize> {
    plan.chains()
        .iter()
        .position(|c| c.chain().links().iter().any(|l| l.covers(e)))
}

/// The edges of `plan`'s chains, those of chains that meet at a corner together: the groups
/// each decided from its own corners (module docs).
pub(crate) fn groups(plan: &Plan) -> Vec<Vec<EdgeId>> {
    let n = plan.chains().len();
    let mut sets = Sets::new(n);
    for corner in plan.corners() {
        let chains: Vec<usize> = (corner.blended().iter())
            .filter_map(|&e| chain_of(plan, e))
            .collect();
        sets.join_all(&chains);
    }
    let mut out = vec![Vec::new(); n];
    for (i, c) in plan.chains().iter().enumerate() {
        if let Some(edges) = out.get_mut(sets.of(i)) {
            edges.extend(c.chain().links().iter().flat_map(|l| l.pieces().iter()));
        }
    }
    out
}

/// Sets of `0..n`, each named by its least member.
pub(crate) struct Sets(Vec<usize>);

impl Sets {
    pub(crate) fn new(n: usize) -> Self {
        Self((0..n).collect())
    }

    pub(crate) fn of(&self, mut i: usize) -> usize {
        while let Some(&up) = self.0.get(i)
            && up != i
        {
            i = up;
        }
        i
    }

    pub(crate) fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.of(a), self.of(b));
        if let Some(slot) = self.0.get_mut(a.max(b)) {
            *slot = a.min(b);
        }
    }

    fn join_all(&mut self, all: &[usize]) {
        for w in all.windows(2) {
            if let [a, b] = w {
                self.join(*a, *b);
            }
        }
    }
}

/// A corner with the chains that meet there and, where it is Mixed, its way.
struct Met<'a> {
    corner: &'a Corner,
    chains: Vec<usize>,
    way: Option<Way>,
}

/// The order of `plan`'s chains (module docs), where `routes` are its corners' routes. Work:
/// topology.
///
/// # Errors
///
/// The vertex of a corner no order takes.
pub(crate) fn order(
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
) -> Result<Order, VertexId> {
    let n = plan.chains().len();
    let mut groups = Sets::new(n);
    let met: Vec<Met<'_>> = plan
        .corners()
        .iter()
        .zip(routes)
        .map(|(corner, (_, route))| {
            let mut chains: Vec<usize> = corner
                .blended()
                .iter()
                .filter_map(|&e| chain_of(plan, e))
                .collect();
            chains.sort_unstable();
            chains.dedup();
            groups.join_all(&chains);
            let way = (*route == CornerRoute::Built(CornerEvent::Mixed))
                .then(|| way_of(plan, asks, corner));
            Met {
                corner,
                chains,
                way,
            }
        })
        .collect();
    // the two rounds beside a bridged arc (row PF102) go with it, so in one pass
    let bridged: Vec<Vec<usize>> = (plan.bridges().iter())
        .map(|b| b.flanks.iter().filter_map(|&e| chain_of(plan, e)).collect())
        .collect();
    for flanks in &bridged {
        groups.join_all(flanks);
    }
    let bends: Vec<Bend> = plan.chains().iter().map(crate::Planned::bend).collect();
    let mut pass: Vec<Option<usize>> = vec![None; n];
    let mut filled = Vec::new();
    for root in (0..n).filter(|&c| groups.of(c) == c) {
        let members: Vec<usize> = (0..n).filter(|&c| groups.of(c) == root).collect();
        let here: Vec<&Met<'_>> = met
            .iter()
            .filter(|m| m.chains.first().is_some_and(|&c| groups.of(c) == root))
            .collect();
        let mixed: Vec<&&Met<'_>> = here.iter().filter(|m| m.way.is_some()).collect();
        // rows PF2421 and PF2424: the pin's one call for the whole group, where every Mixed corner of it can be filled
        let one_call = mixed
            .iter()
            .all(|m| matches!(m.way, Some(Way::Filled { .. })))
            || (mixed
                .iter()
                .any(|m| m.way == Some(Way::Filled { all: true }))
                && mixed
                    .iter()
                    .all(|m| corner::concave_nxn(plan, asks, m.corner)));
        if one_call {
            // convex rounds alone go with the last pass, as rounds that touch no other
            let alone =
                mixed.is_empty() && members.iter().all(|&c| bends.get(c) == Some(&Bend::Convex));
            for &c in &members {
                if let (Some(slot), false) = (pass.get_mut(c), alone) {
                    *slot = Some(0);
                }
            }
            filled.extend(mixed.iter().map(|m| m.corner.vertex()));
            continue;
        }
        if mixed.iter().all(|m| m.way == Some(Way::Wrapped)) {
            for &c in &members {
                if let (Some(slot), Some(bend)) = (pass.get_mut(c), bends.get(c)) {
                    *slot = Some(usize::from(*bend == Bend::Convex));
                }
            }
            continue;
        }
        if let Some(levels) = by_parts(n, &members, &here, &bends, &bridged) {
            for (c, level) in levels {
                if let Some(slot) = pass.get_mut(c) {
                    *slot = Some(level);
                }
            }
            filled.extend(
                mixed
                    .iter()
                    .filter(|m| m.way != Some(Way::Wrapped))
                    .map(|m| m.corner.vertex()),
            );
            continue;
        }
        // a circle: the pin's one call for the group
        if let Some(m) = mixed
            .iter()
            .find(|m| !corner::concave_nxn(plan, asks, m.corner))
        {
            return Err(m.corner.vertex());
        }
        for &c in &members {
            if let Some(slot) = pass.get_mut(c) {
                *slot = Some(0);
            }
        }
        filled.extend(mixed.iter().map(|m| m.corner.vertex()));
    }
    let count = pass.iter().flatten().max().map_or(1, |m| m + 1);
    let pass: Vec<usize> = pass.into_iter().map(|p| p.unwrap_or(count - 1)).collect();
    // every arc the plan bridges has its ask and one pass, or its corner would stay sharp
    let asked: BTreeSet<EdgeId> = if plan.bridges().is_empty() {
        BTreeSet::new()
    } else {
        asks.iter().flat_map(|a| a.edges.iter().copied()).collect()
    };
    let kept = |b: &crate::tight::Bridge| {
        let beside = b
            .flanks
            .map(|e| chain_of(plan, e).and_then(|c| pass.get(c)));
        beside[0].is_some() && beside[0] == beside[1] && b.edges.iter().all(|e| asked.contains(e))
    };
    if let Some(b) = plan.bridges().iter().find(|b| !kept(b)) {
        return Err(b.vertices[0]);
    }
    Ok(Order {
        pass,
        count,
        filled,
    })
}

/// How the Mixed `corner` is built. Filled where it is the pin's concave N x N corner and has
/// at most one convex round (row `PF1712`: the convex round would end at a smooth vertex no
/// wrap can take), or two convex rounds about a concave chamfer (row `PF2421`: a chamfer's
/// sides are no arc to wrap around), or of two radii about a concave round (row `PF2424`: a
/// wrap carries one radius). Convex rounds of one radius keep the wrap, the closed form.
fn way_of(plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Way {
    if !corner::concave_nxn(plan, asks, corner) {
        return Way::Wrapped;
    }
    let bent = |bend: Bend| -> Vec<EdgeId> {
        let on = |e: &EdgeId| corner::bend_of(plan, *e) == Some(bend);
        corner.blended().iter().copied().filter(on).collect()
    };
    let (convex, concave) = (bent(Bend::Convex), bent(Bend::Concave));
    let chamfered = matches!(concave[..], [e] if corner::ask_of(plan, asks, e)
        .is_some_and(|a| a.section == Section::Chord));
    let two_radii = corner.blended().len() == 3
        && convex.len() == 2
        && concave.len() == 1
        && corner
            .blended()
            .iter()
            .all(|&e| corner::ball_round(plan, asks, e))
        && !corner::equal_sizes(plan, asks, &convex);
    if convex.len() <= 1 {
        Way::Filled { all: false }
    } else if chamfered || two_radii {
        Way::Filled { all: true }
    } else {
        Way::Wrapped
    }
}

/// The level of each of `members` where chains that must share a call are one part and each
/// wrapped corner of `here` puts its concave part before its convex one; `None` where that
/// runs in a circle.
fn by_parts(
    n: usize,
    members: &[usize],
    here: &[&Met<'_>],
    bends: &[Bend],
    bridged: &[Vec<usize>],
) -> Option<Vec<(usize, usize)>> {
    let mut parts = Sets::new(n);
    for flanks in bridged {
        parts.join_all(flanks);
    }
    let mut before: Vec<(usize, usize)> = Vec::new();
    for m in here {
        if m.way == Some(Way::Wrapped) {
            let bent = |bend: Bend| -> Vec<usize> {
                let on = |c: &usize| bends.get(*c) == Some(&bend);
                m.chains.iter().copied().filter(on).collect()
            };
            let (concave, convex) = (bent(Bend::Concave), bent(Bend::Convex));
            parts.join_all(&concave);
            parts.join_all(&convex);
            if let (Some(&a), Some(&b)) = (concave.first(), convex.first()) {
                before.push((a, b));
            }
        } else {
            parts.join_all(&m.chains);
        }
    }
    let mut level = vec![0_usize; n];
    // a chain of parts is no longer than the group, so one round more finds a circle
    for _ in 0..=members.len() {
        let mut moved = false;
        for &(a, b) in &before {
            let (a, b) = (parts.of(a), parts.of(b));
            let least = level.get(a)? + 1;
            let at = level.get_mut(b)?;
            if *at < least {
                *at = least;
                moved = true;
            }
        }
        if !moved {
            return members
                .iter()
                .map(|&c| Some((c, *level.get(parts.of(c))?)))
                .collect();
        }
    }
    None
}
