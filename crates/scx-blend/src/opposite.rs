// Written for solidcorex. Apache-2.0.
//! Two edges opposite each other at a corner, blended in one request (row `PF11575`).
//!
//! At a vertex of four edges or more, two edges that share no face there have no wall in common:
//! neither blend's rails reach the other's (a wall parted by a smooth edge is one wall), and each ends on the walls beside the other as it
//! does alone. [`crate::turn::crossed`]'s closed form builds the two in one pass where both are
//! equal rounds between planes, and [`crate::corner`]'s chamfer routes where both chamfers are
//! planes. Every other pair (a loft's leaning edge over a box's upright, two radii) is two
//! blends one after the other, the later one running on into the face the earlier one made: the
//! body less what each takes off alone.
//!
//! **Which first.** The order is read from the body, never from the order of the picks: so the
//! picks' order changes nothing for the pairs built here, constant rounds or equal chamfers on
//! edges that share no wall at the corner. A round is where a ball rolls between two walls, and
//! the other round leaves the surfaces of those walls as they were; that does not show that the
//! second can be trimmed in both orders, and where it can't the other order is tried. The one
//! between planes goes
//! first: its face is a cylinder, which the later one's end meets most simply. A chamfer keeps
//! its distance from its edge, and on a curved wall its face is drawn along the edge that is
//! there: cut first at the corner, that edge is another one and so is its chamfer (up to 0.9
//! mm³ too much taken at 25 degrees of twist and a chamfer of 2, against the section areas
//! summed along the edge). Between planes the face is one plane whatever is left of the edge.
//! So the chamfers on curved walls go first, and two of them opposite each other are not
//! turned.
//!
//! **An inside and an outside edge** (row `PF12079`: a bar that kinks at a corner). Of two blends of
//! opposite convexity at a vertex of four edges the outside one goes first, whatever its walls: the
//! inside one then fills its corner down to what the outside one left of the faces past the vertex.
//! No closed form takes the two together, as they meet on no face. Two chamfers there are turned
//! where all their walls are flat. The inside one first leaves a sliver at the corner that the
//! outside one does not take (0.0008 mm³ at 8 mm on a bar that kinks by 25 and 30 degrees), so
//! they are not built the other way round, and a refusal of the one order is the answer.
//!
//! The pin's `touching_at_corners` (#42478, #43494) turns constant rounds only, after every other
//! route refused, the outside edges first too. Here the choice is read from the corner before
//! anything is built.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::{join, root};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::corner::{CornerRoute, classify_within, equal_sizes, plane_round, same_radius};
use crate::flat_end::plane_of;
use crate::plan::{Bend, BlendAsk, Character, Corner, CornerKind};
use crate::{BlendOptions, Chamfer, InsertError, PlanError, Size, TurnChoice};

/// How opposite edges are built one after the other.
pub(crate) struct Turns {
    /// The asks of each turn, in the order they are built.
    pub(crate) asks: Vec<Vec<BlendAsk>>,
    /// Whether the turns may be built the other way round too: rounds, whose order does not
    /// change the body.
    pub(crate) either_way: bool,
    /// Where two chamfers opposite each other are an inside and an outside one between flat walls:
    /// the vertex, and the outside one's edge, then the inside one's. Where these turns are refused no
    /// other route may answer: each of them cuts the two the other way round.
    pub(crate) only: Option<(VertexId, [EdgeId; 2])>,
}

/// One unit of a walk over the picks, or `n` of them, paid and the stop polled.
pub(crate) fn pay(budget: &mut Budget, stop: &Stop, n: usize) -> Result<(), InsertError> {
    stop.check()?;
    Ok(budget.charge(n as u64)?)
}

/// `e` as the answer where it ends the operation or is the kernel's own fault, through whatever
/// wraps it: a refusal of the plan is the blend's to give, so that the turns are only not read.
fn unread<T>(e: PlanError) -> Result<Option<T>, InsertError> {
    match e {
        PlanError::Exhausted(x) => Err(InsertError::Exhausted(x)),
        PlanError::Stopped => Err(InsertError::Stopped),
        e if refuses(e.kind()) => Ok(None),
        e => Err(InsertError::Plan(e)),
    }
}

/// Whether an error of `kind` says that the geometry asked is not built this way, after which another
/// way may be tried: never a stop, a spent budget or a defect.
pub(crate) const fn refuses(kind: ErrorKind) -> bool {
    matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported)
}

/// The asked edges at one vertex, in sets that share a wall there: one asked edge of each set.
type Apart = (VertexId, Vec<usize>);

/// The vertices where asked edges end that have no wall in common, and `joined` with every two that
/// share one there: the faces at the vertex join the edges on them, and so does a smooth edge from
/// it that parts one wall in two (a flat that runs on into a round), as their rails meet across it as
/// on one face. `None` where such an edge does not read, which is the blend's to refuse.
fn apart_at(
    body: &Brep,
    edges: &[EdgeId],
    joined: &mut [usize],
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Apart>>, InsertError> {
    let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (i, &e) in edges.iter().enumerate() {
        pay(budget, stop, 1)?;
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            let here = at.entry(v).or_default();
            if here.last() != Some(&i) {
                here.push(i);
            }
        }
    }
    let mut apart = Vec::new();
    for (v, here) in at {
        pay(budget, stop, 1)?;
        if here.len() < 2 {
            continue;
        }
        // the sets at this vertex, by place in `here`, and one edge on each face
        let mut sets: Vec<usize> = (0..here.len()).collect();
        let mut on: BTreeMap<FaceId, usize> = BTreeMap::new();
        for (k, &i) in here.iter().enumerate() {
            pay(budget, stop, 1)?;
            let edge = edges.get(i).and_then(|&e| body.edge(e));
            for fin in edge.into_iter().flat_map(scx_brep::Edge::fins) {
                let first = *on.entry(fin.face).or_insert(k);
                join(&mut sets, first, k);
            }
        }
        for o in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
            pay(budget, stop, 1)?;
            let mut fins = o.fins().map(|f| f.face);
            let (Some(f), Some(g), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            let (Some(&a), Some(&b)) = (on.get(&f), on.get(&g)) else {
                continue;
            };
            if root(&mut sets, a) == root(&mut sets, b) {
                continue;
            }
            match crate::plan::character(body, o.id(), size, budget, stop) {
                Ok(Character::Smooth) => join(&mut sets, a, b),
                Ok(_) => {}
                Err(e) => return unread(e),
            }
        }
        let mut firsts = Vec::new();
        for (k, &i) in here.iter().enumerate() {
            match root(&mut sets, k) {
                first if first == k => firsts.push(i),
                first => {
                    if let Some(&first) = here.get(first) {
                        join(joined, first, i);
                    }
                }
            }
        }
        if firsts.len() > 1 {
            apart.push((v, firsts));
        }
    }
    Ok(Some(apart))
}

/// Whether the corner's own closed form takes the blends there at once. Two rounds between
/// planes of different radii are routed to the mitre, but their axes pass apart and it has no
/// section for them where they share no wall.
fn at_once(body: &Brep, corner: &Corner, route: &CornerRoute, one_radius: bool) -> bool {
    matches!(route, CornerRoute::Built(_))
        && (one_radius || !corner.blended().iter().all(|&e| plane_round(body, e)))
}

/// Whether every wall of `edges` is flat, a plane or a spline net that lies in one.
fn between_flats(
    body: &Brep,
    edges: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let tol = body.resolution().approx().mm();
    for f in edges
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(scx_brep::Edge::fins)
    {
        let Some(face) = body.face(f.face) else {
            return Ok(false);
        };
        let read = match face.surface() {
            Surface::Nurbs(net) => net.points().points().len(),
            _ => 1,
        };
        pay(budget, stop, read)?;
        if plane_of(face.surface(), tol).is_none() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The turns of `asks` where edges of it are opposite each other at a corner that is not
/// built at once (the module docs). Every corner is read before any turn is chosen. Edges that meet
/// at a corner built at once, or at one a corner style or a swept turn is asked for, are built
/// together, so that what is asked there is honoured or refused and never lost between two turns.
/// `None` where no corner needs turns, where the edges at one that does have to be built together
/// for another corner's sake, where the asks are not all constant rounds or all equal chamfers, or
/// where a setback or a swept turn is asked of the blend. Of an inside and an outside blend at a
/// vertex of four edges the outside one's turn comes first; `None` where a group that has to be built
/// together would be both.
///
/// Its work is charged to `budget`, whichever way it ends.
///
/// # Errors
///
/// A spent budget, a stop or a defect while the plan or a corner is read.
// perf: PF11575: on a request of two edges or more, a walk over them by their vertices and the edges
// at each vertex two of them meet at. Where two there share no face, whether a smooth edge parts a
// wall of both; where none does, one plan of the request more and each such corner's route
pub(crate) fn turns(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Turns>, InsertError> {
    let round = |a: &BlendAsk| matches!(a.size, Size::Radius(_)) && a.section == Section::Circle;
    let chamfer = |a: &BlendAsk| {
        matches!(a.size, Size::Chamfer(Chamfer::Equal(_))) && a.section == Section::Chord
    };
    // a request of one edge, or one a setback is asked of, costs nothing
    let one = asks.len() < 2 && asks.first().is_none_or(|a| a.edges.len() < 2);
    if one || !opts.setbacks.is_empty() {
        return Ok(None);
    }
    // (as `any_swept`)
    if opts.edge_turns.is_empty() && opts.turn == TurnChoice::Swept {
        return Ok(None);
    }
    for t in &opts.edge_turns {
        pay(budget, cx.stop, 1)?;
        if t.turn == TurnChoice::Swept {
            return Ok(None);
        }
    }
    let chamfers = asks.first().is_some_and(chamfer);
    // the asked edges in the body's order, each with its size
    let mut sized: BTreeMap<EdgeId, f64> = BTreeMap::new();
    for a in asks {
        pay(budget, cx.stop, 1)?;
        if !(if chamfers { chamfer(a) } else { round(a) }) {
            return Ok(None);
        }
        for &e in &a.edges {
            pay(budget, cx.stop, 1)?;
            sized.insert(e, a.size.scale().mm());
        }
    }
    let edges: Vec<EdgeId> = sized.keys().copied().collect();
    let largest = sized.values().copied().fold(0.0, f64::max);
    // the edges built together, by the lowest of each group
    let mut group: Vec<usize> = (0..edges.len()).collect();
    let Some(apart) = apart_at(body, &edges, &mut group, largest, budget, cx.stop)? else {
        return Ok(None);
    };
    if apart.is_empty() {
        return Ok(None);
    }
    let plan = match crate::plan::plan_as(
        body,
        asks,
        cx.doc.resolution().approx(),
        budget,
        cx.stop,
        opts.reads(cx.settings.proofs),
        cx.promotes(),
    ) {
        Ok(plan) => plan,
        Err(e) => return unread(e),
    };
    pay(budget, cx.stop, plan.corners().len())?;
    let corners: BTreeMap<VertexId, &Corner> =
        plan.corners().iter().map(|c| (c.vertex(), c)).collect();
    let mut needs: Vec<(Vec<usize>, bool)> = Vec::new();
    // each asked edge's bend, read where a corner of both bends is met, and the edges on either side
    // of such a corner that wants turns
    let mut bends: BTreeMap<EdgeId, Bend> = BTreeMap::new();
    let (mut inside, mut outside) = (Vec::new(), Vec::new());
    let mut only = None;
    for (v, here) in apart {
        // the route looks its edges up in the plan's chains, and its style among those asked
        let looked = plan.chains().len() + opts.corner_at.len() + opts.edge_turns.len();
        pay(budget, cx.stop, here.len() + looked)?;
        let Some(&corner) = corners.get(&v) else {
            return Ok(None);
        };
        let radius = |e: &EdgeId| sized.get(e).copied();
        let one_radius = chamfers
            || corner.blended().windows(2).all(|w| match w {
                [a, b] => match (radius(a), radius(b)) {
                    (Some(a), Some(b)) => same_radius(a, b),
                    _ => equal_sizes(&plan, asks, w),
                },
                _ => true,
            });
        // an inside and an outside edge at a vertex of four, which no closed form takes: two chamfers
        // only where all their walls are flat, as a chamfer on a curved one is another after the other's
        let mixed = corner.kind() == CornerKind::Mixed
            && here.len() == 2
            && corner.others().len() == 2
            && (!chamfers || between_flats(body, corner.blended(), budget, cx.stop)?);
        // a round running on into the other is a join, and three edges meet: not this rule's
        let together = !(mixed || corner.kind() == CornerKind::Turn)
            || opts.corner_style(v) != crate::CornerChoice::Auto
            || opts.turn_at(corner.blended(), v) == TurnChoice::Swept
            || !mixed && {
                let route = classify_within(body, &plan, asks, corner, opts, budget, cx.stop)?;
                at_once(body, corner, &route, one_radius)
            };
        if !together {
            if mixed {
                if bends.is_empty() {
                    for c in plan.chains() {
                        for e in c.chain().links().iter().flat_map(|l| l.pieces().iter()) {
                            pay(budget, cx.stop, 1)?;
                            bends.insert(e, c.bend());
                        }
                    }
                }
                for &i in &here {
                    match edges.get(i).and_then(|e| bends.get(e)) {
                        Some(Bend::Concave) => inside.push(i),
                        Some(Bend::Convex) => outside.push(i),
                        None => return Ok(None),
                    }
                }
                if let (true, None, Some(&i), Some(&o)) =
                    (chamfers, only, inside.last(), outside.last())
                    && let (Some(&i), Some(&o)) = (edges.get(i), edges.get(o))
                {
                    only = Some((v, [o, i]));
                }
            }
            needs.push((here, mixed));
        } else if let Some((&first, rest)) = here.split_first() {
            for &i in rest {
                join(&mut group, first, i);
            }
        }
    }
    if needs.is_empty() {
        return Ok(None);
    }
    // each group, by its lowest edge, and whether every edge of it lies between planes
    let mut plane: BTreeMap<usize, bool> = BTreeMap::new();
    for (i, &e) in edges.iter().enumerate() {
        pay(budget, cx.stop, 1)?;
        *plane.entry(root(&mut group, i)).or_insert(true) &= plane_round(body, e);
    }
    let mut corners_of: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (k, (here, mixed)) in needs.iter_mut().enumerate() {
        pay(budget, cx.stop, here.len())?;
        for i in here.iter_mut() {
            *i = root(&mut group, *i);
            corners_of.entry(*i).or_default().push(k);
        }
        here.sort_unstable();
        let flat = here.iter().filter(|g| plane.get(g) == Some(&true)).count();
        // two that are built together for another corner, or two chamfers neither of which goes first
        if here.windows(2).any(|w| matches!(w, [a, b] if a == b))
            || (chamfers && !*mixed && (flat > 1 || here.len() - flat > 1))
        {
            return Ok(None);
        }
    }
    // the groups inside and outside at a corner of both bends: none can be both
    pay(budget, cx.stop, inside.len() + outside.len())?;
    let mut groups = |of: Vec<usize>| -> BTreeSet<usize> {
        of.into_iter().map(|i| root(&mut group, i)).collect()
    };
    let (inside, outside) = (groups(inside), groups(outside));
    if !inside.is_disjoint(&outside) {
        return Ok(None);
    }
    // each group takes the first turn that none opposite it has, an inside one after every outside
    // one opposite it: those outside come first, then those to go first of the rest, and each kind in
    // the body's edge order
    let mut order: Vec<(bool, bool, usize)> = plane
        .iter()
        .map(|(&g, &p)| (inside.contains(&g), p == chamfers, g))
        .collect();
    order.sort_unstable();
    let mut turn: BTreeMap<usize, usize> = BTreeMap::new();
    for (_, _, g) in order {
        let mut taken: BTreeSet<usize> = BTreeSet::new();
        let mut from = 0;
        for here in corners_of
            .get(&g)
            .into_iter()
            .flatten()
            .filter_map(|&k| needs.get(k).map(|(here, _)| here))
        {
            pay(budget, cx.stop, here.len())?;
            for x in here {
                let Some(&t) = turn.get(x) else {
                    continue;
                };
                taken.insert(t);
                if inside.contains(&g) && outside.contains(x) {
                    from = from.max(t + 1);
                }
            }
        }
        // at most as many turns are taken as `taken` has, so one of these is free
        let first = (from..=from + taken.len())
            .find(|t| !taken.contains(t))
            .unwrap_or(from);
        turn.insert(g, first);
    }
    // an inside chamfer's late turn can come after that of a flat one opposite it elsewhere, which it
    // has to come before where its own wall is curved
    if chamfers && !inside.is_empty() {
        for (here, _) in needs.iter().filter(|(_, mixed)| !mixed) {
            pay(budget, cx.stop, here.len())?;
            let last_curved = here.iter().filter(|g| plane.get(g) == Some(&false));
            let first_flat = here.iter().filter(|g| plane.get(g) == Some(&true));
            let of = |g: &usize| turn.get(g).copied();
            if last_curved.filter_map(of).max() > first_flat.filter_map(of).min() {
                return Ok(None);
            }
        }
    }
    let count = turn.values().max().map_or(0, |&t| t + 1);
    let mut turns: Vec<Vec<BlendAsk>> = vec![Vec::new(); count];
    for a in asks {
        let mut parts: BTreeMap<usize, Vec<EdgeId>> = BTreeMap::new();
        for &e in &a.edges {
            pay(budget, cx.stop, 1)?;
            if let Ok(i) = edges.binary_search(&e)
                && let Some(&t) = turn.get(&root(&mut group, i))
            {
                parts.entry(t).or_default().push(e);
            }
        }
        for (t, edges) in parts {
            if let Some(turn) = turns.get_mut(t) {
                turn.push(BlendAsk {
                    edges,
                    size: a.size.clone(),
                    section: a.section,
                });
            }
        }
    }
    Ok(Some(Turns {
        asks: turns,
        either_way: !chamfers,
        only,
    }))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
pub(crate) mod tests {
    use super::*;
    use crate::EdgeTurn;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::{Region, Segment};

    /// A prism of `n` sides, and the asks of a round of its upright edges, no two of which meet: one
    /// ask each, or one for all.
    pub(crate) fn uprights(n: u32, one: bool) -> (Brep, Vec<BlendAsk>) {
        let at = |k: u32| {
            let turn = core::f64::consts::TAU * f64::from(k % n) / f64::from(n);
            let (s, c) = (scx_num::fmath::sin(turn), scx_num::fmath::cos(turn));
            Point2::new(50.0 * c, 50.0 * s)
        };
        let doc = scx_brep::Document::default();
        let sides = (0..n).map(|k| Segment::line(at(k), at(k + 1))).collect();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let mm = Length::from_mm;
        let span = scx_make::Span::new(mm(0.0), mm(5.0));
        let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc));
        let body = made.unwrap().body;
        let level = |p: Point3| p.z;
        let picks: Vec<EdgeId> = body
            .edges()
            .filter(|e| (level(e.start().point()) - level(e.end().point())).abs() > 1.0)
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(picks.len(), n as usize);
        let ask = |edges| BlendAsk {
            edges,
            size: Size::Radius(mm(0.01)),
            section: Section::Circle,
        };
        let asks = if one {
            vec![ask(picks)]
        } else {
            picks.into_iter().map(|e| ask(vec![e])).collect()
        };
        (body, asks)
    }

    fn read(
        body: &Brep,
        asks: &[BlendAsk],
        grant: u64,
        stop: &Stop,
    ) -> (Result<bool, InsertError>, u64) {
        read_as(body, asks, &BlendOptions::default(), grant, stop)
    }

    fn read_as(
        body: &Brep,
        asks: &[BlendAsk],
        opts: &BlendOptions,
        grant: u64,
        stop: &Stop,
    ) -> (Result<bool, InsertError>, u64) {
        let doc = scx_brep::Document::default();
        let mut own = PlainCx::new();
        let mut budget = Budget::new(grant);
        let cx = own.cx_stopping(&doc, stop);
        let got = turns(body, asks, opts, &mut budget, &cx);
        (got.map(|t| t.is_some()), budget.used())
    }

    /// Edges that nowhere meet are read once each, not pair by pair, and what is read is paid for:
    /// a grant short of it by any part is spent, and a stop is answered.
    #[test]
    fn picks_that_do_not_meet_are_paid_for_once_each() {
        for one in [true, false] {
            let stop = Stop::new();
            let work = |n: u32| {
                let (body, asks) = uprights(n, one);
                let (got, used) = read(&body, &asks, u64::MAX, &stop);
                assert!(!got.unwrap());
                assert!(used >= u64::from(n), "{n}: {used}");
                used
            };
            assert!(work(800) <= 2 * work(400) + 8);
            let (body, asks) = uprights(12, one);
            let all = read(&body, &asks, u64::MAX, &stop).1;
            for grant in 0..all {
                let (got, used) = read(&body, &asks, grant, &stop);
                assert!(
                    matches!(got, Err(InsertError::Exhausted(_))),
                    "{grant}: {got:?}"
                );
                assert!(used > grant);
            }
            assert!(!read(&body, &asks, all, &stop).0.unwrap());
            stop.set();
            let (got, used) = read(&body, &asks, u64::MAX, &stop);
            assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
            assert_eq!(used, 0);
        }
    }

    /// An ask unlike the others, or a swept turn, that comes last in a long list is found by a walk
    /// that is paid for and ends at a short grant and at a stop.
    #[test]
    fn what_rules_the_turns_out_is_looked_for_on_the_allowance() {
        for swept in [false, true] {
            let last = |n: u32| {
                let (body, mut asks) = uprights(n, false);
                let mut opts = BlendOptions::default();
                for a in &mut asks {
                    a.size = Size::Chamfer(Chamfer::Equal(Length::from_mm(0.01)));
                    a.section = Section::Chord;
                }
                if swept {
                    let rule = |a: &BlendAsk| EdgeTurn::new(a.edges[0], TurnChoice::Auto, 0);
                    opts.edge_turns = asks.iter().map(rule).collect();
                    opts.edge_turns.last_mut().unwrap().turn = TurnChoice::Swept;
                } else {
                    asks.last_mut().unwrap().section = Section::Circle;
                }
                (body, asks, opts)
            };
            let stop = Stop::new();
            let (body, asks, opts) = last(40);
            let (got, all) = read_as(&body, &asks, &opts, u64::MAX, &stop);
            assert!(!got.unwrap());
            assert!((40..=80).contains(&all), "{all}");
            for grant in 0..all {
                let (got, used) = read_as(&body, &asks, &opts, grant, &stop);
                assert!(matches!(got, Err(InsertError::Exhausted(_))), "{grant}");
                assert_eq!(used, grant + 1);
            }
            stop.set();
            let (got, used) = read_as(&body, &asks, &opts, u64::MAX, &stop);
            assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
            assert_eq!(used, 0);
        }
    }
}
