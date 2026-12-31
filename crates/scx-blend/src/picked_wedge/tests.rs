// Written for solidcorex. Apache-2.0.
//! What the readings of a request cost (row `PF12569`), also where they find nothing to do.

use scx_brep::op::PlainCx;
use scx_brep::{Document, Draft, EdgeGeom, RegionId, ShellRecord, VertexRecord};
use scx_curve::Line;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_testkit::bodies::made;

use super::*;

/// A block of 10.
fn block() -> Brep {
    let side = Length::from_mm(10.0);
    let made = made::block(&Frame::WORLD, [side; 3], &Document::default());
    made.unwrap().body
}

fn chamfer(edges: Vec<EdgeId>) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    }
}

/// Chamfers of a block's edges have no passes. That is said on what the reading costs and on no less, and
/// not once the stop is set.
#[test]
fn chamfers_with_no_passes_pay_for_the_reading() {
    let body = block();
    let all: Vec<EdgeId> = body.edges().map(Edge::id).collect();
    let doc = Document::default();
    let mut costs = Vec::new();
    for asks in [
        vec![chamfer(all.clone())],
        vec![chamfer(all.repeat(1000))],
        all.iter().map(|&e| chamfer(vec![e])).collect(),
    ] {
        let on = |grant| {
            let mut plain = PlainCx::with_budget(grant);
            let got = passes(&body, &asks, &mut plain.cx(&doc));
            (got, plain.charged())
        };
        let (got, cost) = on(u64::MAX);
        assert!(got.unwrap().is_none());
        let named = asks.iter().map(|a| a.edges.len()).sum::<usize>() as u64;
        assert!(cost >= named, "{cost} for {named}");
        assert!(on(cost).0.unwrap().is_none());
        for grant in [0, 1, cost / 2, cost - 1] {
            assert!(matches!(on(grant).0, Err(InsertError::Exhausted(_))));
        }
        let stop = Stop::new();
        stop.set();
        let mut plain = PlainCx::new();
        let stopped = passes(&body, &asks, &mut plain.cx_stopping(&doc, &stop));
        assert!(matches!(stopped, Err(InsertError::Stopped)));
        costs.push(cost);
    }
    // a thousand times the names, no more than a thousand times the cost
    assert!(costs[1] < 1000 * costs[0], "{costs:?}");
}

/// `n` lines from one point that leave it the same way, to the rounding [`ALONG`] allows: edges no face uses.
fn bundle(n: u32) -> (Brep, Vec<EdgeId>) {
    let mut draft = Draft::new();
    let from = draft.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    let far = |j: u32| Point3::new(1e8, 0.08 * f64::from(j) / f64::from(n), 0.0);
    for j in 0..n {
        let to = far(j) - Point3::ORIGIN;
        let long = to.length();
        let shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(Point3::ORIGIN, to * (1.0 / long)).unwrap()),
            interval: Extent1d::new(0.0, long).unwrap(),
        };
        let end = draft.add_vertex(VertexRecord::new(far(j))).unwrap();
        let edge = draft.add_edge(EdgeGeom::new(shape, [from, end])).unwrap();
        shell.wires.push(edge);
    }
    let all = shell.wires.clone();
    draft.add_shell(shell).unwrap();
    let made = draft.finish(&Document::default());
    (made.map_err(|u| u.cause).unwrap().0, all)
}

/// `n` edges that leave one vertex the same way are `n` passes, and cost no more than so many edges: by one
/// ask of them all or by an ask each. It pays as it goes: a grant that runs out is passed by one block at
/// the most.
#[test]
fn many_edges_from_one_vertex_are_paid_for_by_the_edge() {
    let doc = Document::default();
    let mut costs = Vec::new();
    for n in [256, 512, 1024] {
        let (body, all) = bundle(n);
        let one = vec![chamfer(all.clone())];
        let each: Vec<_> = all.iter().map(|&e| chamfer(vec![e])).collect();
        let mut cost = [0; 2];
        for (asks, cost) in [one, each].iter().zip(&mut cost) {
            let on = |grant| {
                let mut plain = PlainCx::with_budget(grant);
                let got = passes(&body, asks, &mut plain.cx(&doc));
                (got, plain.charged())
            };
            let (got, charged) = on(u64::MAX);
            let want: Vec<_> = all.iter().map(|&e| vec![chamfer(vec![e])]).collect();
            assert_eq!(got.unwrap().unwrap(), want);
            assert!(on(charged).0.unwrap().is_some());
            for k in 0..32 {
                let grant = charged * k / 32;
                let (got, spent) = on(grant);
                assert!(matches!(got, Err(InsertError::Exhausted(_))), "{grant}");
                assert!(spent <= grant + BLOCK as u64, "{spent} on {grant}");
            }
            *cost = charged;
        }
        costs.push(cost);
    }
    for w in costs.windows(2) {
        for (half, whole) in w[0].iter().zip(&w[1]) {
            assert!(*whole <= 2 * half, "{costs:?}");
        }
    }
}

/// The passes by their definition: each group's edges take the lowest numbers free in it, in the order of
/// the edges, and a pass is every asked edge of its number.
fn by_definition(
    asks: &[BlendAsk],
    apart: &[Vec<EdgeId>],
    joined: &[Vec<EdgeId>],
) -> Option<Passes> {
    let mut links = Sets::default();
    for w in joined.iter().flat_map(|on| on.windows(2)) {
        links.join(w[0], w[1]);
    }
    let mut pass: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for on in apart {
        let roots: BTreeSet<EdgeId> = on.iter().map(|&e| links.root(e)).collect();
        let has: Vec<usize> = roots.iter().filter_map(|l| pass.get(l).copied()).collect();
        let mut taken: BTreeSet<usize> = has.iter().copied().collect();
        if roots.len() < on.len() || taken.len() < has.len() {
            return None;
        }
        for l in roots {
            if let Entry::Vacant(slot) = pass.entry(l) {
                let free = (0..=taken.len()).find(|k| !taken.contains(k)).unwrap();
                taken.insert(free);
                slot.insert(free);
            }
        }
    }
    let of = |e: &EdgeId| pass.get(&links.root(*e)).copied().unwrap_or(0);
    let last = pass.values().max().copied().unwrap();
    let turn = |k| {
        let on = |a: &BlendAsk| a.edges.iter().filter(|e| of(e) == k).copied().collect();
        let asks = asks.iter().map(|a| chamfer(on(a)));
        asks.filter(|a| !a.edges.is_empty()).collect()
    };
    Some((0..=last).map(turn).collect())
}

/// Groups that share edges, edges joined and asks that repeat them, at random: the passes are those of the
/// definition, and there are none where it has none.
#[test]
fn the_passes_are_those_of_the_definition() {
    let mut seed = 7_u64;
    let mut roll = |n: u64| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 33) % n
    };
    let (mut some, mut none, mut most) = (0, 0, 0);
    for _ in 0..4000 {
        let mut some_edges = |most: u64| -> Vec<EdgeId> {
            let n = 2 + roll(most - 1);
            let on: BTreeSet<_> = (0..n).map(|_| u32::try_from(roll(12)).unwrap()).collect();
            on.into_iter().map(EdgeId::from_raw).collect()
        };
        let apart: Vec<_> = (0..3).map(|_| some_edges(5)).collect();
        let joined: Vec<_> = (0..2).map(|_| some_edges(2)).collect();
        let mut asks: Vec<_> = (0..3).map(|_| chamfer(some_edges(6))).collect();
        asks.push(chamfer((0..12).chain(0..3).map(EdgeId::from_raw).collect()));
        let want = by_definition(&asks, &apart, &joined);
        let got = in_passes(
            &asks,
            &apart,
            &joined,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(got.unwrap(), want, "{apart:?} {joined:?}");
        match want {
            Some(turns) => {
                some += 1;
                most = most.max(turns.len());
            }
            None => none += 1,
        }
    }
    assert!(some > 200 && none > 200 && most > 4, "{some} {none} {most}");
}
