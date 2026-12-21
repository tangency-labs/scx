// Written for solidcorex. Apache-2.0.
//! Check incidence at the stock/tool join before composing the edit.
//! A cut can join separate fans at a surviving vertex, even if none
//! of the vertex records changed.

use super::{Brep, Cx, FaceId, OffsetError};
use scx_brep::{Changes, EdgeId, EdgeShape, VertexId};
use scx_num::frame::Sense;
use std::collections::{BTreeMap, BTreeSet};

type Node = (EdgeId, bool);
type Link = BTreeMap<Node, Vec<Node>>;
type Tick<'a> = dyn FnMut() -> Result<(), OffsetError> + 'a;

/// Each end of a non-collapsed edge is a distinct node, including
/// the two ends of a closed edge. Follow corners through pole uses.
fn link(body: &Brep, id: VertexId, tick: &mut Tick<'_>) -> Result<Link, OffsetError> {
    let mut links = Link::new();
    if let Some(v) = body.vertex(id) {
        for e in v.edges() {
            tick()?;
            if matches!(e.shape(), EdgeShape::Collapsed) {
                continue;
            }
            for u in e.uses() {
                tick()?;
                if u.end().id() != id {
                    continue;
                }
                let mut next = u.next();
                while matches!(next.edge().shape(), EdgeShape::Collapsed) {
                    tick()?;
                    next = next.next();
                }
                let a = (e.id(), u.fin().sense == Sense::Forward);
                let b = (next.edge().id(), next.fin().sense == Sense::Reversed);
                links.entry(a).or_default().push(b);
                links.entry(b).or_default().push(a);
            }
        }
        for row in links.values_mut() {
            row.sort_unstable();
        }
    }
    Ok(links)
}

fn connected(links: &Link) -> bool {
    let Some(&first) = links.keys().next() else {
        return true;
    };
    let mut seen = BTreeSet::new();
    let mut stack = vec![first];
    while let Some(node) = stack.pop() {
        if seen.insert(node)
            && let Some(next) = links.get(&node)
        {
            stack.extend(next.iter().copied());
        }
    }
    seen.len() == links.len()
}

pub(super) fn accept(
    stock: &Brep,
    cut: &Brep,
    delta: &Changes,
    picked: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let mut budget = cx.budget();
    let mut tick = || {
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        cx.scratch.note_charged(1);
        budget.charge(1).map_err(|_| OffsetError::Exhausted)
    };
    // Read both versions of changed loops. Losing an incident face
    // can split a fan without creating an edge or changing its ends.
    let f = &delta.faces;
    let faces = f
        .created
        .iter()
        .map(|x| x.0)
        .chain(f.replaced.iter().map(|x| x.0))
        .chain(f.removed.iter().copied())
        .chain(
            f.merged
                .iter()
                .flat_map(|m| std::iter::once(m.survivor).chain(m.absorbed.iter().copied())),
        );
    let mut edges = BTreeSet::new();
    for id in faces {
        tick()?;
        for face in [stock.face(id), cut.face(id)].into_iter().flatten() {
            for u in face.uses() {
                tick()?;
                edges.insert(u.edge().id());
            }
        }
    }
    // An edge can retain its id and face uses but change its ends.
    for &(id, _) in &delta.edges.replaced {
        tick()?;
        edges.insert(id);
    }
    let mut tips = BTreeSet::new();
    for id in edges {
        tick()?;
        let old = stock.edge(id);
        let new = cut.edge(id);
        if let Some(e) = new
            && e.fins().len() > 2
            && !old.is_some_and(|p| p.fins().eq(e.fins()))
        {
            return Err(super::super::topology(picked));
        }
        for e in [old, new].into_iter().flatten() {
            tips.extend([e.start().id(), e.end().id()]);
        }
    }
    for id in tips {
        tick()?;
        let new = link(cut, id, &mut tick)?;
        if !connected(&new) && new != link(stock, id, &mut tick)? {
            return Err(super::super::topology(picked));
        }
    }
    Ok(())
}

#[cfg(test)]
#[test]
#[allow(clippy::unwrap_used)]
fn the_incidence_check_charges_affected_entities_and_obeys_stop() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let b = scx_make::block(&frame, [Length::from_mm(10.); 3], &mut pc.cx(&doc))
        .unwrap()
        .body;
    let all = Changes::made(&b);
    let mut run = PlainCx::new();
    accept(&b, &b, &Changes::default(), &[], &mut run.cx(&doc)).unwrap();
    assert_eq!(run.charged(), 0);
    accept(&b, &b, &all, &[], &mut run.cx(&doc)).unwrap();
    let used = run.charged();
    assert!(used > 0);
    let mut limited = PlainCx::with_budget(used - 1);
    assert!(matches!(
        accept(&b, &b, &all, &[], &mut limited.cx(&doc)),
        Err(OffsetError::Exhausted)
    ));
    assert_eq!(limited.charged(), used);
    accept(&b, &b, &all, &[], &mut PlainCx::with_budget(used).cx(&doc)).unwrap();
    let mut stop = PlainCx::new();
    let cx = &mut stop.cx(&doc);
    cx.stop.set();
    assert!(matches!(
        accept(&b, &b, &all, &[], cx),
        Err(OffsetError::Stopped)
    ));
    assert_eq!(stop.charged(), 0);
}
