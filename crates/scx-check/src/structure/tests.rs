// Written for solidcorex. Apache-2.0.
//! The Euler count over dense tables against the plain one over maps.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use scx_base::union_find;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, FaceId, FaceSide, Fin, Use, VertexId};
use scx_num::frame::Sense;
use scx_testkit::bodies::{Kind, corner_touch, generate};

use super::{OddSurface, closed_surfaces, collapsed, ends_at};

/// A node of a link on a surface: one end (`0` the start) of one copy of an edge.
type CopyEnd = (EdgeId, usize, u8);

/// The surfaces counted with a map for each table, every edge's fins read for its sectors, and the link of
/// each vertex by itself.
fn reference(body: &Brep) -> Vec<OddSurface> {
    let faces: Vec<FaceId> = body.faces().map(Face::id).collect();
    let index: BTreeMap<FaceId, usize> = faces.iter().enumerate().map(|(i, &f)| (f, i)).collect();
    let n = faces.len();
    let mut root: Vec<usize> = (0..n).collect();
    let mut bad = vec![false; n];
    // Each fin's copy of its edge: the edge's copies in radial order, `None` for an edge not
    // resolved (its faces' surfaces are then not counted).
    let mut copy: BTreeMap<(EdgeId, FaceId, u8), usize> = BTreeMap::new();
    let mut copies: BTreeMap<(EdgeId, usize), Vec<usize>> = BTreeMap::new();
    let mut open: Vec<usize> = Vec::new();
    for e in body.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let fins: Vec<Fin> = e.fins().collect();
        let after = |f: &Fin| {
            let side = match f.sense {
                Sense::Forward => FaceSide::Front,
                Sense::Reversed => FaceSide::Back,
            };
            body.face(f.face)
                .is_some_and(|face| face.shell(side).region().is_solid())
        };
        let solid: Vec<bool> = fins.iter().map(after).collect();
        let k = fins.len();
        let turns = k == 2
            || (k >= 4
                && k.is_multiple_of(2)
                && (0..k).all(|i| solid.get(i) != solid.get((i + 1) % k)));
        if !turns {
            open.extend(fins.iter().filter_map(|f| index.get(&f.face).copied()));
            continue;
        }
        // Round each solid sector (after fin `i`, counter-clockwise), or the one pair.
        let starts: Vec<usize> = if k == 2 {
            vec![0]
        } else {
            (0..k).filter(|&i| solid.get(i) == Some(&true)).collect()
        };
        for (c, &i) in starts.iter().enumerate() {
            for j in [i, (i + 1) % k] {
                if let Some(f) = fins.get(j) {
                    copy.insert((e.id(), f.face, f.sense as u8), c);
                    if let Some(&x) = index.get(&f.face) {
                        copies.entry((e.id(), c)).or_default().push(x);
                    }
                }
            }
        }
    }
    for &i in &open {
        if let Some(b) = bad.get_mut(i) {
            *b = true;
        }
    }
    for at in copies.values() {
        if let [a, b] = at[..] {
            union_find::join(&mut root, a, b);
        }
    }
    let copy_of = |u: Use<'_>| {
        copy.get(&(u.edge().id(), u.face().id(), u.sense() as u8))
            .copied()
            .unwrap_or(0)
    };
    let (mut v, mut e, mut f, mut l) = (
        vec![0usize; n],
        vec![0usize; n],
        vec![0usize; n],
        vec![0usize; n],
    );
    let mut arcs: BTreeMap<VertexId, Vec<(CopyEnd, CopyEnd)>> = BTreeMap::new();
    for (i, face) in body.faces().enumerate() {
        let r = union_find::root(&mut root, i);
        let add = |c: &mut Vec<usize>, k: usize| {
            if let Some(x) = c.get_mut(r) {
                *x += k;
            }
        };
        add(&mut f, 1);
        for lp in face.loops() {
            add(&mut l, 1);
            let kept: Vec<Use<'_>> = lp.uses().filter(|&u| !collapsed(u)).collect();
            if kept.is_empty() {
                add(&mut v, 1);
                continue;
            }
            for (k, &u) in kept.iter().enumerate() {
                let Some(&next) = kept.get((k + 1) % kept.len()) else {
                    continue;
                };
                arcs.entry(u.end().id()).or_default().push((
                    (u.edge().id(), copy_of(u), ends_at(u.sense(), true)),
                    (
                        next.edge().id(),
                        copy_of(next),
                        ends_at(next.sense(), false),
                    ),
                ));
            }
        }
        if bad.get(i).copied().unwrap_or(false)
            && let Some(b) = bad.get_mut(r)
        {
            *b = true;
        }
    }
    let surface_of = |key: (EdgeId, usize), root: &mut Vec<usize>| {
        copies
            .get(&key)
            .and_then(|at| at.first())
            .map(|&i| union_find::root(root, i))
    };
    for &key in copies.keys() {
        if let Some(r) = surface_of(key, &mut root)
            && let Some(x) = e.get_mut(r)
        {
            *x += 1;
        }
    }
    for arcs in arcs.values() {
        let mut nodes: Vec<CopyEnd> = arcs.iter().flat_map(|&(a, b)| [a, b]).collect();
        nodes.sort_unstable();
        nodes.dedup();
        let at = |n| nodes.binary_search(&n).unwrap_or(0);
        let mut link: Vec<usize> = (0..nodes.len()).collect();
        for &(a, b) in arcs {
            union_find::join(&mut link, at(a), at(b));
        }
        for (k, &(edge, c, _)) in nodes.iter().enumerate() {
            if union_find::root(&mut link, k) == k
                && let Some(r) = surface_of((edge, c), &mut root)
                && let Some(x) = v.get_mut(r)
            {
                *x += 1;
            }
        }
    }
    (0..n)
        .filter(|&i| union_find::root(&mut root, i) == i && !bad.get(i).copied().unwrap_or(true))
        .filter_map(|i| {
            let [vi, ei, fi, li] = [&v, &e, &f, &l].map(|c| c.get(i).copied().unwrap_or(0));
            let face = *faces.get(i)?;
            Some(OddSurface {
                face,
                vertices: vi,
                edges: ei,
                faces: fi,
                loops: li,
            })
        })
        .collect()
}

/// Every generated body, blocks touching along edges and at a vertex, and each with a face's id freed or an
/// edge split, so that the ids have holes: the same surfaces with the same counts.
#[test]
fn the_dense_count_is_the_plain_one() {
    let doc = Document::default();
    let mut bodies: Vec<(String, Brep)> = Vec::new();
    for k in Kind::ALL {
        for size in 1..4 {
            let draft = generate(k, 7, size).unwrap().draft;
            bodies.push((
                format!("{} {size}", k.name()),
                draft.finish(&doc).unwrap().0,
            ));
        }
    }
    for one in [false, true] {
        let draft = corner_touch(3, one).unwrap();
        bodies.push((format!("corner {one}"), draft.finish(&doc).unwrap().0));
    }
    let (mut counted, mut open) = (0, 0);
    for (name, body) in &bodies {
        let found = closed_surfaces(body);
        assert_eq!(found, reference(body), "{name}");
        counted += found.len();
        open += usize::from(found.is_empty());
        for e in body.edges().step_by(5) {
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                continue;
            };
            let mut d = body.edit();
            if d.split_edge(e.id(), interval.mid()).is_ok()
                && let Ok((split, _)) = d.finish(&doc)
            {
                assert_eq!(
                    closed_surfaces(&split),
                    reference(&split),
                    "{name} split at {}",
                    e.id()
                );
            }
        }
    }
    assert!(counted > 20 && open > 3, "{counted} {open}");
}
