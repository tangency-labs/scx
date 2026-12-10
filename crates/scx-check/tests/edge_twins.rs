// Written for solidcorex. Apache-2.0.
//! Row `PF1801`: two edges with the same two vertices lying within coincidence of each other
//! ([`Finding::EdgesWithinCoincidence`]) and a closed surface with an odd Euler count
//! ([`Finding::OddEuler`], in `check` only). The truths are the
//! bodies' own records: a body of two blocks touching along an edge, the touch held by one
//! four-fin edge or by two copies of it, and the generated primitives.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Breach, Contacts, ContractError, Finding, Findings, Scope, contract};
use scx_num::budget::Stop;
use scx_testkit::bodies::{Kind, generate};

fn kind(k: Kind, seed: u64, size: usize) -> Brep {
    generate(k, seed, size)
        .unwrap()
        .draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn check(b: &Brep) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::default();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap()
}

fn proved(b: &Brep, contacts: Contacts) -> Result<(), ContractError> {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::default();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    contract(b, &mut cx, contacts).map(|_| ())
}

fn twins(f: &Findings) -> Vec<(EdgeId, EdgeId)> {
    f.list
        .iter()
        .filter_map(|x| match x {
            Finding::EdgesWithinCoincidence { a, b, .. } => Some((*a, *b)),
            _ => None,
        })
        .collect()
}

fn chains(f: &Findings) -> Vec<(EdgeId, [EdgeId; 2])> {
    f.list
        .iter()
        .filter_map(|x| match x {
            Finding::EdgeAlongChain { edge, chain, .. } => Some((*edge, *chain)),
            _ => None,
        })
        .collect()
}

fn odd(f: &Findings) -> usize {
    f.list
        .iter()
        .filter(|x| matches!(x, Finding::OddEuler { .. }))
        .count()
}

/// `b` with its first four-fin edge split in two: the two fins round one block's solid
/// sector keep the edge, the other two take a copy of it. Each block then has its own copy,
/// both with the same two vertices and the same curve, and the new one's id.
fn split_touch(b: &Brep) -> (Brep, EdgeId, EdgeId) {
    let e = b.edges().find(|e| e.fins().len() == 4).unwrap().id();
    for first in [0, 1] {
        let mut d = b.edit();
        let fins = d.adjacency_mut(e).unwrap().fins.clone();
        let keep: Vec<_> = (0..2).map(|k| fins[(first + k) % 4]).collect();
        let take: Vec<_> = (2..4).map(|k| fins[(first + k) % 4]).collect();
        let geom = d.edge_mut(e).unwrap().clone();
        let copy = d.add_edge(geom).unwrap();
        d.adjacency_mut(e).unwrap().fins = keep;
        d.adjacency_mut(copy).unwrap().fins = take.clone();
        for fin in &take {
            let face = d.face_mut(fin.face).unwrap();
            for u in face.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                if u.edge == e && u.sense == fin.sense {
                    u.edge = copy;
                }
            }
        }
        if let Ok((split, _)) = d.finish(&Document::default()) {
            return (split, e, copy);
        }
    }
    panic!("no pairing of the four fins finishes");
}

/// Two blocks touching along an edge: held by one four-fin edge the body is clean of both
/// findings; held by two copies of the edge, one per block, the copies are found, the lower
/// id first, and the Euler count stays even (each block's surface is its own, the shared
/// vertices counted once per block by their links).
#[test]
fn two_copies_of_a_touching_edge_are_found() {
    for seed in 0..4 {
        let b = kind(Kind::Touching, seed, 1);
        let f = check(&b);
        assert!(twins(&f).is_empty(), "seed {seed}: {:?}", f.list);
        assert_eq!(odd(&f), 0, "seed {seed}");
        let (split, e, copy) = split_touch(&b);
        let f = check(&split);
        assert_eq!(twins(&f), vec![(e.min(copy), e.max(copy))], "seed {seed}");
        assert_eq!(odd(&f), 0, "seed {seed}: {:?}", f.list);
        // The contract reads records only for this: the split body has no radial edge, its
        // blocks meet at two vertices, which `Contacts::Radial` admits (BO7).
        assert_eq!(proved(&split, Contacts::Radial), Ok(()), "seed {seed}");
    }
}

/// Row `PF2767`: [`two_copies_of_a_touching_edge_are_found`]'s split body with its copy cut
/// in two at its middle (as a seam's end splits a rim, PF2763's open lens). The copies no
/// longer share both vertices, so no pair is found; the edge along the copy's two pieces,
/// from its start, is.
#[test]
fn a_copy_of_a_touching_edge_cut_in_two_is_found_as_a_chain() {
    for seed in 0..4 {
        let (split, e, copy) = split_touch(&kind(Kind::Touching, seed, 1));
        let mut d = split.edit();
        let mid = match &d.edge_mut(copy).unwrap().shape {
            scx_brep::EdgeShape::Curve { interval, .. } => interval.mid(),
            scx_brep::EdgeShape::Collapsed => unreachable!(),
        };
        let (_, rest) = d.split_edge(copy, mid).unwrap();
        let (cut, _) = d.finish(&Document::default()).unwrap();
        let f = check(&cut);
        assert!(twins(&f).is_empty(), "seed {seed}: {:?}", f.list);
        assert_eq!(
            chains(&f),
            vec![(e, [copy, rest])],
            "seed {seed}: {:?}",
            f.list
        );
        assert!(f.undecided.is_empty(), "seed {seed}: {:?}", f.undecided);
        // And the uncut copy stays a pair, never a chain too.
        assert!(chains(&check(&split)).is_empty(), "seed {seed}");
    }
}

/// Every generated primitive and solid, with seams, poles, apexes, holes and cavities, has
/// even Euler counts, no two edges within coincidence and no edge along a chain.
#[test]
fn primitives_have_even_euler_counts_and_no_twin_edges() {
    for k in [
        Kind::Block,
        Kind::Prism,
        Kind::Cylinder,
        Kind::Cone,
        Kind::Sphere,
        Kind::Torus,
        Kind::Holed,
        Kind::Cavity,
        Kind::Checker,
        Kind::QuadSheet,
        Kind::TriSheet,
    ] {
        for seed in 0..3 {
            for size in 1..=3 {
                let b = kind(k, seed, size);
                let f = check(&b);
                assert!(twins(&f).is_empty(), "{k:?} {seed} {size}: {:?}", f.list);
                assert!(chains(&f).is_empty(), "{k:?} {seed} {size}: {:?}", f.list);
                assert_eq!(odd(&f), 0, "{k:?} {seed} {size}: {:?}", f.list);
            }
        }
    }
}

/// `PF1770`'s union as main built it before the fix (the lowered pair at 0.004, the small
/// block first, 12 faces, 30 edges and 19 vertices), as its record. Its two copies of the
/// edge from the merged corner (0.0098 off the small block's line, the copies' reach 0.0098)
/// are found: within the two reaches of each other, where under the wider reach alone the
/// end gap is the allowance and stays undecided. The corner they share is pinched (its link
/// in two pieces), which `check` names. Resolved at its four-fin edge and counted by links,
/// the surface's Euler count is even, and the contract under `Contacts::Radial` (which admits
/// a pinch, BO7) still proves it: the records alone are a surface touching itself, the twin
/// edges are what is wrong, and only the geometry tells them.
#[test]
fn the_pf1770_union_s_two_copies_of_an_edge_are_found() {
    let doc = Document::default();
    let b = scx_record::decode(
        include_bytes!("data/pf1770_small_first_0_004.scxr"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    assert_eq!(
        [b.faces().len(), b.edges().len(), b.vertices().len()],
        [12, 30, 19]
    );
    let f = check(&b);
    let found = twins(&f);
    assert_eq!(found.len(), 1, "{:?}", f.list);
    let (a, c) = found[0];
    let (ea, ec) = (b.edge(a).unwrap(), b.edge(c).unwrap());
    let ends = |e: scx_brep::Edge<'_>| {
        let [p, q] = e.ends();
        [p.min(q), p.max(q)]
    };
    assert_eq!(ends(ea), ends(ec));
    assert!(
        f.list
            .iter()
            .any(|x| matches!(x, Finding::VertexNotManifold { pieces: 2, .. }))
    );
    assert_eq!(odd(&f), 0);
    assert_eq!(proved(&b, Contacts::Radial), Ok(()));
    // It also has an edge of four fins (the blocks' coincident corner line), so the default
    // contract refuses it there; under `Radial` that edge is two copies of the surface, and
    // the surface, so resolved, is even.
    assert!(matches!(
        proved(&b, Contacts::Refused),
        Err(ContractError::Broken(Breach::NonManifoldEdge {
            fins: 4,
            ..
        }))
    ));
}

/// The edge along a chain found in `b`, with its structure: the chain runs from the edge's
/// start to its end through one joint that is neither end.
fn one_chain(b: &Brep) -> (Findings, (EdgeId, [EdgeId; 2])) {
    let f = check(b);
    assert!(twins(&f).is_empty(), "{:?}", f.list);
    let found = chains(&f);
    assert_eq!(found.len(), 1, "{:?}", f.list);
    let (e, [x, y]) = found[0];
    let ends = |id: EdgeId| b.edge(id).unwrap().ends();
    let ([p, q], [x0, x1], [y0, y1]) = (ends(e), ends(x), ends(y));
    assert!(x0 == p || x1 == p);
    let joint = if x0 == p { x1 } else { x0 };
    assert!([y0, y1].contains(&joint) && [y0, y1].contains(&q));
    assert!(![p, q].contains(&joint));
    (f, found[0])
}

/// Row `PF2767`: PF2763's union as main built it before that fix (the plate first, a screw
/// seated 1.5e-5 and 1.9e-5 off its hole, its shank's seam turned up the crevice, 12 faces,
/// 27 edges and 19 vertices), as its record. The seam's end splits the shank's rim under the
/// head in two, and the head's rim edge left along it (the lens main kept open) lies within
/// coincidence of the two pieces: found as an edge along that chain, certified (the gap's
/// upper bound within the allowance, nothing undecided at 1.5e-5), where the full check
/// read the body clean before. At 1.9e-5 the gap is 0.99 of the allowance and still proved.
#[test]
fn pf2763_s_open_lens_on_a_seam_s_end_is_found_as_an_edge_along_a_chain() {
    let doc = Document::default();
    for (bytes, settled) in [
        (
            &include_bytes!("data/pf2763_seam_up_crevice_1_5e-5.scxr")[..],
            true,
        ),
        (
            &include_bytes!("data/pf2763_seam_up_crevice_1_9e-5.scxr")[..],
            false,
        ),
    ] {
        let b = scx_record::decode(bytes, &doc, scx_record::Limits::default()).unwrap();
        assert_eq!(
            [b.faces().len(), b.edges().len(), b.vertices().len()],
            [12, 27, 19]
        );
        let (f, _) = one_chain(&b);
        if settled {
            assert!(f.undecided.is_empty(), "{:?}", f.undecided);
        }
    }
}

/// Row `PF2767`, the witnesses from lens-seam-3: the same screw with a radial drill of radius
/// 0.1 at pi/2, 3 below the plate's top, both orders, as main built them before PF2763's fix
/// (14 faces, 32 edges, 22 vertices). Each keeps the head's lens as a face of three uses, its
/// one edge from crevice end to crevice end along the shank's rim split at the seam's end:
/// found as an edge along that chain, certified, nothing undecided.
#[test]
fn pf2763_s_drilled_screw_keeps_its_lens_along_a_chain_in_both_orders() {
    let doc = Document::default();
    for (bytes, want) in [
        (
            &include_bytes!("data/pf2763_seam_up_crevice_drilled_ps.scxr")[..],
            (23, [32, 34]),
        ),
        (
            &include_bytes!("data/pf2763_seam_up_crevice_drilled_sp.scxr")[..],
            (39, [7, 20]),
        ),
    ] {
        let b = scx_record::decode(bytes, &doc, scx_record::Limits::default()).unwrap();
        assert_eq!(
            [b.faces().len(), b.edges().len(), b.vertices().len()],
            [14, 32, 22]
        );
        let (f, (e, chain)) = one_chain(&b);
        assert_eq!(
            (e.raw(), chain.map(|c| c.raw())),
            (want.0, want.1),
            "{:?}",
            f.list
        );
        assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    }
}
