// Written for solidcorex. Apache-2.0.
//! A block's lid moved where its two top edges' rounds meet a rounded upright edge a little wider than
//! they are (rows `PF10090` and `PF11647`, issue #1240): the top rounds go back on after the upright
//! one, in one blend that builds them in turns, and the second kept to a stub of the lid's arc.
#![allow(clippy::unwrap_used)]
use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Brep, Document, FaceId,
    op::{Cx, NoTrace, Proofs, Scratch, Settings},
};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::{Point3 as P, Vec3 as V},
};
use scx_offset::direct;
use scx_surface::{Surface, blend::Section};

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let set = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace))
}

/// `b` with the edges between the pairs `between` of the block's sides rounded `r` in one blend.
fn rounded(b: &Brep, between: &[[V; 2]], r: f64, cx: &mut Cx<'_>) -> Brep {
    let on = |p: P, n: V| (p.to_vec().dot(n) - 10.).abs() < 1e-9;
    let edges = between.iter().map(|w| {
        let of = |p: P| w.iter().all(|&n| on(p, n));
        let mut edges = b
            .edges()
            .filter(|e| of(e.start().point()) && of(e.end().point()));
        edges.next().unwrap().id()
    });
    let ask = BlendAsk {
        edges: edges.collect(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    scx_blend::blend(b, &[ask], cx).unwrap().done.body
}

fn volume(b: &Brep) -> f64 {
    let accuracy = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

#[test]
fn a_lid_moved_with_a_round_named_keeps_the_corner_beside_a_wider_upright() {
    let (x, y) = (-V::X, -V::Y);
    // the block before the move, by the sections of `scx-blend`'s `arc_stub` tests
    for (up, held) in [(2.5001, 7_923.109_683), (2.503, 7_923.051_573)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let part = with_cx(proofs, |cx| {
                let at = Frame::new(P::new(-10., -10., -10.), V::Z, V::X).unwrap();
                let b = scx_make::block(&at, [20.; 3].map(Length::from_mm), cx)
                    .unwrap()
                    .body;
                let b = rounded(&b, &[[x, V::Z], [y, V::Z]], 2.5, cx);
                rounded(&b, &[[x, y]], up, cx)
            });
            let lid = part.faces().find(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && f.uses().all(|u| (u.start().point().z - 10.).abs() < 1e-9)
            });
            let lid = lid.unwrap().id();
            let rounds: Vec<FaceId> = part
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(rounds.len(), 3);
            // the lid alone, with each round, and with all three
            let mut picks = vec![vec![lid]];
            picks.extend(rounds.iter().map(|&r| vec![lid, r]));
            picks.push(std::iter::once(lid).chain(rounds).collect());
            for pick in picks {
                let what = format!("upright {up}, {proofs:?}, {} picked", pick.len());
                let by = scx_local::Motion::Translate(V::Z * 0.3);
                let moved = with_cx(proofs, |cx| direct::move_faces(&part, &pick, by, cx));
                let got = volume(&moved.unwrap().body);
                let level = 400. - (1. - core::f64::consts::FRAC_PI_4) * up * up;
                let want = held + 0.3 * level;
                assert!((got - want).abs() < 3e-6, "{what}: {got} for {want}");
            }
        }
    }
}
