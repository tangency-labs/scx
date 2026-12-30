// Written for solidcorex. Apache-2.0.
//! #1983: the end of a drilled lug. The rail at half thickness passes
//! through the holes. Starting the trace depends on where they are, but the
//! volume is independent of their y positions while they are disjoint.
//!
//! Independent volumes in mm³, by quadrature in u = |z - 15| from 0 to 5.
//! At height u the remaining length along x is
//! L = 15 - r + sqrt(r² - max(0, u + r - 5)²), also past the full round
//! where the nearer corner takes more. Each bore of radius h subtracts a
//! chord from the width. Integrate 2 L (12 - sum 2 sqrt(max(0, h² - u²))),
//! splitting at the ends of the chords and at the start of the arc.

#![allow(clippy::unwrap_used, clippy::panic)]

use crate::sc::{self, Where};
use scx_blend::{BlendAsk, Size, blend};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn drilled(ys: &[f64], h: f64, volumes: [f64; 3], proofs: Proofs) {
    let mut lug = sc::block([-5.0, -6.0, 10.0], [15.0, 12.0, 10.0]);
    for &y in ys {
        let drill = sc::cylinder([-6.0, y, 15.0], [1.0, 0.0, 0.0], h, 17.0);
        lug = sc::cut(&lug, &drill);
    }
    let edges = sc::edges_at(&lug, &[[-5.0, 0.0, 20.0], [-5.0, 0.0, 10.0]]);
    let doc = Document::with_resolution(lug.resolution());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    for (r, want) in [4.999_999, 5.0, 5.000_003].into_iter().zip(volumes) {
        let case = format!("r={r}, bore radius {h} at {ys:?}, {proofs:?}");
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(sc::mm(r)),
            section: Section::Circle,
        };
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        if r == 5.0 {
            // Prove the trace starts on material independently of the
            // crease trim's test for the two cut regions touching.
            let plan = scx_blend::plan(
                &lug,
                std::slice::from_ref(&ask),
                lug.resolution().approx(),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            assert_eq!(plan.chains().len(), 2, "{case}");
            for chain in plan.chains() {
                assert!(chain.trace().is_some(), "{case}");
                assert!(
                    chain.leaves().iter().flatten().any(|leave| {
                        lug.edge(leave.edge())
                            .unwrap()
                            .uses()
                            .any(|u| u.lp().index() > 0)
                    }),
                    "{case}"
                );
            }
        }
        let got = blend(&lug, &[ask], &mut cx).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        let b = &got.done.body;
        sc::sound(&case, b);
        assert_eq!(b.regions().filter(|v| v.is_solid()).count(), 1, "{case}");
        if r == 5.0 && ys.len() == 1 {
            assert_eq!(b.faces().count(), 7, "{case}");
        }
        // Even when the strip is too narrow for two rails the two rounds
        // must still touch their own end planes. Only at r = 5 is one
        // cylinder tangent to both.
        for z in [10.0 + r, 20.0 - r] {
            assert!(
                b.faces().any(|f| matches!(f.surface(), Surface::Cylinder(c)
                    if (c.radius().mm() - r).abs() < 1e-9
                        && (c.frame().origin().z - z).abs() < 1e-9)),
                "{case}: missing round at z = {z}"
            );
        }
        for &y in ys {
            assert_eq!(sc::classify(b, [0.0, y, 15.0]), Where::Outside, "{case}");
        }
        // A web beside the bores remains between the two removed corners.
        for (z, side) in [
            (11.0, Where::Outside),
            (15.0, Where::Inside),
            (19.0, Where::Outside),
        ] {
            assert_eq!(sc::classify(b, [-4.0, -5.0, z]), side, "{case}");
        }
        let v = sc::vol(b);
        assert!((v - want).abs() < 1e-6, "{case}: {v} vs {want}");
    }
}

#[test]
fn the_middle_can_be_in_or_beside_a_hole() {
    let big = [1_379.886_905_712, 1_379.886_857_928, 1_379.886_714_578];
    for y in [0.0, 2.49, 2.51] {
        drilled(&[y], 2.5, big, Proofs::Prove);
    }
    let small = [1_624.193_996_998, 1_624.193_945_747, 1_624.193_791_992];
    drilled(&[0.0], 1.0, small, Proofs::Prove);
}

#[test]
fn the_middle_and_quarters_can_all_be_in_holes() {
    let pair = [1_577.149_044_453, 1_577.148_993_455, 1_577.148_840_459];
    drilled(&[0.0, 3.0], 1.0, pair, Proofs::Prove);
    let three = [1_530.104_091_908, 1_530.104_041_163, 1_530.103_888_925];
    drilled(&[-3.0, 0.0, 3.0], 1.0, three, Proofs::Sample);
}

/// The first lug again, leaning and far from the origin, where the walls' directions and the
/// width carry a rounding, and at sizes that overlap by less than the trace's tolerance.
#[test]
fn a_lug_that_leans_keeps_its_full_round() {
    let places = [
        ([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([12.3, -45.6, 33.1], [0.3, -0.5, 0.8], [1.0, 0.2, 0.1]),
        ([212.3, -145.6, 133.1], [-0.7, 0.1, 0.2], [0.1, 1.0, 0.3]),
    ];
    for (at, z, x) in places {
        let place = sc::frame(at, z, x);
        let [x, y, z] = [place.x(), place.y(), place.z()].map(Vec3::from);
        let on = |[a, b, c]: [f64; 3]| place.origin() + x * a + y * b + z * c;
        let made = |f: &Frame, h: Option<f64>| {
            sc::with_cx(|cx| match h {
                Some(h) => {
                    scx_make::cylinder(f, sc::mm(h), sc::mm(17.0), cx)
                        .unwrap()
                        .body
                }
                None => {
                    scx_make::block(f, [15.0, 12.0, 10.0].map(sc::mm), cx)
                        .unwrap()
                        .body
                }
            })
        };
        let block = made(&Frame::new(on([-5.0, -6.0, 10.0]), z, x).unwrap(), None);
        let bore = Frame::new(on([-6.0, 0.0, 15.0]), x, y).unwrap();
        let lug = sc::cut(&block, &made(&bore, Some(2.5)));
        let edges = [20.0, 10.0].map(|c| sc::edge_at(&lug, on([-5.0, -5.0, c]).to_array()));
        for order in [edges, [edges[1], edges[0]]] {
            for (r, want) in [
                (4.999_999, 1_379.886_905_712),
                (5.0, 1_379.886_857_928),
                (5.000_001, 1_379.886_810_145),
                (5.000_003, 1_379.886_714_578),
            ] {
                let case = format!("r={r} at {at:?}, {order:?}");
                let got = sc::round(&lug, &order, r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sc::sound(&case, &got);
                let v = sc::vol(&got);
                assert!((v - want).abs() < 1e-4, "{case}: {v} for {want}");
            }
        }
    }
}

/// Rounds that overlap by more than the resolution are no full round, near or far out: the lug
/// is the one the closed form gives, with the corner between them. All six build.
#[test]
fn rounds_that_overlap_are_no_full_round_far_out() {
    for x in [0.0, 1e3, 65_536.0] {
        let block = sc::block([x - 5.0, -6.0, 10.0], [15.0, 12.0, 10.0]);
        let lug = sc::cut(
            &block,
            &sc::cylinder([x - 6.0, 0.0, 15.0], [1.0, 0.0, 0.0], 2.5, 17.0),
        );
        let edges = [20.0, 10.0].map(|z| sc::edge_at(&lug, [x - 5.0, -5.0, z]));
        for (r, want) in [(5.000_02, 1_379.885_902_328), (5.1, 1_375.071_052_155)] {
            let case = format!("r={r} at {x}");
            let got = sc::round(&lug, &edges, r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sc::sound(&case, &got);
            let v = sc::vol(&got);
            assert!((v - want).abs() < 1e-4, "{case}: {v} for {want}");
        }
    }
}

/// Two bars with a round along the top, end to end, the second a hair higher: one round and one
/// top, however small the hair. Nothing but the ends' circles parts them.
#[test]
fn bars_end_to_end_keep_one_round() {
    let bar = |x: f64, up: f64| {
        let b = sc::block([x, 0.0, up], [10.0; 3]);
        let edge = sc::edge_at(&b, [x + 5.0, 0.0, 10.0 + up]);
        sc::round(&b, &[edge], 2.0).unwrap()
    };
    for up in [0.0, 1e-12, 1e-9, 1e-6] {
        let both = sc::union(&bar(0.0, 0.0), &bar(10.0, up));
        sc::sound("bars", &both);
        assert_eq!(both.faces().count(), 7, "{up}");
    }
}
