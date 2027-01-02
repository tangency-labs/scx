// Written for solidcorex. Apache-2.0.
//! A blend whose rail runs a hair beside an edge of its face (issue 2080): a shaft of radius
//! 13,000 with its top edge rounded by 3,000, so that the flat on top ends at radius 10,000, bored
//! to `9,000 - w`. A chamfer of 1,000 on the bore's top edge leaves a flat ring `w` wide. That the
//! rail stays on the flat is told by comparing it with the edge beside it, at a cost that grows
//! little as the ring thins.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::TAU;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::cylinder;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const WIDTHS: [f64; 6] = [1.0, 0.1, 0.01, 1e-3, 1e-4, 2e-5];

fn rod(r: f64, from: f64, to: f64) -> Brep {
    let at = Point3::new(0.0, 0.0, from);
    let frame = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let [r, h] = [r, to - from].map(Length::from_mm);
    let doc = Document::default();
    cylinder(&frame, r, h, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The round edge of radius `r` at height `z`.
fn rim(body: &Brep, r: f64, z: f64) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=4).all(|k| {
            let p = curve
                .point(interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0);
            (fmath::hypot(p.x, p.y) - r).abs() < 5e-6 && (p.z - z).abs() < 5e-6
        }),
        EdgeShape::Collapsed => false,
    });
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

/// One blend, and the work it took.
fn blended(
    body: &Brep,
    edge: EdgeId,
    (size, section): (Size, Section),
    proofs: Proofs,
    grant: u64,
    stop: &Stop,
) -> (Result<Brep, InsertError>, u64) {
    let asks = [BlendAsk {
        edges: vec![edge],
        size,
        section,
    }];
    let doc = Document::default();
    let (settings, mut scratch) = (Settings::new().with_proofs(proofs), Scratch::new());
    let mut budget = Budget::new(grant);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    let made = cx.metered(&mut budget, |cx| blend(body, &asks, cx));
    (made.map(|b| b.done.body), budget.used())
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn clean(b: &Brep, what: &str) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.list.is_empty(), "{what}: {report:?}");
}

/// The shaft, its top edge rounded and bored to `bore`, its flat on top a plane or a net.
fn shaft(bore: f64, net: bool) -> Brep {
    let whole = rod(13_000.0, 0.0, 18_000.0);
    let round = (Size::Radius(Length::from_mm(3_000.0)), Section::Circle);
    let top = rim(&whole, 13_000.0, 18_000.0);
    let (made, _) = blended(&whole, top, round, Proofs::Prove, u64::MAX, &Stop::new());
    let (doc, tool) = (Document::default(), rod(bore, -1_000.0, 19_000.0));
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let body = boolean(&made.unwrap(), &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    if net {
        // the one face on both of its rims
        let on = |r: f64| (body.edge(rim(&body, r, 18_000.0)).unwrap().fins()).map(|f| f.face);
        let top: Vec<_> = on(bore).filter(|&f| on(10_000.0).any(|g| g == f)).collect();
        assert_eq!(top.len(), 1);
        scx_bodyq::nurbs_twin_of(&body, &top).unwrap().body
    } else {
        body
    }
}

fn chamfer() -> (Size, Section) {
    (
        Size::Chamfer(Chamfer::Equal(Length::from_mm(1_000.0))),
        Section::Chord,
    )
}

/// The bore's rim chamfered, and its work.
fn chamfered(w: f64, net: bool, proofs: Proofs) -> u64 {
    let what = format!("{w} net {net} {proofs:?}");
    let bore = 9_000.0 - w;
    let body = shaft(bore, net);
    let edge = rim(&body, bore, 18_000.0);
    let (made, used) = blended(&body, edge, chamfer(), proofs, u64::MAX, &Stop::new());
    let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    // the triangle the chamfer takes, turned about the axis (Pappus)
    let taken = TAU * (bore + 1_000.0 / 3.0) * 0.5e6;
    let got = vol(&body) - vol(&made);
    assert!(
        (got - taken).abs() < 1e-7 * taken,
        "{what}: {got} for {taken}"
    );
    clean(&made, &what);
    used
}

#[test]
fn a_chamfer_beside_a_thin_ring_costs_what_it_does_beside_a_wide_one() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let works = WIDTHS.map(|w| chamfered(w, false, proofs));
        // at a width of 1 boxes tell it; from .1 on the two curves are compared
        let [_, wide, .., thin] = works;
        assert!(thin <= 2 * wide, "{proofs:?}: {works:?}");
    }
}

/// The same body where the flat is a net. Its work is not bounded here: a later step, which asks where
/// the rail meets the flat's other edges, still grows as the ring thins.
#[test]
fn a_chamfer_beside_a_thin_ring_on_a_net_is_the_same() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for w in [0.1, 1e-3] {
            chamfered(w, true, proofs);
        }
    }
}

/// Work that runs out and a stop end the blend by name, or it is the same body: never another.
#[test]
fn a_blend_beside_a_thin_ring_heeds_its_budget_and_a_stop() {
    let stop = Stop::new();
    let bore = 9_000.0 - 1e-4;
    let body = shaft(bore, false);
    let edge = rim(&body, bore, 18_000.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let on = |grant, stop: &Stop| blended(&body, edge, chamfer(), proofs, grant, stop);
        let (made, used) = on(u64::MAX, &stop);
        let want = vol(&made.unwrap());
        let mut refused = 0;
        for part in 0..=32 {
            match on(used / 32 * part, &stop).0 {
                Ok(b) => assert!((vol(&b) - want).abs() < 1e-11 * want, "{part} {proofs:?}"),
                Err(e) => {
                    let named = format!("{e:?}");
                    assert!(
                        named.contains("Budget") || named.contains("Exhausted"),
                        "{part} {proofs:?}: {named}"
                    );
                    refused += 1;
                }
            }
        }
        assert!(refused > 0, "{proofs:?}");
        let set = Stop::new();
        set.set();
        let named = format!("{:?}", on(u64::MAX, &set).0.unwrap_err());
        assert!(named.contains("Stopped"), "{proofs:?}: {named}");
    }
}
