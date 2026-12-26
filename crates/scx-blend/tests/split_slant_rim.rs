// Written for solidcorex. Apache-2.0.
//! Row `PF7074`: a rod of radius 10 cut by the plane `z = 20 + x / 2`, the slanted rim in two
//! edges that meet at the rod's own seam, rounded 2. In Sample the round's rail is traced at
//! samples; that the seam leaves the round's strip where it does is proved all the same, from
//! the rail's distance to its pcurve measured by proof, so the body owes no rail end.
//!
//! Truth (pin case `cov-fillet-exact-oblique-plane-cylinder-rim-r2`, written out there): the rod
//! below the cut is `2000 pi` (the tilt cancels round the axis), and the round takes
//! `68.775042921067` off it.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edges of the slanted rim: those the cut's flat face shares with the rod.
fn rim(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let on: Vec<_> = e.fins().map(|f| f.face).collect();
            curve.point(interval.mid()).z > 10.0 && matches!(on[..], [a, b] if a != b)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(proofs: Proofs) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let rod = cylinder(&up, mm(10.0), mm(40.0), &mut cx).unwrap().body;
    // the block over the cut: its bottom is the plane
    let along = Vec3::new(2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
    let n = Vec3::new(-1.0, 0.0, 2.0) * (1.0 / 5.0_f64.sqrt());
    let o = Point3::new(0.0, 0.0, 20.0) - along * 40.0 - n.cross(along) * 40.0;
    let over = Frame::new(o, n, along).unwrap();
    let over = block(&over, [mm(80.0); 3], &mut cx).unwrap().body;
    let cut = boolean(&rod, &over, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let [whole] = rim(&cut)[..] else {
        panic!("the rim is one edge: {:?}", rim(&cut));
    };
    let Some(EdgeShape::Curve { interval, .. }) = cut.edge(whole).map(|e| e.shape().clone()) else {
        panic!("the rim is a curve");
    };
    // two thirds round, so neither piece mirrors the other
    let t = interval.min() + 0.65 * (interval.max() - interval.min());
    let halves = scx_local::split_edge(&cut, whole, t, &mut cx)
        .unwrap()
        .done
        .body;
    let edges = rim(&halves);
    assert_eq!(edges.len(), 2);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    }];
    let out = blend_with(&halves, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{proofs:?}: {:?}", found.list);
    assert!(
        found.undecided.is_empty(),
        "{proofs:?}: {:?}",
        found.undecided
    );
    out
}

#[test]
fn a_slanted_rim_in_two_edges_owes_no_rail_end_at_the_rod_s_seam() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let out = rounded(proofs);
        let got = volume(
            &out,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        // the round's net is within the resolution, 1e-5, of its surface, over an area under
        // 200 (a rim of 67 by an arc of 3)
        let truth = 2000.0 * PI - 68.775_042_921_067;
        assert!((got - truth).abs() <= 2e-3, "{proofs:?}: {got}, {truth}");
        let owed: Vec<Owed> = sampled_warnings(&out)
            .iter()
            .filter_map(|w| match w.kind {
                WarningKind::Sampled { owed } => Some(owed),
                _ => None,
            })
            .collect();
        assert!(!owed.contains(&Owed::RailEnd), "{proofs:?}: {owed:?}");
    }
}
