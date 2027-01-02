// Written for solidcorex. Apache-2.0.
//! A pipe whose bore is one closed face, a spline or a cylinder, bounded by its two rims alone:
//! the file gives it no seam edge. The part comes in as the pipe, bore open.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, PI};

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_check::{Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_step::{ReadOptions, SolidOrSheet, import};

#[path = "sc_b18/mod.rs"]
mod sc_b18;
use sc_b18::Entities;

const OUTER: f64 = 10.0;
const BORE: f64 = 4.0;
const LONG: f64 = 30.0;

/// A whole circle of radius `r` at height `z`, starting at angle `at`: the edge.
fn rim(w: &mut Entities, r: f64, z: f64, at: f64) -> usize {
    let axis = w.axis([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let circle = w.add(format!("CIRCLE('',#{axis},{r:?})"));
    let v = w.vertex([r * fmath::cos(at), r * fmath::sin(at), z]);
    w.add(format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"))
}

/// A face bounded by one loop of one edge for each of `rims`.
fn ring(w: &mut Entities, rims: [(usize, bool); 2], surface: usize, along: bool) -> usize {
    let bounds = rims.map(|(edge, with)| {
        let o = w.add(format!(
            "ORIENTED_EDGE('',*,*,#{edge},.{}.)",
            if with { "T" } else { "F" }
        ));
        let l = w.add(format!("EDGE_LOOP('',(#{o}))"));
        w.add(format!("FACE_BOUND('',#{l},.T.)"))
    });
    let sense = if along { "T" } else { "F" };
    w.add(format!(
        "ADVANCED_FACE('',(#{},#{}),#{surface},.{sense}.)",
        bounds[0], bounds[1]
    ))
}

/// The bore's wall as an exact rational spline, closed round, its start at angle 0.
fn spline_wall(w: &mut Entities) -> usize {
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..9_u32 {
        let odd = i % 2 == 1;
        let far = if odd { BORE / FRAC_1_SQRT_2 } else { BORE };
        let turn = FRAC_PI_4 * f64::from(i % 8);
        let (s, c) = (fmath::sin(turn), fmath::cos(turn));
        let row = [0.0, LONG].map(|z| {
            let id = w.add(format!(
                "CARTESIAN_POINT('',({:?},{:?},{z:?}))",
                far * c,
                far * s
            ));
            format!("#{id}")
        });
        points.push(format!("({})", row.join(",")));
        let k = if odd { FRAC_1_SQRT_2 } else { 1.0 };
        weights.push(format!("({k:?},{k:?})"));
    }
    w.add(format!(
        "(BOUNDED_SURFACE() B_SPLINE_SURFACE(2,1,({}),.UNSPECIFIED.,.T.,.F.,.F.) \
         B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.) \
         GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) \
         REPRESENTATION_ITEM('') SURFACE())",
        points.join(","),
        weights.join(",")
    ))
}

/// The pipe, the rims of its bore starting at angle `at`.
fn pipe(spline: bool, at: f64) -> String {
    let mut w = Entities::default();
    let [out_low, out_high] = [0.0, LONG].map(|z| rim(&mut w, OUTER, z, 0.0));
    let [in_low, in_high] = [0.0, LONG].map(|z| rim(&mut w, BORE, z, at));
    let plane = |w: &mut Entities, z: f64| {
        let axis = w.axis([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        w.add(format!("PLANE('',#{axis})"))
    };
    let low = plane(&mut w, 0.0);
    let high = plane(&mut w, LONG);
    let axis = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let outside = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{OUTER:?})"));
    let inside = if spline {
        spline_wall(&mut w)
    } else {
        w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{BORE:?})"))
    };
    let faces = [
        ring(&mut w, [(out_low, true), (out_high, false)], outside, true),
        ring(&mut w, [(out_low, false), (in_low, true)], low, false),
        ring(&mut w, [(out_high, true), (in_high, false)], high, true),
        ring(&mut w, [(in_low, false), (in_high, true)], inside, false),
    ];
    w.solid(&faces)
}

#[test]
fn a_bore_without_a_seam_edge_stays_open() {
    let want = PI * (OUTER * OUTER - BORE * BORE) * LONG;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for spline in [false, true] {
            for at in [0.0, 1.1] {
                let what = format!("{proofs:?}, spline {spline}, rims from {at}");
                let exchange = scx_p21::parse(&pipe(spline, at)).unwrap().exchange;
                let settings = Settings::new().with_proofs(proofs);
                let (doc, stop) = (Document::default(), Stop::new());
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let read = import(&exchange, &ReadOptions::default(), &mut cx).unwrap();
                assert!(read.unbuilt.is_empty(), "{what}: {:?}", read.unbuilt);
                let [built] = &read.built[..] else {
                    panic!("{what}: {} bodies", read.built.len());
                };
                assert_eq!(built.kind, SolidOrSheet::Solid, "{what}");
                let accuracy = RelAccuracy::new(1e-9).unwrap();
                let mut budget = cx.budget();
                let v = volume(&built.body, accuracy, cx.scratch, &mut budget, cx.stop).unwrap();
                assert!(
                    (v.value / want - 1.0).abs() < 1e-9,
                    "{what}: {} of {want}",
                    v.value
                );
                let found = check(&built.body, &mut cx, Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{what}: {found:?}");
            }
        }
    }
}
