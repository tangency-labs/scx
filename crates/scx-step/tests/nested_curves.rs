// Written for solidcorex. Apache-2.0.
//! Curves of a file each made from one of the edge before (issue #3831, row 2): read edge by edge,
//! every one of them once came out nested as deep as all before it together.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::TAU;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_step::{Note, ReadOptions, SolidOrSheet, import};

#[path = "sc_b18/mod.rs"]
mod sc_b18;
use sc_b18::Entities;

/// The prism's sides, radius and height.
const N: usize = 1000;
const R: f64 = 10.0;
const H: f64 = 5.0;

/// A straight prism on a regular polygon. Each edge is a surface curve on its own line, lying
/// besides on a surface swept from a chain of `links` more such curves, the last of which lies on
/// the chain of the edge before, in the order the faces list the edges.
fn prism(links: usize) -> String {
    let mut w = Entities::default();
    let along = w.add("DIRECTION('',(0.,1.,0.))");
    let along = w.add(format!("VECTOR('',#{along},1.)"));
    let mut before = None;
    let mut edge = |w: &mut Entities, (v1, p): (usize, [f64; 3]), (v2, q): (usize, [f64; 3])| {
        let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let u = d.map(|c| c / len);
        let dir = w.add(format!("DIRECTION('',({:?},{:?},{:?}))", u[0], u[1], u[2]));
        let vector = w.add(format!("VECTOR('',#{dir},{len:?})"));
        let from = sc_b18::step_point(w, p);
        let line = w.add(format!("LINE('',#{from},#{vector})"));
        let mut on = before.unwrap_or(line);
        for _ in 0..links {
            let swept = w.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{on},#{along})"));
            on = w.add(format!("SURFACE_CURVE('',#{line},(#{swept}),.CURVE_3D.)"));
        }
        before = Some(on);
        w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{on},.T.)"))
    };
    let corners: Vec<[[f64; 3]; 2]> = (0..N)
        .map(|k| {
            let a = TAU * k as f64 / N as f64;
            let (x, y) = (R * fmath::cos(a), R * fmath::sin(a));
            [[x, y, 0.0], [x, y, H]]
        })
        .collect();
    let vertices: Vec<[(usize, [f64; 3]); 2]> = corners
        .iter()
        .map(|c| c.map(|p| (w.vertex(p), p)))
        .collect();
    let mut rings = [Vec::new(), Vec::new()];
    let mut ups = vec![0; N];
    for k in 0..N {
        let next = (k + 1) % N;
        rings[0].push(edge(&mut w, vertices[k][0], vertices[next][0]));
        if next > 0 {
            ups[next] = edge(&mut w, vertices[next][0], vertices[next][1]);
        }
        rings[1].push(edge(&mut w, vertices[k][1], vertices[next][1]));
        if k == 0 {
            ups[0] = edge(&mut w, vertices[0][0], vertices[0][1]);
        }
    }
    let mut faces = Vec::new();
    for k in 0..N {
        let a = TAU * (k as f64 + 0.5) / N as f64;
        let (c, s) = (fmath::cos(a), fmath::sin(a));
        let at = w.axis(corners[k][0], [c, s, 0.0], [0.0, 0.0, 1.0]);
        let plane = w.add(format!("PLANE('',#{at})"));
        let uses = [
            (rings[0][k], true),
            (ups[(k + 1) % N], true),
            (rings[1][k], false),
            (ups[k], false),
        ];
        faces.push(w.face(&uses, plane));
    }
    let top: Vec<_> = rings[1].iter().map(|&e| (e, true)).collect();
    let bottom: Vec<_> = rings[0].iter().rev().map(|&e| (e, false)).collect();
    for (uses, z, up) in [(top, H, 1.0), (bottom, 0.0, -1.0)] {
        let at = w.axis([0.0, 0.0, z], [0.0, 0.0, up], [1.0, 0.0, 0.0]);
        let plane = w.add(format!("PLANE('',#{at})"));
        faces.push(w.face(&uses, plane));
    }
    w.solid(&faces)
}

/// The prism comes in whole on a thread with little stack, its chain of 30,000 levels cut at the
/// limit and told.
#[test]
fn a_chain_through_all_edges_of_a_body_costs_no_stack() {
    let read = || {
        let text = prism(5);
        let exchange = scx_p21::parse(&text).unwrap().exchange;
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let read = import(&exchange, &ReadOptions::default(), &mut cx).unwrap();
        assert!(read.unbuilt.is_empty(), "{:?}", read.unbuilt);
        let [built] = &read.built[..] else {
            panic!("{} bodies", read.built.len());
        };
        assert_eq!(built.kind, SolidOrSheet::Solid);
        assert_eq!(built.body.faces().len(), N + 2);
        let told = |n: &Note| matches!(n, Note::AssociatedUnread { .. });
        assert!(built.notes.iter().any(told));
        let accuracy = RelAccuracy::new(1e-9).unwrap();
        let mut budget = cx.budget();
        let v = volume(&built.body, accuracy, cx.scratch, &mut budget, cx.stop).unwrap();
        // N triangles from the axis.
        let whole = 0.5 * N as f64 * R * R * fmath::sin(TAU / N as f64) * H;
        assert!(
            (v.value / whole - 1.0).abs() < 1e-9,
            "{} of {whole}",
            v.value
        );
    };
    let small = std::thread::Builder::new().stack_size(1 << 20);
    small.spawn(read).unwrap().join().unwrap();
}
