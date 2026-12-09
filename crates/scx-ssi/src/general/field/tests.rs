// Written for solidcorex. Apache-2.0.
//! Placing a chain's vertices with stretches proved past a side skipped (PF2311): the
//! runs are those of placing every vertex, bit for bit, and a stretch proved past a side
//! places past it at every point.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::{Cylinder, Plane, Surface};

use super::{Chain, Open, Out, placed_skipping, runs, runs_from};

/// A cylinder of radius 10 about z as a NURBS net, over most of a turn (`u` is its arc
/// length) and heights -2 to 2; the plane z = 0, its `u` and `v` along x and y, which meets
/// it in the circle at height 0; the plane's extent `[5, 11] x [-3, 3]`, which holds the
/// circle's arc about `u = 0`.
fn sides() -> (Surface, Extent2d, Surface, Extent2d) {
    let c = Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
    let ne = Extent2d::from_bounds(0.0, -2.0, 61.0, 2.0).unwrap();
    let ns = Surface::Nurbs(Arc::new(Surface::Cylinder(c).to_nurbs(&ne).unwrap()));
    let fs = Surface::Plane(Plane::new(Frame::WORLD));
    let fe = Extent2d::from_bounds(5.0, -3.0, 11.0, 3.0).unwrap();
    (ns, ne, fs, fe)
}

fn out<'a>(ns: &'a Surface, ne: &'a Extent2d, fs: &'a Surface, fe: &'a Extent2d) -> Out<'a> {
    Out {
        ns,
        fs,
        ne,
        fe,
        nside: 0,
        bar: 1e-6,
        floor: 1e-9,
    }
}

/// `n` vertices along the net's `u` at height `v`, from `u0` to `u1`.
fn chain(n: usize, v: f64, u0: f64, u1: f64, ends: Option<[Open; 2]>) -> Chain {
    #[allow(clippy::cast_precision_loss)]
    let at = |k: usize| u0 + (u1 - u0) * k as f64 / (n - 1) as f64;
    Chain {
        verts: (0..n).map(|k| (Point2::new(at(k), v), 1e-9)).collect(),
        ends,
        sag: 1e-6,
        net: f64::INFINITY,
        d2: 0.0,
    }
}

/// The runs, nodes and crossings of `chain`, every vertex placed or with skipping, as text.
fn both(out: &Out<'_>, chain: &Chain) -> (String, String, usize) {
    let stop = Stop::new();
    let mut budget = Budget::new(u64::MAX / 4);
    let every = chain
        .verts
        .iter()
        .map(|&(uv, err)| out.place(uv, err, &mut budget, &stop).unwrap())
        .collect();
    let (mut n0, mut c0) = (Vec::new(), BTreeMap::new());
    let a = runs_from(
        out,
        chain,
        None,
        every,
        &mut n0,
        &mut c0,
        &mut budget,
        &stop,
    );
    let (mut n1, mut c1) = (Vec::new(), BTreeMap::new());
    let b = runs(out, chain, None, &mut n1, &mut c1, &mut budget, &stop);
    let kept = placed_skipping(out, chain, &mut budget, &stop)
        .unwrap()
        .len();
    (
        format!("{a:?} {n0:?} {c0:?}"),
        format!("{b:?} {n1:?} {c1:?}"),
        kept,
    )
}

#[test]
fn skipping_stretches_past_a_side_leaves_the_runs_of_placing_every_vertex() {
    let (ns, ne, fs, fe) = sides();
    let out = out(&ns, &ne, &fs, &fe);
    let loose = Some([Open::Loose; 2]);
    // Along the circle: from inside out; outside all the way, past each side in turn; from
    // outside back in; and a loop read from its first outside vertex.
    let cases = [
        chain(4000, 0.0, 0.0, 54.0, Some([Open::Rim, Open::Loose])),
        chain(4000, 0.0, 10.0, 50.0, loose),
        chain(3000, 0.0, 20.0, 61.0, Some([Open::Loose, Open::Rim])),
        chain(3000, 0.0, 1.0, 54.0, None),
    ];
    for c in &cases {
        let (every, skipping, kept) = both(&out, c);
        assert_eq!(every, skipping, "the runs differ");
        assert!(
            kept * 4 < c.verts.len(),
            "only {} of {kept} skipped",
            c.verts.len() - kept
        );
    }
    // Runs at all, where the chains pass through the extent.
    for c in [&cases[0], &cases[2], &cases[3]] {
        let (every, _, _) = both(&out, c);
        assert!(
            every.starts_with("Ok("),
            "{}",
            &every[..every.len().min(300)]
        );
        assert!(
            every.matches("inside: true").count() > 10,
            "no inside vertices"
        );
    }
}

#[test]
fn a_stretch_proved_past_a_side_places_past_it_at_every_point() {
    let (ns, ne, fs, fe) = sides();
    let out = out(&ns, &ne, &fs, &fe);
    let stop = Stop::new();
    let mut budget = Budget::new(u64::MAX / 4);
    let mut proved = 0;
    for k in 0..40 {
        let u0 = 0.25 + 1.35 * f64::from(k);
        for (v0, v1) in [(-1.9, -1.2), (1.2, 1.9), (-0.5, 0.5), (-2.0, 2.0)] {
            let uv = Extent2d::from_bounds(u0, v0, u0 + 1.0, v1).unwrap();
            let Some(side) = out.apart_over(uv) else {
                continue;
            };
            proved += 1;
            for i in 0..=8 {
                for j in 0..=8 {
                    let t = |a: f64, b: f64, s: i32| a + (b - a) * f64::from(s) / 8.0;
                    let p = Point2::new(t(u0, u0 + 1.0, i), t(v0, v1, j));
                    let v = out.place(p, 0.0, &mut budget, &stop).unwrap();
                    assert!(
                        !v.inside && v.past & side != 0,
                        "{p:?} is not past side {side}"
                    );
                }
            }
        }
    }
    assert!(proved > 100, "only {proved} stretches proved");
    // Across the extent nothing is proved: about u = 0 and u = 60 (x near 10, y near -3).
    for u in [0.0, 59.5] {
        let uv = Extent2d::from_bounds(u, -0.5, u + 0.5, 0.5).unwrap();
        assert_eq!(out.apart_over(uv), None);
    }
}
