// Written for solidcorex. Apache-2.0.
//! Rounds whose section is not one circle all along, where a rail or an end leaves the faces of
//! its edge: a rolling-ball law ending at corners with curved sides (row PF9698).
//! Each expected volume is worked out from the part.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{EdgeLaw, Size};
use scx_brep::Brep;
use scx_check::{Class, Scope};
use scx_num::fmath::atan;
use scx_num::units::Length;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::{
    arc, blended, block, cut, edge_at, extrude_xy, line, mm, union, vertex_at, vol, with_cx,
};

fn wrong(b: &Brep, want: f64, tol: f64) -> Option<String> {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("{report:?}, {} against {want}", vol(b)));
    }
    ((vol(b) - want).abs() > tol).then(|| format!("{} against {want}", vol(b)))
}

fn sqrt(x: f64) -> f64 {
    x.sqrt()
}

/// The radii of the laws `2 - 2 t + 2 t^2` and `2 - t`, `t` from 0 to 1 along the edge, as a
/// Bezier's of degree 2.
const LAWS: [[f64; 3]; 2] = [[2.0, 1.0, 2.0], [2.0, 1.5, 1.0]];

/// The law and its rate at `x` from the middle of the edge, 20 long.
fn law([a, b, c]: [f64; 3], x: f64) -> [f64; 2] {
    let t = (x + 10.0) / 20.0;
    let s = 1.0 - t;
    [
        a * s * s + 2.0 * b * s * t + c * t * t,
        ((b - a) * s + (c - b) * t) / 10.0,
    ]
}

/// How high the envelope of the balls stands at `x` along the edge and `v` from it. The ball of
/// radius `r` at `t` has its centre at `(t, r, r)`; a point `(x, v, z)` of the envelope is on it and
/// `x - t + r' (v - r) + r' (z - r) = -r r'`, so `t = x + r' (v + z - r)`, iterated.
fn height(radii: [f64; 3], x: f64, v: f64) -> f64 {
    let (mut t, mut z) = (x, 0.0);
    for _ in 0..60 {
        let [r, slope] = law(radii, t);
        z = r - sqrt((r * r - (v - r) * (v - r) - (x - t) * (x - t)).max(0.0));
        t = x + slope * (v + z - r);
    }
    if v < law(radii, t)[0] { z } else { 0.0 }
}

/// The round's volume between ends at `-2 + sqrt(13^2 - (5 + side v)^2)` from the middle, by
/// midpoint sums with `v = 2.2 s^2`.
fn fill(radii: [f64; 3], side: f64, n: u32) -> f64 {
    let step = 1.0 / f64::from(n);
    let row = |i: u32| {
        let s = (f64::from(i) + 0.5) * step;
        let v = 2.2 * s * s;
        let end = -2.0 + sqrt(169.0 - (5.0 + side * v) * (5.0 + side * v));
        let heights: f64 = (0..n)
            .map(|j| height(radii, end * (2.0 * (f64::from(j) + 0.5) * step - 1.0), v))
            .sum();
        heights * 2.0 * end * step * 4.4 * s * step
    };
    (0..n).map(row).sum()
}

/// A part 20 long between its corners and 10 wide, its ends arcs of radius 13 about `(-+2, 0)`
/// through the corners, on a plate and as a pocket in it.
fn parts() -> [(&'static str, Brep, f64, f64); 2] {
    let half = atan(5.0 / 12.0);
    let part = |z: f64| {
        let outline = vec![
            line([-10.0, -5.0], [10.0, -5.0]),
            arc([-2.0, 0.0], 13.0, -half, 2.0 * half),
            line([10.0, 5.0], [-10.0, 5.0]),
            arc([2.0, 0.0], 13.0, PI - half, 2.0 * half),
        ];
        extrude_xy(outline, Vec::new(), z, z + 4.0)
    };
    let plate = block([-15.0, -10.0, 0.0], [30.0, 20.0, 6.0]);
    [
        ("boss", union(&plate, &part(6.0)), 6.0, 1.0),
        ("pocket", cut(&plate, &part(2.0)), 2.0, -1.0),
    ]
}

fn law_size(body: &Brep, round: LawRound, radii: &[f64], z: f64) -> Size {
    let radii: Vec<Length> = radii.iter().map(|&x| mm(x)).collect();
    let from = vertex_at(body, [-10.0, -5.0, z]);
    let knots: Vec<f64> = [0.0, 1.0]
        .iter()
        .flat_map(|&k| vec![k; radii.len()])
        .collect();
    let degree = radii.len() - 1;
    Size::law(EdgeLaw::bspline(Measure::Radius, round, degree, &knots, &radii, from).unwrap())
}

/// A rolling-ball law round that ends at corners with curved sides is the envelope of its balls,
/// cut by the sides carried on. On the boss the rail on the plate runs on past the side to the
/// plate's own; the side ends it all the same.
#[test]
fn a_rolling_ball_law_round_ends_on_curved_sides() {
    for (name, body, z, side) in parts() {
        for radii in LAWS {
            let e = edge_at(&body, [0.0, -5.0, z]);
            let (coarse, fine) = (fill(radii, side, 100), fill(radii, side, 200));
            let want = vol(&body) + fine + (fine - coarse) / 3.0;
            let size = law_size(&body, LawRound::RollingBall, &radii, z);
            let b = blended(&body, &[e], size, Section::Circle).unwrap();
            assert_eq!(wrong(&b, want, 1e-4), None, "{name} {radii:?}");
        }
    }
}
