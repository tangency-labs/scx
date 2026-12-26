// Written for solidcorex. Apache-2.0.
//! The base outline of a post rounded where its walls meet at a knife edge (row PF8590): the
//! post stands on a square whose sides are arcs bowed in by 4, its corners 2.8 degrees
//! wide, as `concave_square_loft`'s are at sag 4. The rounds of two walls meet in a mitre at
//! that same angle, where a curve on both rounds to the tolerance may stand twenty times as far
//! from the line they cross in.
//!
//! Truth: a round of the base edges by `r` cuts the section at `z = r (1 - sin a)` to the
//! post's with every arc's radius grown by `r (1 - cos a)`, about the same four centres.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{arc, edges_at, extrude_xy, mm, vol};

/// The post's height, the arcs' radius (through the corners `(+-10, +-10)` and 4 in at the
/// sides' middles) and their centres' distance from the axis.
const H: f64 = 5.0;
const R: f64 = 14.5;
const C: f64 = 20.5;

/// The post: each side the arc about `(0, -C)` or its quarter turns, seen from the axis.
fn post() -> Brep {
    let half = fmath::asin(10.0 / R);
    let sides = (0..4)
        .map(|k| {
            let turn = f64::from(k) * FRAC_PI_2;
            let out = turn - FRAC_PI_2;
            let centre = [C * fmath::cos(out), C * fmath::sin(out)];
            arc(centre, R, out + PI + half, -2.0 * half)
        })
        .collect();
    extrude_xy(sides, Vec::new(), 0.0, H)
}

/// The section's area where the arcs' radius is `rho`: the square on its corners `(+-t, +-t)`
/// less four circular segments.
fn section(rho: f64) -> f64 {
    let t = 0.5 * (C - (2.0 * rho * rho - C * C).sqrt());
    4.0 * t * t - 4.0 * (rho * rho * fmath::asin(t / rho) - t * (C - t))
}

/// The rounded post's volume, Simpson's rule on the closed form's angle.
fn truth(r: f64) -> f64 {
    let n = 2000;
    let f = |i: i32| {
        let a = FRAC_PI_2 * f64::from(i) / f64::from(n);
        section(R + r * (1.0 - fmath::cos(a))) * r * fmath::cos(a)
    };
    let inner: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(i))
        .sum();
    section(R) * (H - r) + (f(0) + inner + f(n)) * FRAC_PI_2 / f64::from(3 * n)
}

/// On the walls' NURBS forms under Sample, whose mitres are traced by the pin's two points. Held
/// to the two rounds alone, the trace left all four mitres crossed at every radius here. (On the
/// cylinders themselves the rounds are tori and never crossed.)
#[test]
fn a_base_round_mitred_at_a_knife_edge_has_no_crossing_faces() {
    let body = scx_bodyq::nurbs_twin(&post(), &[]).unwrap().body;
    let base = edges_at(
        &body,
        &[
            [0.0, -6.0, 0.0],
            [6.0, 0.0, 0.0],
            [0.0, 6.0, 0.0],
            [-6.0, 0.0, 0.0],
        ],
    );
    for r in [0.2, 0.4, 0.8] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(Proofs::Sample),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: base.clone(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let done = blend(&body, &[ask], &mut cx).unwrap().done.body;
        let report = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "r {r}: {report:?}"
        );
        // six of the post's and a round for each side
        assert_eq!(done.faces().len(), 10, "r {r}");
        // the rounds' nets, no larger than four quarter tubes on the 22.1 long sides, lie within
        // half the resolution of the tori
        let (v, want) = (vol(&done), truth(r));
        let off = 4.0 * 22.1 * FRAC_PI_2 * r * 5e-6;
        assert!((v - want).abs() <= off, "r {r}: {v} against {want}");
    }
}
