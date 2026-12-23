// Written for solidcorex. Apache-2.0.
//! A pocket in a nearly square turned side, its mouth rounded (row `PF7446`). The side rises along
//! the axis by less than the resolution over a width of 41 and is laid on the plane at its middle
//! height, so the pocket and its round are those of a flat face; the volume the plane moves stays
//! on the record through both.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use crate::sc::{block, edges_at, frame, mm, vol, with_cx};

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `body` is Full clean, its volume `truth` within what it records leaving out.
fn holds(body: &Brep, truth: f64, what: &str) {
    let report = with_cx(|cx| scx_check::check(body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{what}: {report:?}");
    let bound: f64 = body.removed().iter().map(|r| r.bound).sum();
    let off = vol(body) - truth;
    assert!(
        bound > 0.0 && off.abs() <= bound + 1e-8,
        "{what}: off {off:e}, records {bound:e}"
    );
}

/// The pocket is 2 x 2 and 1 deep, its mouth rounded 0.25: at depth `t` the round opens it by
/// `g = r - sqrt(r^2 - (r - t)^2)` along each side, and the ball rolls round the solid's edge at
/// each corner, a quarter of a circle of radius `g` there: `8 g + pi g^2` more of area. The
/// integral of `g` over the depth is `(1 - pi / 4) r^2`, of `g^2` `(5 / 3 - pi / 2) r^3`.
#[test]
fn a_pocket_in_a_nearly_square_turned_side_is_cut_and_rounded() {
    let (far, r) = (42.0, 0.25_f64);
    let (s, c) = fmath::sin_cos(0.5);
    let (x, y) = (0.5 * far * c, 0.5 * far * s);
    let opened = 8.0 * (1.0 - PI / 4.0) * r * r + PI * r * r * r * (5.0 / 3.0 - PI / 2.0);
    for rise in [1e-6, 9e-6] {
        let p = [[1.0, 0.0], [far, -rise], [far, 3.0], [2.0, 3.0]];
        let sides = || p.iter().zip(p.iter().cycle().skip(1));
        let truth: f64 = sides()
            .map(|(a, b)| (a[0] + b[0]) * (a[0] * b[1] - b[0] * a[1]) / 6.0)
            .sum();
        let segments = sides()
            .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
            .collect();
        let section = Region::new(segments, vec![], Document::default().resolution()).unwrap();
        let turned = with_cx(|cx| {
            scx_make::revolve(
                &section,
                &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
                scx_make::Turn::Partial { from: 0.0, to: 1.0 },
                cx,
            )
            .unwrap()
            .body
        });
        holds(&turned, truth, "turned");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{rise:e} {proofs:?}");
            let tool = block([x - 1.0, y - 1.0, -1.0], [2.0; 3]);
            let cut = with_proofs(proofs, |cx| {
                boolean(&turned, &tool, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
            holds(&cut, truth - 4.0, &format!("{what} cut"));
            let mouth = [
                [x - 1.0, y, 0.0],
                [x + 1.0, y, 0.0],
                [x, y - 1.0, 0.0],
                [x, y + 1.0, 0.0],
            ];
            let ask = scx_blend::BlendAsk {
                edges: edges_at(&cut, &mouth),
                size: scx_blend::Size::Radius(mm(r)),
                section: scx_surface::blend::Section::Circle,
            };
            let round = with_proofs(proofs, |cx| {
                scx_blend::blend_with(&cut, &[ask], &scx_blend::BlendOptions::default(), cx)
                    .unwrap()
                    .done
                    .body
            });
            holds(&round, truth - 4.0 - opened, &format!("{what} rounded"));
        }
    }
}
