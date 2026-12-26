// Written for solidcorex. Apache-2.0.
//! Rounds wider than a small chamfer at a corner (row `PF8644`): a 20 mm box, its upright edge at
//! (20, 0) chamfered 0.2, then the two upright edges of the chamfer and the three top edges at that
//! corner rounded by one radius `r` in one call.
//!
//! Truth, one integral over the height. `d` below is how far a ball's section stands in from the
//! sides at a height, `d = r - sqrt(r^2 - t^2)` at `t` above `20 - r`, and none below that. Up to
//! `r = 0.2 / (2 - sqrt(2)) = 0.3414` the ball touches the chamfer: the section is the square less
//! the chamfer's triangle, moved in by `d`, its two corners of 135 degrees rounded `r - d`, each
//! taking `(r - d)^2 (tan(pi/8) - pi/8)`. Past it the ball passes the chamfer by and the section is
//! the square moved in by `d` with its corner rounded `r - d`. At r 0.3 the integral is
//! 7998.754775696602, solidcore's body too.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, SQRT_2};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edges whose middles are `at`, one each.
fn picks(b: &Brep, at: &[[f64; 3]]) -> Vec<EdgeId> {
    at.iter()
        .map(|p| {
            let p = Point3::new(p[0], p[1], p[2]);
            let mut on = b.edges().filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - p).length() < 1e-9
                }
                EdgeShape::Collapsed => false,
            });
            let (Some(e), None) = (on.next(), on.next()) else {
                panic!("not one edge at {p:?}");
            };
            e.id()
        })
        .collect()
}

/// The box with its upright edge at (20, 0) chamfered 0.2.
fn cut_box() -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&frame, [20.0; 3].map(mm), &mut cx)
        .unwrap()
        .body;
    let ask = BlendAsk {
        edges: picks(&block, &[[20.0, 0.0, 10.0]]),
        size: Size::Chamfer(Chamfer::Equal(mm(0.2))),
        section: Section::Chord,
    };
    blend(&block, &[ask], &mut cx).unwrap().done.body
}

/// Module docs.
fn truth(r: f64) -> f64 {
    let area = |d: f64| {
        let (side, round) = (20.0 - d, r - d);
        if r < 0.2 / (2.0 - SQRT_2) {
            let leg = 0.2 - d * (2.0 - SQRT_2);
            let ear = fmath::tan(PI / 8.0) - PI / 8.0;
            side * side - 0.5 * leg * leg - 2.0 * round * round * ear
        } else {
            side * side - round * round * (1.0 - 0.25 * PI)
        }
    };
    // over the ball's angle `a`, `t = r sin(a)`, by Simpson's rule
    let n = 400_u32;
    let h = 0.5 * PI / f64::from(n);
    let f = |i: u32| {
        let c = fmath::cos(h * f64::from(i));
        area(r - r * c) * r * c
    };
    let inner: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(i))
        .sum();
    (20.0 - r) * area(0.0) + (f(0) + inner + f(n)) * h / 3.0
}

#[test]
fn rounds_wider_than_a_corner_s_small_chamfer_are_built() {
    assert!((truth(0.3) - 7_998.754_775_696_602).abs() < 1e-9);
    let flat = cut_box();
    let net = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
    let at = [
        [9.9, 0.0, 20.0],
        [19.9, 0.1, 20.0],
        [20.0, 10.1, 20.0],
        [19.8, 0.0, 10.0],
        [20.0, 0.2, 10.0],
    ];
    let mut wrong = Vec::new();
    for (what, body) in [("planes", &flat), ("nets", &net)] {
        for r in [0.15, 0.21, 0.25, 0.3, 0.34, 0.36] {
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            let ask = BlendAsk {
                edges: picks(body, &at),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let out = match blend(body, &[ask], &mut cx) {
                Ok(b) => b.done.body,
                Err(e) => {
                    wrong.push(format!("{what}, r {r}: {e:?}"));
                    continue;
                }
            };
            let v = volume(
                &out,
                RelAccuracy::new(1e-12).unwrap(),
                cx.scratch,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            if (v - truth(r)).abs() > 1e-7 {
                wrong.push(format!("{what}, r {r}: {v} for {}", truth(r)));
            }
            let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
            if report.class != Class::Solid || !report.is_clean() {
                wrong.push(format!("{what}, r {r}: {report:?}"));
            }
            scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
