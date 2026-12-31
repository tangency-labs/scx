// Written for solidcorex. Apache-2.0.
//! Row `PF8637`: a box standing 0.5 out of a ball of radius 10, nearly as wide as the ball or its
//! rounds nearly as high as the box, the junction loop rounded. The rounds of neighbouring sides
//! trim each other at the box's corners, and those of the long sides are cut by the box's top.
//!
//! - The box 18 x 1, rounds of 1.2: a section edge that ends one rounding past a knot was not
//!   measured (`blend_crease`, the curve search).
//! - The box 14 x 8, rounds of 2.2: the long side's round rises 0.007 past the top, so its line
//!   on the top leaves the box's edge by 1.2e-5 at most, over 0.77. The traced line, 1.8e-7 off at
//!   its ends, crosses the edge again 0.021 from each, where it has not left it yet: read as places of
//!   their own, the two crossings left a piece missing under Sample (`blend_crease`, issue 1088).
//!
//! Truth: with the ball of the round at `h + r` from the axis plane of a side at `h`, and
//! `R + r` from the ball's centre, the round's height over the plan is
//! `sqrt((sqrt((R + r)^2 - (h + r)^2) - sqrt(r^2 - (p - h - r)^2))^2 - q^2)`, `p` out from the side's
//! plane through the centre and `q` along it; the fill is under the rounds and the box's top, over
//! the ball. Integrated over the plan by the midpoint rule in `1 - cos`, on 2000, 4000 and 8000
//! squared, and extrapolated: settled to 2e-6.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The volume and the faces of the box `w` x `d` on the ball, its junction loop rounded `r`,
/// Full-clean.
fn rounded([w, d, r]: [f64; 3], proofs: Proofs) -> (f64, usize) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ball = sphere(&Frame::WORLD, mm(10.0), cx).unwrap().body;
    let bottom = (100.0 - (w * w + d * d) / 4.0).sqrt() - 1.0;
    let f = Frame::new(Point3::new(-w / 2.0, -d / 2.0, bottom), Vec3::Z, Vec3::X).unwrap();
    let b = block(&f, [mm(w), mm(d), mm(10.5 - bottom)], cx)
        .unwrap()
        .body;
    let body = boolean(&ball, &b, BooleanOp::Union, cx).unwrap().body;
    let edges = body
        .edges()
        .filter(|e| {
            let balls = e
                .fins()
                .filter(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Sphere(_)))
                .count();
            balls == 1 && e.fins().count() == 2
        })
        .map(scx_brep::Edge::id)
        .collect();
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let out = blend_with(&body, &asks, &BlendOptions::default(), cx)
        .unwrap_or_else(|e| panic!("{w} x {d}, {r}, {proofs:?}: {e}"))
        .done
        .body;
    let found = scx_check::check(&out, cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{w} x {d}, {r}, {proofs:?}: {found:?}"
    );
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = volume(&out, rel, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    (v, out.faces().count())
}

/// The ball, the box's top, its sides, the two long ones each cut in two where their round reaches
/// the top, and the four rounds: twelve faces.
#[test]
fn a_low_box_s_foot_rounds_trim_each_other_and_the_box_s_top() {
    let cases = [
        ([18.0, 3.0, 0.8], 4_308.573_474),
        ([18.0, 1.0, 1.2], 4_236.789_996),
        ([14.0, 8.0, 2.2], 4_389.466_112),
        ([14.0, 8.0, 2.201], 4_389.474_901),
        ([14.0, 8.0, 2.25], 4_389.909_033),
    ];
    let built = |case: [f64; 3], proofs: Proofs, truth: f64| {
        let (v, faces) = rounded(case, proofs);
        assert!((v - truth).abs() < 1e-5, "{case:?} {proofs:?}: {v}");
        assert_eq!(faces, 12, "{case:?} {proofs:?}");
    };
    for (case, truth) in cases {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            built(case, proofs, truth);
        }
    }
    // under Prove the two rounds' touch on the ball is not proved below r = 1
    built([18.0, 1.0, 0.8], Proofs::Sample, 4_231.505_864);
}
