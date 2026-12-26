// Written for solidcorex. Apache-2.0.
//! Row `PF9706`: rounds of exact nets whose rail runs along a line of the body, under
//! `Proofs::Sample`: along a crease of its support, and along a boundary edge of its face.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{block, cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A context that samples and keeps nets as nets.
fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

/// The round of `r` along the one edge of `solid`'s NURBS twin whose middle is `on`: a valid
/// body of volume `truth`.
fn rounded(solid: &Brep, on: Point3, r: f64, truth: f64) {
    let edges: Vec<_> = solid
        .edges()
        .filter(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.evaluate(0.5)) - on).length() < 1e-6
            }
            scx_brep::EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 1);
    let twin = scx_bodyq::nurbs_twin(solid, &[]).unwrap().body;
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let made = with_cx(|cx| blend_with(&twin, &asks, &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("r {r}: {e}"));
    let out = &made.done.body;
    let found = with_cx(|cx| scx_check::check(out, cx, Scope::Full).unwrap());
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "r {r}: {found:?}"
    );
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = volume(out, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value;
    // the round's net stands within the resolution (1e-5) of its surface, over under 100 mm2
    assert!((v - truth).abs() < 1e-3, "r {r}: {v} against {truth}");
}

/// A ball of 10 cut flat 3 below its centre, its rim rounded by 3: the round's centre is at the
/// ball's equator's height, so its rail there is the equator, the knot line the twin's two
/// halves meet in. The rate across that line is zero, and came out 4e-17 to the far side of
/// either half. Truth: the upper half ball, and below it the turned section of half width
/// `7 + sqrt(9 - z^2)`.
#[test]
fn a_rail_along_its_supports_crease_keeps_its_rate() {
    let (big, r) = (10.0_f64, 3.0_f64);
    let solid = with_cx(|cx| {
        let ball = sphere(&Frame::WORLD, mm(big), cx).unwrap().body;
        let low = block(&at(-15.0, -15.0, -15.0), [30.0, 30.0, 15.0 - r].map(mm), cx)
            .unwrap()
            .body;
        boolean(&ball, &low, BooleanOp::Subtract, cx).unwrap().body
    });
    let rim = (big * big - r * r).sqrt();
    let a = big - r;
    let below = PI * (a * a * r + a * PI * r * r / 2.0 + 2.0 * r * r * r / 3.0);
    let truth = 2.0 * PI * big * big * big / 3.0 + below;
    rounded(&solid, Point3::new(-rim, 0.0, -r), r, truth);
}

/// A bar of width 2 with a round end of radius 1, its square end's edge rounded by the flat's
/// whole length, 1.5: the rail on the flat is the seam the round end starts at. It runs along that
/// edge and never over it.
#[test]
fn a_rail_along_a_smooth_seam_does_not_leave_over_it() {
    let (r, high) = (1.5, 10.0);
    let solid = with_cx(|cx| {
        let flat = block(&at(-1.0, -r, 0.0), [2.0, r, high].map(mm), cx)
            .unwrap()
            .body;
        let end = cylinder(&at(0.0, 0.0, 0.0), mm(1.0), mm(high), cx)
            .unwrap()
            .body;
        boolean(&flat, &end, BooleanOp::Union, cx).unwrap().body
    });
    let truth = high * (2.0 * r + PI / 2.0 - (1.0 - PI / 4.0) * r * r);
    rounded(&solid, Point3::new(1.0, -r, high / 2.0), r, truth);
}
