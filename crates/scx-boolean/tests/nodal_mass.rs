// Written for solidcorex. Apache-2.0.
//! The volumes of Booleans whose sections are a nodal pair's exact lobes (research 74 §82):
//! a ball of radius `R` about the origin and a post of radius `R / 2` along `z` about
//! `(R / 2, 0)`, which passes through the ball's centre and touches the sphere from inside
//! at `(R, 0, 0)`, so the walls meet in Viviani's figure eight with its node there.
//!
//! Hand-derived truth: the common part is the points over the post's disk `D`
//! (`rho <= R cos(theta)` in polar form about the origin) under the ball's height
//! `2 sqrt(R^2 - rho^2)`, so
//! `V = 2 int_{-pi/2}^{pi/2} int_0^{R cos theta} sqrt(R^2 - rho^2) rho d rho d theta
//!    = (2 / 3) R^3 int (1 - |sin theta|^3) d theta = (2 / 3) R^3 (pi - 4 / 3)`.
//! The cut is the ball's `4 pi R^3 / 3` less it, the union the ball and the post less it.
//! The sections are exact curves, so the volumes are judged to `1e-7` of the value, at
//! `R = 2` and `R = 2000`; each body passes the contract.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_check::Contacts;
use scx_curve::{Curve, Curve2};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, pcurve_edge_gap};
use scx_testkit::bodies::made;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The ball of radius `big` and the post of radius `big / 2` through its centre (its seam
/// ruling along `seam`), from `-1.5 big` for `3 big`.
fn pair(big: f64, doc: Document, seam: [f64; 3]) -> (Brep, Brep) {
    let z = [0.0, 0.0, 1.0];
    let ball = made::sphere(
        &frame([0.0; 3], z, [1.0, 0.0, 0.0]),
        Length::from_mm(big),
        &doc,
    )
    .unwrap()
    .body;
    let post = made::cylinder(
        &frame([0.5 * big, 0.0, -1.5 * big], z, seam),
        Length::from_mm(0.5 * big),
        Length::from_mm(3.0 * big),
        &doc,
    )
    .unwrap()
    .body;
    (ball, post)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body;
    scx_check::contract(&body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{op:?}: contract: {e:?}"));
    body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn viviani_volumes_at_two_scales() {
    for big in [2.0, 2000.0] {
        let doc = Document::default();
        let (ball, post) = pair(big, doc, [0.0, 1.0, 0.0]);
        let cube = big * big * big;
        let common = 2.0 / 3.0 * cube * (PI - 4.0 / 3.0);
        let ball_v = 4.0 / 3.0 * PI * cube;
        let post_v = PI * 0.25 * big * big * 3.0 * big;
        for (op, want) in [
            (BooleanOp::Intersect, common),
            (BooleanOp::Subtract, ball_v - common),
            (BooleanOp::Union, ball_v + post_v - common),
        ] {
            let got = volume(&run(&ball, &post, op, doc));
            assert!(
                (got - want).abs() <= 1e-7 * want,
                "{op:?} at R = {big}: {got} against {want}"
            );
        }
    }
}

/// Recheck the fitted images with a budget proportional to their spans.
/// The search charges a point per new cut. Allow a fixed margin per
/// image for the few pieces that straddle a chart boundary.
fn proof_work(body: &Brep, zone: f64) -> (u64, u64) {
    let (mut spans, mut work) = (0, 0);
    for f in body.faces() {
        for u in f.uses() {
            let UseGeom::Pcurve {
                curve: pc @ Curve2::Nurbs(q),
                interval,
            } = u.geom()
            else {
                continue;
            };
            let EdgeShape::Curve {
                curve: edge @ Curve::Nurbs(c),
                ..
            } = u.edge().shape()
            else {
                continue;
            };
            if c.degree() != 4 || !c.is_rational() {
                continue;
            }
            let count = q
                .knots()
                .windows(2)
                .filter(|w| w[0] < w[1] && w[0] < interval.max() && interval.min() < w[1])
                .count() as u64;
            let mut budget = Budget::new(16 * count + 64);
            let gap = pcurve_edge_gap(
                f.surface(),
                pc,
                edge,
                interval,
                Aim::Against(zone),
                &mut budget,
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{count} spans at {zone} mm: {e:?}"));
            assert!(gap.upper() <= zone, "{gap:?} at {zone} mm");
            spans += count;
            work += budget.used();
        }
    }
    assert!(spans > 0);
    (spans, work)
}

/// #658. Both seams pass through the node. Hold the resolution fixed
/// first, then hold the requested relative accuracy fixed.
#[test]
fn viviani_fits_and_full_check_at_fixed_and_relative_resolution() {
    let settings = Settings::new().with_proofs(Proofs::Prove);
    let mut faces = None;
    for radius in [0.01, 0.1, 10., 1_000., 10_000., 100_000.] {
        for zone in [1e-5, radius * 1e-6] {
            let doc = Document::with_resolution(Resolution::new(Length::from_mm(zone)).unwrap());
            let (ball, post) = pair(radius, doc, [1., 0., 0.]);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(&ball, &post, BooleanOp::Intersect, &mut cx)
                .unwrap_or_else(|e| panic!("R={radius}, resolution={zone}: {e:?}"));
            let body = &done.body;
            let count = body.faces().count();
            assert_eq!(count, *faces.get_or_insert(count));
            let normalized = volume(body) / (radius * radius * radius);
            let expected = 2. * PI / 3. - 8. / 9.;
            assert!(
                (normalized - expected).abs() <= 1e-7 * expected,
                "R={radius}, resolution={zone}, V/R^3={normalized}"
            );
            let (spans, proof) = proof_work(body, zone);
            let mut fresh = Scratch::new();
            let mut check = Cx::new(&doc, &settings, &mut fresh, &stop, &NoTrace);
            let full = scx_check::check(body, &mut check, scx_check::Scope::Full).unwrap();
            assert!(full.is_proved(), "R={radius}, resolution={zone}: {full:?}");
            eprintln!(
                "R={radius} resolution={zone} spans={spans} gap={proof} build={} full={}",
                done.report.work, full.spent.work
            );
        }
    }
}
