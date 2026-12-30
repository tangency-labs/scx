// Written for solidcorex. Apache-2.0.
//! The volumes of the tangent tee's Booleans (`CO6c`, research 74 §85.1): a main cylinder of
//! radius 5 along `x` and a branch of radius 3 along `y` whose axis is raised to `z = 2`, so
//! the branch touches the main wall from inside at `(0, 0, 5)` and the walls meet in two
//! exact lobes through that node (74 §82).
//!
//! Hand-derived truth: at height `z` the common part is a rectangle `2 sqrt(9 - (z - 2)^2)`
//! wide in `x` by `2 sqrt(25 - z^2)` in `y`, so
//! `V = int_{-1}^{5} 4 sqrt(9 - (z - 2)^2) sqrt(25 - z^2) dz = 96 sqrt(15) - 128 L`,
//! `L = asinh(sqrt(6) / 2)` (with `z = 2 - 3 cos t` the integrand is elementary; checked by
//! quadrature to `1e-13`). The cut is the main's `750 pi` less it, the union the main and
//! the branch (`270 pi`) less it. Before `CO6c` the lobes, closed curves through the node,
//! were never cut there, and the build refused `non_manifold` at the node; the lobes are
//! exact, so the volumes are judged to `1e-7` of the value, and each body passes the
//! contract.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The main cylinder and the branch, each 30 long, their seam rulings away from the node.
fn tee(doc: Document) -> (Brep, Brep) {
    let main = made::cylinder(
        &frame([-15.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        Length::from_mm(5.0),
        Length::from_mm(30.0),
        &doc,
    )
    .unwrap()
    .body;
    let branch = made::cylinder(
        &frame([0.0, -15.0, 2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        Length::from_mm(3.0),
        Length::from_mm(30.0),
        &doc,
    )
    .unwrap()
    .body;
    (main, branch)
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
fn tangent_tee_volumes() {
    let doc = Document::default();
    let (main, branch) = tee(doc);
    // `asinh(sqrt(6) / 2) = ln((sqrt(6) + sqrt(10)) / 2)`, to the last place.
    let l = 1.031_718_534_447_780_2;
    let common = 96.0 * 15.0_f64.sqrt() - 128.0 * l;
    for (op, want) in [
        (BooleanOp::Intersect, common),
        (BooleanOp::Subtract, 750.0 * PI - common),
        (BooleanOp::Union, 1020.0 * PI - common),
    ] {
        let got = volume(&run(&main, &branch, op, doc));
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{op:?}: {got} against {want}"
        );
    }
}

/// With u = y + R, the overlap at each y is a rectangle of area
/// 4 u sqrt((2R - u)(2r - u)). Set w = R + r - u and integrate
/// 4 (b - w) sqrt(w² - gap²) from gap to b = R + r.
fn common_volume(big: f64, gap: f64) -> f64 {
    let small = big - gap;
    let b = big + small;
    let h = 2.0 * (big * small).sqrt();
    2.0 * b * (b * h - gap * gap * scx_num::fmath::ln((b + h) / gap)) - 4.0 * h * h * h / 3.0
}

/// #2660. At y = -R the lobes meet at one vertex. On the other side,
/// the hole reaches y = r - gap, leaving a web of thickness 2 gap.
fn web(big: f64, gap: f64, seam: [f64; 3], proofs: Proofs) {
    use scx_brep::EntityKind;
    use scx_check::{Finding, Scope};

    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let what = format!("R={big}, gap={gap}, {proofs:?}, seam={seam:?}");
    let upright = frame([0., 0., -30.], [0., 0., 1.], seam);
    let cross = frame([-40., -gap, 0.], [1., 0., 0.], [0., 1., 0.]);
    let a = made::cylinder(&upright, Length::from_mm(big), Length::from_mm(60.), &doc)
        .unwrap()
        .body;
    let b = made::cylinder(
        &cross,
        Length::from_mm(big - gap),
        Length::from_mm(80.),
        &doc,
    )
    .unwrap()
    .body;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = boolean(&a, &b, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
    let found = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    let [Finding::VertexNotManifold { vertex, pieces: 2 }] = found.list[..] else {
        panic!("{what}: {:?}", found.list)
    };
    assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
    let at = out.vertex(vertex).unwrap().point();
    assert!(
        (at - Point3::new(0., -big, 0.)).length() < 1e-9,
        "{what}: {at:?}"
    );
    let hits = scx_bodyq::pick(
        &out,
        Point3::ORIGIN,
        Vec3::Y,
        EntityKind::Face,
        Length::ZERO,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    let [inner, outer] = &hits[..] else {
        panic!("{what}: {hits:?}")
    };
    assert!((outer.depth - big).abs() < 1e-9, "{what}: {hits:?}");
    assert!(
        (outer.depth - inner.depth - 2.0 * gap).abs() < 1e-9,
        "{what}: {hits:?}"
    );
    let want = PI * big * big * 60.0 - common_volume(big, gap);
    let got = volume(&out);
    assert!((got - want).abs() < 1e-7 * want, "{what}: {got} vs {want}");
}

#[test]
fn the_web_of_two_nearly_equal_bars() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for big in [10.0, 6.0] {
            for gap in [0.00001, 0.00002, 0.00005, 0.0001, 0.0004, 0.001] {
                web(big, gap, [1., 0., 0.], proofs);
            }
        }
    }
}

#[test]
fn the_web_with_the_seam_on_the_other_lobe_or_at_the_node() {
    for seam in [[-1., 0., 0.], [3., 4., 0.], [0., -1., 0.]] {
        web(10., 0.00005, seam, Proofs::Prove);
    }
}

/// Two bars 80 long, 45 degrees apart, touching along no more than the point where both meet the plane `y = 0`
/// from below. At one depth each is a strip as wide as when they cross squarely, and the strips' common
/// parallelogram is larger by one over the sine of the angle. A seam lies across a lobe in each pair of turns.
#[test]
fn nearly_equal_bars_at_45_degrees() {
    let lean = 0.25 * PI;
    let (sin, cos) = scx_num::fmath::sin_cos(lean);
    let bar = |r: f64, z: [f64; 3], turn: f64| {
        let (s, c) = scx_num::fmath::sin_cos(turn);
        let from = [-40.0 * z[0], -r, -40.0 * z[2]];
        let seam = [s * z[2], c, -s * z[0]];
        let [r, h] = [r, 80.0].map(Length::from_mm);
        made::cylinder(&frame(from, z, seam), r, h, &Document::default())
            .unwrap()
            .body
    };
    for big in [6.000_02, 6.000_1, 6.000_2] {
        let common = common_volume(big, big - 6.0) / sin;
        let both = 80.0 * PI * (36.0 + big * big);
        for turns in [[0.05, 1.5], [3.0, 0.3]] {
            let a = bar(6.0, [0.0, 0.0, 1.0], turns[0]);
            let b = bar(big, [sin, 0.0, cos], turns[1]);
            for (op, want) in [
                (BooleanOp::Intersect, common),
                (BooleanOp::Union, both - common),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{big} {turns:?} {op:?} {proofs:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let (doc, stop) = (Document::default(), Stop::new());
                    let mut scratch = Scratch::new();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let out = boolean(&a, &b, op, &mut cx)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                        .body;
                    let said = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
                    assert!(
                        said.is_clean() && said.undecided.is_empty(),
                        "{what}: {said:?}"
                    );
                    let got = volume(&out);
                    assert!(
                        (got - want).abs() < 1e-9 * want,
                        "{what}: {got} against {want}"
                    );
                }
            }
        }
    }
}
