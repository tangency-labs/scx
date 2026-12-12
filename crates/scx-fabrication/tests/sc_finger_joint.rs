// Written for solidcorex. Apache-2.0.
//! SolidCraft's finger joint tests (`crates/engine/tests/unit/cmd/finger_joint_tests.rs`,
//! PF3018 batch B7), restated on [`finger_joint`]: the plates SolidCraft builds and moves,
//! given here in place, judged by closed-form volumes where the plates cross square or at an
//! angle, and in every case by the two jointed plates no longer overlapping.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_fabrication::{FingerJoint, Jointed, finger_joint};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The box of `size` with its corner at `o`, its edges along `x`, `z x x` and `z`.
fn plate(o: [f64; 3], x: [f64; 3], z: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap();
    block(&at, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn upright(o: [f64; 3], size: [f64; 3]) -> Brep {
    plate(o, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], size)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn joint(count: u32, clearance: f64, inverted: bool) -> FingerJoint {
    FingerJoint {
        count,
        clearance,
        edge_offset: 0.0,
        inverted,
    }
}

/// The two plates share no volume (SolidCraft's `no_overlap_after`).
fn apart(j: &Jointed, what: &str) {
    let (a, b) = (j.first.body.body(), j.second.body.body());
    let both = run(|cx| boolean(a, b, BooleanOp::Intersect, cx)).unwrap();
    let solids = both.body.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solids, 0, "{what}: the plates still overlap");
}

/// SolidCraft's `finger_joint_cuts_complementary_teeth_and_keeps_both_bodies`: two 3 thick
/// plates, 50 tall, crossing square at their middles (the overlap 3 x 3 x 50), three
/// fingers, clearance 0.1. The 7 segments are `w = 50 / 7` along z; the first plate loses
/// its 3 inner odd ones widened by the clearance, the second the 4 even ones (the two at
/// the ends widened only inward, the plates ending there). Each slot is also the clearance
/// wider than the other plate's 3 thickness, through its own 3: `3 (w + 0.1) 3 x 3.1` and
/// `(4 w + 0.3) 3 x 3.1`. Both bodies stay, and share nothing.
#[test]
fn finger_joint_cuts_complementary_teeth_and_keeps_both_bodies() {
    let a = upright([0.0; 3], [100.0, 3.0, 50.0]);
    let b = upright([48.5, -48.5, 0.0], [3.0, 100.0, 50.0]);
    let j = run(|cx| finger_joint(&a, &b, &joint(3, 0.1, false), cx)).unwrap();
    let w = 50.0 / 7.0;
    near(
        volume(&a) - volume(j.first.body.body()),
        3.0 * (w + 0.1) * 3.0 * 3.1,
        1e-9,
        "first",
    );
    near(
        volume(&b) - volume(j.second.body.body()),
        (4.0 * w + 0.3) * 3.0 * 3.1,
        1e-9,
        "second",
    );
    apart(&j, "square");
}

/// SolidCraft's `finger_joint_angled_cuts_go_through_the_plate`: the first plate 100 x 3 x
/// 30, the second (3 x 100 x 90) turned 60 degrees about z and moved so the two cross over
/// z 0 to 20. Each plate's cuts go through its whole thickness and over the overlap's
/// whole extent across it, `3 (6 + 3 sqrt 3)`: the first loses 3/7 of the 20 under that
/// section, the second 4/7, more between them than the overlap itself; they share nothing
/// after.
#[test]
fn finger_joint_angled_cuts_go_through_the_plate() {
    let a = upright([0.0; 3], [100.0, 3.0, 30.0]);
    let (c, s) = (0.5, 3f64.sqrt() / 2.0);
    let (u, v) = ([c, s, 0.0], [-s, c, 0.0]);
    let centre = [50.0, 1.5, -25.0];
    let corner = [0, 1, 2].map(|i| centre[i] - 1.5 * u[i] - 50.0 * v[i]);
    let corner = [corner[0], corner[1], -70.0];
    let b = plate(corner, u, [0.0, 0.0, 1.0], [3.0, 100.0, 90.0]);
    let overlap = run(|cx| boolean(&a, &b, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    let j = run(|cx| finger_joint(&a, &b, &joint(3, 0.0, false), cx)).unwrap();
    let section = 9.0 * (1.0 + s) / 0.5;
    let (ra, rb) = (
        volume(&a) - volume(j.first.body.body()),
        volume(&b) - volume(j.second.body.body()),
    );
    near(ra, section * 20.0 * 3.0 / 7.0, 1e-9, "first");
    near(rb, section * 20.0 * 4.0 / 7.0, 1e-9, "second");
    assert!(ra + rb > volume(&overlap), "the cuts go beyond the overlap");
    apart(&j, "angled");
}

/// SolidCraft's `finger_joint_accepts_sloped_overlap_with_rectangular_cuts`: the second
/// plate (3 x 100 x 50) turned 20 degrees about y and moved onto the first's middle, so
/// they cross on a slope; in either order, inverted or not, with clearance 0 and 0.2, both
/// plates lose material and share nothing after.
#[test]
fn finger_joint_accepts_sloped_overlap_with_rectangular_cuts() {
    let a = upright([0.0; 3], [100.0, 3.0, 50.0]);
    let t = 20f64.to_radians();
    let (c, s) = (fmath::cos(t), fmath::sin(t));
    // Turned about y: x to (cos, 0, -sin), z to (sin, 0, cos).
    let (u, w) = ([c, 0.0, -s], [s, 0.0, c]);
    let local = [-1.5, -50.0, 0.0];
    let corner = [
        u[0] * local[0] + w[0] * local[2] + 50.0,
        local[1] + 1.5,
        u[2] * local[0] + w[2] * local[2],
    ];
    let b = plate(corner, u, w, [3.0, 100.0, 50.0]);
    for swap in [false, true] {
        for inverted in [false, true] {
            for clearance in [0.0, 0.2] {
                let what = format!("swap {swap}, inverted {inverted}, clearance {clearance}");
                let (first, second) = if swap { (&b, &a) } else { (&a, &b) };
                let j = run(|cx| finger_joint(first, second, &joint(3, clearance, inverted), cx))
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                assert!(volume(j.first.body.body()) < volume(first), "{what}: first");
                assert!(
                    volume(j.second.body.body()) < volume(second),
                    "{what}: second"
                );
                apart(&j, &what);
            }
        }
    }
}
