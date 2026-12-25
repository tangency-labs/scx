// Written for solidcorex. Apache-2.0.
//! brep-bench's `tangent/half-balls-overlapping`: the upper half of a ball (radius 5, axis
//! `z`) united with the half of the same ball on the side `x > 0`, made about the `x` axis
//! (its poles and seam elsewhere). The two sphere faces are one surface whose uv map into each
//! other by a rotation, which the closed forms leave to the general intersector; the pair is
//! read as one sphere instead (`one_sphere::one_sphere`), its region placed by points inside
//! both faces and outlined by their own edges. The union is three quarters of the ball,
//! `pi r^3`; the pin gives 392.6990816987242.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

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

fn op(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, which, &mut cx)
        .unwrap_or_else(|e| panic!("{which:?}: {e}"))
        .body;
    scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused)
        .unwrap_or_else(|e| panic!("{which:?}: contract {e:?}"));
    body
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame, size, &doc).unwrap().body
}

fn ball(z: Vec3, x: Vec3, doc: Document) -> Brep {
    let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
    sphere(&frame, Length::from_mm(5.0), &doc).unwrap().body
}

/// Either way round, the union is three quarters of the ball.
#[test]
fn half_balls_overlapping_unite_into_three_quarters() {
    let doc = Document::default();
    let top = op(
        &ball(Vec3::Z, Vec3::X, doc),
        &cuboid([-6.0, -6.0, -6.0], [6.0, 6.0, 0.0], doc),
        BooleanOp::Subtract,
        doc,
    );
    let side = op(
        &ball(Vec3::X, Vec3::Y, doc),
        &cuboid([-6.0, -6.0, -6.0], [0.0, 6.0, 6.0], doc),
        BooleanOp::Subtract,
        doc,
    );
    let want = PI * 125.0;
    for (a, b) in [(&top, &side), (&side, &top)] {
        let union = op(a, b, BooleanOp::Union, doc);
        let got = volume(&union);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got}, want {want}"
        );
    }
}
