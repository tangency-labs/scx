// Written for solidcorex. Apache-2.0.
//! The mass of a small body far out costs what it does at the origin (PF10174, issue 771).
//!
//! A ball of radius 0.1 has a bore of radius 0.05 cut through it, its axis along z and 0.04998
//! from the ball's centre: a wall 2e-5 thick is left (Viviani's window). A hundred thousand of
//! its sizes out, the sphere's face was integrated where it stands: its points round there far
//! above what the accuracy asks, the first attempt gave up, and the next ran 64 million
//! evaluations against half a million at the origin. Read about its own reference it takes the
//! same work wherever it lies, and owes no retry.
//!
//! The volume in closed form, about the ball's centre: the bore's wall stands `p(s) = c cos s +
//! sqrt(a^2 - c^2 sin^2 s)` from it at the angle `s`, and what is cut is the integral of
//! `(2 / 3) (R^3 - (R^2 - p^2)^1.5)` over a turn: 2.983017675205465e-3 is left (Gauss's rule on
//! 400 and on 1,600 pieces, to all these digits).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const VOLUME: f64 = 2.983_017_675_205_465e-3;

fn window(o: [f64; 3]) -> Brep {
    let doc = Document::default();
    let at = |x: f64, z: f64| {
        let origin = Point3::new(o[0] + x, o[1], o[2] + z);
        Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
    };
    let mm = Length::from_mm;
    let ball = made::sphere(&at(0.0, 0.0), mm(0.1), &doc).unwrap().body;
    let bore = made::cylinder(&at(0.04998, -0.15), mm(0.05), mm(0.3), &doc)
        .unwrap()
        .body;
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&ball, &bore, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

#[test]
fn a_far_window_costs_what_it_does_at_the_origin() {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    // the most the volume may state: what it stated before, by the retry where it is far
    for (d, most) in [(0.0, 1.71e-11), (1e4, 5.19e-11), (1e5, 1.28e-10)] {
        let body = window([d, -2.0 * d, 0.5 * d]);
        // twice what it takes at the origin
        let mut budget = Budget::new(1_100_000);
        let m = mass(&body, &spec, &mut Scratch::new(), &mut budget, &Stop::new())
            .unwrap_or_else(|e| panic!("{d:e}: {e:?}"));
        assert_eq!(m.owed, None, "{d:e}");
        // the two makers' frames each round by half of 2^-35 at most, which moves the thin
        // wall by that against its 2e-5; the area it cuts is under 0.07
        let placed = if d == 0.0 { 0.0 } else { 0.07 * 3e-11 };
        let miss = (m.volume - VOLUME).abs();
        assert!(
            miss <= m.error.volume + placed,
            "{d:e}: miss {miss:e}, stated {:e}",
            m.error.volume
        );
        assert!(m.error.volume <= most, "{d:e}: {:e}", m.error.volume);
    }
}
