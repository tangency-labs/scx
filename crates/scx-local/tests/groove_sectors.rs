// Written for solidcorex. Apache-2.0.
//! Overlapping sectors of one disc with a ball groove about its axis, joined (row `PF11590`). The
//! ball's face runs from the groove's rim to its lowest point, on the axis, where the sectors' two
//! sides meet. Where the first sector's piece of the ball reached the ball's seam, the second's
//! side was left in the joined face as a slit from the rim to that point.
//!
//! **Truth.** Pappus: the disc's half section, radius 20 and height 10, has `r^2 / 2` over its height
//! 2000, and the ball of radius 4 takes `4^3 / 3` of it; a sector `w` wide has `w` times the rest. The
//! joined body is the sector of the whole width, and has as many faces, edges and vertices as that
//! one cut from the disc in one piece.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Turn, revolve, sphere, torus};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The grooved disc from the angle `from`, `wide` round, in degrees. The ball's seam is at 0.
fn sector(from: f64, wide: f64, proofs: Proofs) -> Brep {
    let at = [(0.0, -10.0), (20.0, -10.0), (20.0, 0.0), (0.0, 0.0)].map(|(r, z)| Point2::new(r, z));
    let sides = (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    let turn = Turn::Partial {
        from: from.to_radians(),
        to: (from + wide).to_radians(),
    };
    let upright = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let ball = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    with(proofs, |cx| {
        let disc = revolve(&region, &upright, turn, cx).unwrap().body;
        let ball = sphere(&ball, Length::from_mm(4.0), cx).unwrap().body;
        boolean(&disc, &ball, BooleanOp::Subtract, cx).unwrap().body
    })
}

fn volume(wide: f64) -> f64 {
    wide.to_radians() * (2000.0 - 64.0 / 3.0)
}

fn assert_body(what: &str, body: &Brep, wide: f64) {
    assert_measured(what, body, volume(wide));
}

fn assert_measured(what: &str, body: &Brep, want: f64) {
    let (doc, settings, mut scratch, stop) = (
        Document::default(),
        Settings::new(),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, Scope::Full).unwrap().list;
    assert!(found.is_empty(), "{what}: {found:?}");
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let got = mass(
        body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    assert!(
        (got.volume - want).abs() <= 1e-9 * want,
        "{what}: {} for {want}",
        got.volume
    );
}

/// The sectors from `from` and `apart` further on, each `wide`, in both orders and modes: the union
/// is the sector over both in one piece, the common part and the difference are as wide as they are.
fn assert_joined(from: f64, wide: f64, apart: f64) {
    for proofs in BOTH {
        let [a, b] = [from, from + apart].map(|f| sector(f, wide, proofs));
        let one = sector(from, wide + apart, proofs);
        for (order, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
            for (op, left) in [
                (BooleanOp::Union, wide + apart),
                (BooleanOp::Intersect, wide - apart),
                (BooleanOp::Subtract, apart),
            ] {
                let what =
                    format!("{wide} from {from}, {apart} apart, {order}, {op:?}, {proofs:?}");
                let made = with(proofs, |cx| boolean(x, y, op, cx));
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).body;
                assert_body(&what, &made, left);
                if op == BooleanOp::Union {
                    let count = |b: &Brep| {
                        let points = b.vertices().count();
                        [b.faces().count(), b.edges().count(), points]
                    };
                    assert_eq!(count(&made), count(&one), "{what}: faces, edges, vertices");
                }
            }
        }
    }
}

/// The ball's seam inside the first sector (-5, -25), on a side of either (-20, -30, 0), clear of
/// both (40): the cut at the other's side goes wherever it lies.
#[test]
fn overlapping_sectors_with_a_ball_groove_join_wherever_its_seam_lies() {
    for from in [-50.0, -45.0, -30.0, -25.0, -20.0, -15.0, -5.0, 0.0, 40.0] {
        assert_joined(from, 30.0, 20.0);
    }
}

#[test]
fn sectors_of_other_widths_and_overlaps_join_too() {
    for (from, wide, apart) in [
        (-5.0, 10.0, 7.0),
        (-60.0, 90.0, 70.0),
        (-90.0, 170.0, 130.0),
        (-1.0, 30.0, 29.0),
    ] {
        assert_joined(from, wide, apart);
    }
}

/// Two sectors that overlap at both ends make the whole disc: the ball's face goes round, and keeps
/// one seam.
#[test]
fn sectors_that_close_the_disc_keep_the_ball_s_seam() {
    for proofs in BOTH {
        for from in [-100.0, -20.0, 0.0, 40.0] {
            let [a, b] = [from, from + 180.0].map(|f| sector(f, 200.0, proofs));
            for (order, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
                let what = format!("whole from {from}, {order}, {proofs:?}");
                let made = with(proofs, |cx| boolean(x, y, BooleanOp::Union, cx));
                assert_body(
                    &what,
                    &made.unwrap_or_else(|e| panic!("{what}: {e}")).body,
                    360.0,
                );
            }
        }
    }
}

/// A rod bent round the axis: a torus's wall, which closes both ways. Overlapping lengths of it make
/// one length wherever its seam along the bend lies.
#[test]
fn overlapping_lengths_of_a_bent_rod_join_wherever_its_seam_lies() {
    let bent = |from: f64, wide: f64, proofs| {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let ring = |cx: &mut Cx<'_>| {
            torus(&frame, Length::from_mm(20.0), Length::from_mm(4.0), cx)
                .unwrap()
                .body
        };
        // the wedge of a disc over the turn, its own sides clear of the ring but for the two ends
        let at =
            [(0.0, -9.0), (30.0, -9.0), (30.0, 9.0), (0.0, 9.0)].map(|(r, z)| Point2::new(r, z));
        let sides = (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect();
        let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
        let upright = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let turn = Turn::Partial {
            from: from.to_radians(),
            to: (from + wide).to_radians(),
        };
        with(proofs, |cx| {
            let wedge = revolve(&region, &upright, turn, cx).unwrap().body;
            let ring = ring(cx);
            boolean(&ring, &wedge, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        })
    };
    for proofs in BOTH {
        for from in [-30.0, -20.0, -5.0, 40.0] {
            let [a, b] = [from, from + 20.0].map(|f| bent(f, 30.0, proofs));
            for (order, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
                let what = format!("bent from {from}, {order}, {proofs:?}");
                let made = with(proofs, |cx| boolean(x, y, BooleanOp::Union, cx));
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).body;
                // Pappus: the rod's section by the length of its middle line
                assert_measured(
                    &what,
                    &made,
                    core::f64::consts::PI * 16.0 * 20.0 * 50f64.to_radians(),
                );
                assert_eq!(made.faces().count(), 3, "{what}: a wall and two ends");
            }
        }
    }
}

/// Two wedges of a ball that overlap at both ends make the whole ball: every edge lies inside the
/// joined face, which keeps one seam from pole to pole. Any grant short of the
/// least that suffices is told as used up, a stop as a stop.
#[test]
fn wedges_that_close_a_ball_keep_one_seam() {
    // cut from one ball, so both have its surface and its seam at 0
    let wedge = |from: f64, proofs| {
        let at = [(0.0, -9.0), (9.0, -9.0), (9.0, 9.0), (0.0, 9.0)].map(|(r, z)| Point2::new(r, z));
        let sides = (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect();
        let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
        let turn = Turn::Partial {
            from: from.to_radians(),
            to: (from + 200.0).to_radians(),
        };
        let upright = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let ball = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        with(proofs, |cx| {
            let block = revolve(&region, &upright, turn, cx).unwrap().body;
            let ball = sphere(&ball, Length::from_mm(4.0), cx).unwrap().body;
            boolean(&ball, &block, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        })
    };
    let want = 4.0 / 3.0 * core::f64::consts::PI * 64.0;
    for proofs in BOTH {
        for from in [-100.0, -20.0, 0.0, 40.0] {
            let [a, b] = [from, from + 180.0].map(|f| wedge(f, proofs));
            for (order, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
                let what = format!("ball from {from}, {order}, {proofs:?}");
                let made = with(proofs, |cx| boolean(x, y, BooleanOp::Union, cx));
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_measured(&what, &made.body, want);
                assert_eq!(made.body.faces().count(), 1, "{what}: one face");
                let granted = |limit: u64, stop: &Stop| {
                    let (doc, mut scratch) = (Document::default(), Scratch::new());
                    let settings = Settings::new().with_proofs(proofs).with_budget(limit);
                    boolean(
                        x,
                        y,
                        BooleanOp::Union,
                        &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace),
                    )
                };
                // the least grant that suffices
                let (mut short, mut least) = (0, 1 << 20);
                while least - short > 1 {
                    let half = short + (least - short) / 2;
                    match granted(half, &Stop::new()) {
                        Ok(_) => least = half,
                        Err(BooleanError::Exhausted { .. }) => short = half,
                        Err(e) => panic!("{what}: {half} units: {e}"),
                    }
                }
                assert!(
                    granted(least, &Stop::new()).is_ok(),
                    "{what}: {least} units"
                );
                for less in 1..=least.min(40) {
                    let got = granted(least - less, &Stop::new()).map(|_| ());
                    assert!(
                        matches!(got, Err(BooleanError::Exhausted { .. })),
                        "{what}: {less} short of {least}: {got:?}"
                    );
                }
                let stop = Stop::new();
                stop.set();
                let stopped = granted(least, &stop).map(|_| ());
                assert!(
                    matches!(stopped, Err(BooleanError::Cancelled)),
                    "{what}: {stopped:?}"
                );
            }
        }
    }
}
