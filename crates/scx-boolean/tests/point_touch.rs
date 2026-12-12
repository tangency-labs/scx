// Written for solidcorex. Apache-2.0.
//! An edge of one operand touching the inside of a face of the other at one point (PF3336,
//! tilt-review-1 F1).
//!
//! A block 20 x 20 x 10 and a cylinder of radius 2 and length 10, its axis along (1, 0, a)
//! from x 5, its end circle's lowest point on the block's top z = 10 (to within rounding, or
//! a hair under or over it): the cylinder rests on the top at that one point of its end rim
//! and leans up away from it. No pair of faces has a section there: the cap's plane meets the
//! top along a line that leaves the disc at the point, and the side wall's section with the
//! top ends at the rim. The point is held by stage 3 alone, the rim on one side, the top's
//! inside on the other.
//!
//! Before PF3336 the union came back as the two operands untouched, two shells meeting at a
//! point neither holds, which the Full check finds touching (`ShellsTouch`). The pin builds
//! the union as two solids sharing one vertex: the rim cut there and an isolated vertex inside
//! the top (9 faces, 16 edges, 11 vertices, check clean), as for a touch inside two faces
//! (BO25). scx now builds the same: the rim cut at the point and a lone vertex (a point loop on
//! a collapsed edge) in the top, Full clean. An exact contact removes nothing, so there is no
//! warning. The other operations keep one side (the block, the cylinder, nothing), as the pin.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

const R: f64 = 2.0;

fn top_block() -> Brep {
    block(
        &Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [20.0, 20.0, 10.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The cylinder leaning up at slope `a` from its end circle's lowest point, which stands at
/// `10 + lift` (`lift` 0 is the exact touch).
fn leaning(a: f64, lift: f64) -> Brep {
    let n = scx_num::fmath::hypot(a, 1.0);
    cylinder(
        &Frame::new(
            Point3::new(5.0, 10.0, 10.0 + R / n + lift),
            Vec3::new(1.0, 0.0, a),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(R),
        Length::from_mm(10.0 * n),
        &Document::default(),
    )
    .unwrap()
    .body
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

fn full_clean(b: &Brep, tag: &str) {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(r.is_clean(), "{tag}: {r:?}");
}

/// The lean and the lift of each case: the exact touch, the cases tilt-review-1 probed (the
/// rim's lowest point `a^2 r / 2` up at dip 0, and the dips under it it read as the touch), and
/// a steep lean.
const CASES: [(f64, f64); 7] = [
    (2e-6, 0.0),
    (2e-6, 4e-12),
    (2e-6, 4e-12 - 2e-11),
    (1e-5, 0.0),
    (1e-5, 1e-10),
    (1e-5, 1e-10 - 2e-11),
    (1e-1, 0.0),
];

#[test]
fn a_cylinder_resting_on_a_blocks_top_at_one_rim_point_unites_at_one_vertex() {
    let bx = top_block();
    for (a, lift) in CASES {
        let c = leaning(a, lift);
        let want = 4000.0 + PI * R * R * 10.0 * scx_num::fmath::hypot(a, 1.0);
        for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cylinder first")] {
            let tag = format!("a {a:e} lift {lift:e} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            assert!(
                done.report.warnings.is_empty(),
                "{tag}: {:?}",
                done.report.warnings
            );
            assert!(b.removed().is_empty(), "{tag}");
            // The pin's 9 faces, 16 edges and 11 vertices, and the lone vertex's collapsed
            // edge: one vertex at the touch, on the cut rim and alone in the top.
            assert_eq!(
                [b.faces().len(), b.edges().len(), b.vertices().count()],
                [9, 17, 11],
                "{tag}"
            );
            let lone: Vec<_> = b
                .edges()
                .filter(|e| e.start().id() == e.end().id() && e.fins().len() == 1)
                .collect();
            assert_eq!(lone.len(), 1, "{tag}");
            let at = lone[0].start().point();
            assert!(
                at.distance(Point3::new(
                    5.0 + R * a / scx_num::fmath::hypot(a, 1.0),
                    10.0,
                    10.0
                )) < 1e-5,
                "{tag}: {at:?}"
            );
            full_clean(b, &tag);
        }
    }
}

#[test]
fn a_cylinder_resting_on_a_blocks_top_at_one_rim_point_keeps_one_side_otherwise() {
    let bx = top_block();
    for (a, lift) in CASES {
        let c = leaning(a, lift);
        let vc = PI * R * R * 10.0 * scx_num::fmath::hypot(a, 1.0);
        for (x, y, op, want, order) in [
            (&bx, &c, BooleanOp::Subtract, 4000.0, "block less cylinder"),
            (&c, &bx, BooleanOp::Subtract, vc, "cylinder less block"),
            (&bx, &c, BooleanOp::Intersect, 0.0, "block first"),
            (&c, &bx, BooleanOp::Intersect, 0.0, "cylinder first"),
        ] {
            let tag = format!("a {a:e} lift {lift:e} {op:?} {order}");
            let done = boolean(x, y, op, &mut PlainCx::new().cx(&Document::default()))
                .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert!(done.report.warnings.is_empty(), "{tag}");
            if want == 0.0 {
                assert_eq!(b.faces().len(), 0, "{tag}: empty");
                continue;
            }
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1, "{tag}");
            // the operand kept as it is: no vertex at the touch
            let faces = if op == BooleanOp::Subtract && want == 4000.0 {
                6
            } else {
                3
            };
            assert_eq!(b.faces().len(), faces, "{tag}");
            assert!(
                b.edges()
                    .all(|e| e.start().id() != e.end().id() || e.fins().len() != 1),
                "{tag}"
            );
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            full_clean(b, &tag);
        }
    }
}
