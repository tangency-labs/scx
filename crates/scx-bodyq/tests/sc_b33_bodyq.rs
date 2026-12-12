// Written for solidcorex. Apache-2.0.
//! SolidCraft tests of PF3018 batch B33 restated on [`scx_bodyq::continuity`], with no app
//! session. Both are display or app rules over a kernel measure; the measure is what is held
//! here, against closed forms.
//!
//! - `a_target_that_jumps_in_curvature_supplies_only_g1`
//!   (`crates/kernel-solidcore/src/matchsurf_tests.rs`). SolidCraft's Surface Match refuses G2
//!   against a target that "only supplies g1": a cylinder's wall (radius 10) stitched to the
//!   plane tangent to it. The kernel fact is the seam's order: G1 proved, G2 refuted, the
//!   curvature jumping by `1/R`; the plain cylinder's seam is G4. The trial search and the
//!   words of the refusal are the app's (`matchsurf.rs` stays in SolidCraft, 12-06 ruling);
//!   `scx_nurbs_surface::matching` has its own tests for the match itself.
//!
//! The second test of the batch (`a_crease_over_half_a_degree...`) is in scx-make's
//! `sc_b33_crease.rs`, which can build the extruded cubics.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common::{deg, doc, extruded, seams};
use scx_bodyq::{Continuity, ContinuityTolerances, Limit, Order, continuity};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_testkit::bodies::made::cylinder;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn tol() -> ContinuityTolerances {
    ContinuityTolerances {
        gap: Length::from_mm(1e-6),
        angle: deg(0.5),
        curvature: 1e-6,
        curvature_rate: 1e-6,
        curvature_accel: 1e-6,
    }
}

fn run(body: &Brep, e: EdgeId) -> Continuity {
    continuity(body, e, &tol(), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[track_caller]
fn drop_is(c: &Continuity, order: Order, want: f64, slack: f64) {
    let d = c.measured[order as usize].bracket;
    assert!(
        d.lo <= want + slack && d.hi >= want - slack,
        "{order:?}: {d:?} vs {want}"
    );
}

/// The vertical edges (both ends on the wall's seam lines: a straight edge along z), by their
/// middle point's x and y.
fn walls_edges(body: &Brep) -> Vec<(EdgeId, [f64; 2])> {
    body.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { .. } = e.shape() else {
                return None;
            };
            let (a, b) = (e.start().point(), e.end().point());
            ((a.z - b.z).abs() > 1.0 && (a.x - b.x).abs() < 1e-9 && (a.y - b.y).abs() < 1e-9)
                .then(|| (e.id(), [a.x, a.y]))
        })
        .collect()
}

/// `a_target_that_jumps_in_curvature_supplies_only_g1`.
#[test]
fn a_target_that_jumps_in_curvature_supplies_only_g1() {
    // The wall of radius 10 meeting the plane tangent to it at (10, 0), and the plane's far
    // corners, which are square. Extruded 30 high as the SolidCraft target.
    let (body, _) = extruded(
        vec![
            Segment::line(p(10.0, -8.0), p(10.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(-10.0, 0.0), Sense::Forward),
            Segment::line(p(-10.0, 0.0), p(-10.0, -8.0)),
            Segment::line(p(-10.0, -8.0), p(10.0, -8.0)),
        ],
        30.0,
    );
    let edges = walls_edges(&body);
    let on_seam = |x: f64, y: f64| {
        edges
            .iter()
            .find(|(_, at)| (at[0] - x).abs() < 1e-9 && (at[1] - y).abs() < 1e-9)
            .map(|(e, _)| *e)
            .unwrap()
    };
    // Both seams of the wall with the plane's sides: tangent, the curvature jumping by 1/R.
    for e in [on_seam(10.0, 0.0), on_seam(-10.0, 0.0)] {
        let c = run(&body, e);
        assert_eq!(c.proved, Some(Order::G1), "{c:?}");
        assert!(
            matches!(
                c.limit,
                Some(Limit::Refuted {
                    order: Order::G2,
                    ..
                })
            ),
            "{c:?}"
        );
        drop_is(&c, Order::G1, 0.0, 1e-9);
        drop_is(&c, Order::G2, 0.1, 1e-9);
    }
    // The plain cylinder, whose two wall faces are the same surface, holds every order.
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(10.0),
        Length::from_mm(30.0),
        &doc(),
    )
    .unwrap();
    let [seam] = seams(&m.body).try_into().unwrap();
    let c = run(&m.body, seam);
    assert_eq!(c.proved, Some(Order::G4), "{c:?}");
    assert!(c.limit.is_none(), "{c:?}");
}
