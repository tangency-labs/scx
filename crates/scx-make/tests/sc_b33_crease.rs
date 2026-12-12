// Written for solidcorex. Apache-2.0.
//! SolidCraft test of PF3018 batch B33 restated on [`scx_bodyq::continuity`] over an extrusion
//! of cubics, with no app session:
//!
//! - `a_crease_over_half_a_degree_is_visible_and_one_under_it_is_not`
//!   (`crates/kernel-solidcore/src/smooth_edges.rs`). A circle of eight cubics extruded, its
//!   first cubic's start tangent turned by `degrees`: the join there is a crease of that angle
//!   (the normals' angle, closed form), and the next join, where the turned cubic ends, stays G1
//!   but loses G2. SolidCraft draws a join when it is over its half degree (`ANGLE`); here the
//!   measured angle is held to `degrees` at 1, 0.2 and 1e-4, so that rule has the number it
//!   reads. The draw/hide flags (`shaded_edge_visible`) are SolidCraft's.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::disallowed_methods
)]

use core::f64::consts::TAU;

use scx_bodyq::{Continuity, ContinuityTolerances, Order, continuity};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn tol() -> ContinuityTolerances {
    ContinuityTolerances {
        gap: Length::from_mm(1e-6),
        angle: 0.5_f64.to_radians(),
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

/// The straight edges along z, with their x and y.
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

/// A circle of radius 10 of eight cubics, the first (from (10, 0)) with its first control point
/// moved so that its start tangent is turned `degrees` from the circle's, extruded 3.
fn creased(degrees: f64) -> Brep {
    let (r, n) = (10.0, 8);
    // Each arc spans `TAU / 8`; a cubic's handles are `4/3 tan(arc / 4)` of the radius long.
    let k = 4.0 / 3.0 * (TAU / 8.0 / 4.0).tan() * r;
    let at = |a: f64| p(r * a.cos(), r * a.sin());
    let tangent = |a: f64| p(-a.sin(), a.cos());
    let segs = (0..n)
        .map(|i| {
            let (a0, a1) = (TAU * f64::from(i) / 8.0, TAU * f64::from(i + 1) / 8.0);
            let (p0, p3) = (at(a0), at(a1));
            let (t0, t1) = (tangent(a0), tangent(a1));
            let mut p1 = p(p0.x + k * t0.x, p0.y + k * t0.y);
            let p2 = p(p3.x - k * t1.x, p3.y - k * t1.y);
            if i == 0 {
                // Turn the start tangent: the same height, moved along x by `height tan`.
                p1 = p(p1.x + (p1.y - p0.y) * degrees.to_radians().tan(), p1.y);
            }
            Segment::cubic(p0, p1, p2, p3)
        })
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(3.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// `a_crease_over_half_a_degree_is_visible_and_one_under_it_is_not`.
#[test]
fn a_crease_over_half_a_degree_is_visible_and_one_under_it_is_not() {
    for degrees in [1.0_f64, 0.2, 1e-4] {
        let body = creased(degrees);
        let walls = walls_edges(&body);
        assert_eq!(walls.len(), 8, "{degrees}: eight joins");
        let join = |x: f64, y: f64| {
            walls
                .iter()
                .find(|(_, at)| (at[0] - x).abs() < 1e-6 && (at[1] - y).abs() < 1e-6)
                .map(|(e, _)| *e)
                .unwrap()
        };
        // The crease, where cubic 7 ends and the turned cubic starts: the angle between the
        // walls' normals is the turn, closed form.
        let c = run(&body, join(10.0, 0.0));
        drop_is(&c, Order::G1, degrees.to_radians(), 1e-9);
        // Where the turned cubic ends the tangent still agrees (G1 within the half degree)
        // but the curvature does not: the cubic's handle moved, and with it its end's
        // curvature.
        let next = run(
            &body,
            join(10.0 * (TAU / 8.0).cos(), 10.0 * (TAU / 8.0).sin()),
        );
        drop_is(&next, Order::G1, 0.0, 1e-9);
        assert!(next.proved >= Some(Order::G1), "{degrees}: {next:?}");
        assert!(
            next.measured[Order::G2 as usize].bracket.lo > 0.0
                || next.measured[Order::G2 as usize].bracket.hi > 1e-9,
            "{degrees}: {next:?}"
        );
        // The other six joins are one smooth curve: the circle's own cubics, G2 all along.
        for i in 2..8 {
            let a = TAU * f64::from(i) / 8.0;
            let c = run(&body, join(10.0 * a.cos(), 10.0 * a.sin()));
            assert!(c.proved >= Some(Order::G2), "{degrees}: join {i}: {c:?}");
        }
    }
}
