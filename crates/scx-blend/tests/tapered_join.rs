// Written for solidcorex. Apache-2.0.
//! A loft from a circle to a long slot joined with a cone tapered off the same circle (row
//! PF7191; SolidCraft's `a_tapered_join_on_a_lofts_circular_end_is_one_body`).
//!
//! The loft's flat side walls and the cone share the circle, and at four points of it they
//! touch: there their second curve leaves the circle and climbs the wall. The Sample arm's
//! re-trace of a curve ending at such a point solved that end as a crossing, a double root
//! there, and set it up to `3.0e-4` from the node every other curve ends at, so the join was
//! refused (`AfterFoot`, a loose section) or kept the wall's curve as marched, known only to
//! `3.2e-4`. It is now that node.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::{Cx, Proofs, Scratch};
use scx_check::{Class, Scope, check};
use scx_make::Span;
use scx_make::loft::{Loft, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Corner, Region, Segment};
use scx_taper::{Taper, extrude};

use crate::sc::{frame, rel};
use crate::sc_taper_spline_pick::with_proofs;

/// The volume the two have in common, by quadrature apart from the kernel: at each height the
/// wall is the weighted mix of its two section curves, and its area within the cone's circle
/// is `1/2` the integral of `(P x P') min(1, R^2 / |P|^2)` round it, by Gauss points between
/// the outline's crossings of the circle. 16 and 32 points a piece agree to `1e-9` mm^3; the
/// same sum without the circle gives the loft's volume to 15 digits. solidcore on the same
/// two bodies: 6151107.197766229.
const COMMON: f64 = 6_151_107.197_766_226;
const HALF_ANGLE: f64 = 6.0;

const fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The volume to `1e-11` of itself, a tenth of the bar the tests hold it to.
fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// The world's axes at height `z` over `(x, 0)`.
fn at(x: f64, z: f64) -> Frame {
    frame([x, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn rim() -> Segment {
    Segment::circle_seamed_at(p(0.0, 0.0), 100.0, p(100.0, 0.0), Sense::Forward).unwrap()
}

/// The circle of radius 100 lofted to a slot 600 x 80 lifted 300.
fn walls(x: f64, cx: &mut Cx<'_>) -> Brep {
    let slot = vec![
        Segment::line(p(-300.0, -40.0), p(300.0, -40.0)),
        Segment::arc(
            p(300.0, 0.0),
            p(300.0, -40.0),
            p(300.0, 40.0),
            Sense::Forward,
        ),
        Segment::line(p(300.0, 40.0), p(-300.0, 40.0)),
        Segment::arc(
            p(-300.0, 0.0),
            p(-300.0, 40.0),
            p(-300.0, -40.0),
            Sense::Forward,
        ),
    ];
    let sections = [
        Section::new(at(x, 0.0), vec![rim()]),
        Section::new(at(x, 300.0), slot),
    ];
    loft(&sections, &Loft::new(), cx).unwrap().body
}

/// The loft's round end as an extrusion from it takes it: arcs between the loft's four
/// corners, their centre read back `off` beside the axis.
fn end_arcs(off: f64) -> Vec<Segment> {
    let (x, y) = (99.122_790_068_263_47, 13.216_372_009_101_777);
    let q = [p(-x, y), p(-x, -y), p(x, -y), p(x, y)];
    let next = q.iter().cycle().skip(1);
    q.iter()
        .zip(next)
        .map(|(&a, &b)| Segment::arc(p(off, 0.0), a, b, Sense::Forward))
        .collect()
}

/// `foot` extruded 600 up, leaning in by [`HALF_ANGLE`].
fn cone(x: f64, foot: Vec<Segment>, cx: &mut Cx<'_>) -> Brep {
    let foot = Region::new(foot, vec![], cx.doc.resolution()).unwrap();
    let tall = Span::new(Length::ZERO, Length::from_mm(600.0));
    let lean = Taper::new(HALF_ANGLE.to_radians(), Corner::Extend);
    extrude(&foot, &at(x, 0.0), tall, lean, cx).unwrap().body
}

const ALL: [BooleanOp; 3] = [BooleanOp::Intersect, BooleanOp::Union, BooleanOp::Subtract];

/// The cone off a whole circle of the loft's radius, its axis `by` beside the loft's.
fn cone_beside(by: f64, cx: &mut Cx<'_>) -> Brep {
    let foot = Segment::circle_seamed_at(p(by, 0.0), 100.0, p(100.0 + by, 0.0), Sense::Forward);
    cone(0.0, vec![foot.unwrap()], cx)
}

/// Each of `ops` Full clean at the quadrature's volume, with every edge known
/// within the resolution's zone (as marched the walls' second curves were known to `3.2e-4`).
fn holds(walls: &Brep, cone: &Brep, ops: &[BooleanOp], cx: &mut Cx<'_>) {
    let top = 100.0 - 600.0 * scx_num::fmath::tan(HALF_ANGLE.to_radians());
    let frustum = PI * 200.0 * (1e4 + 100.0 * top + top * top);
    assert!(rel(vol(cone), frustum) < 1e-9, "{}", vol(cone));
    let loft = vol(walls);
    for &op in ops {
        let want = match op {
            BooleanOp::Intersect => COMMON,
            BooleanOp::Union => loft + frustum - COMMON,
            BooleanOp::Subtract => loft - COMMON,
        };
        let got = boolean(walls, cone, op, cx).unwrap().body;
        let known = got
            .edges()
            .filter_map(|e| Some(e.accuracy()?.acc.length().mm()))
            .fold(0.0, f64::max);
        assert!(known <= cx.doc.resolution().zone().mm(), "{op:?} {known:e}");
        // Under Sample, as built: under Prove the cut leaves pairs beside the touches undecided.
        let report = check(&got, cx, Scope::Full).unwrap();
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{op:?}: {report:?}"
        );
        // An edge a zone (1e-5) off moves its two faces' parts by as much against each other:
        // what is left is of its square, under 1e-6 mm^3 over these 1300 mm of crossing.
        assert!(rel(vol(&got), want) < 1e-10, "{op:?} {} {want}", vol(&got));
    }
}

/// The call SolidCraft makes: refused before.
#[test]
fn a_cone_off_a_lofts_own_round_end_is_joined_common_and_cut() {
    with_proofs(Proofs::Sample, |cx| {
        let (w, c) = (walls(0.0, cx), cone(0.0, end_arcs(-5.471e-12), cx));
        holds(&w, &c, &ALL, cx);
    });
}

/// The cone off the whole circle: built before, its cut undecided by the Full check.
#[test]
fn a_cone_off_the_lofts_whole_circle_is_cut_out_of_it() {
    with_proofs(Proofs::Sample, |cx| {
        let (w, c) = (walls(0.0, cx), cone(0.0, vec![rim()], cx));
        holds(&w, &c, &[BooleanOp::Subtract], cx);
    });
}

/// Row PF7392: the cone's axis 3e-6 beside the loft's, so the two circles are apart within the
/// resolution and the node where the walls touch stands 5.7e-7 off each. Refused before
/// (`AfterFoot`, a loose section). The volume moves with the square of the shift: the
/// quadrature gives 6151107.197766218 here, 8e-9 less than at none. solidcore: 6151107.197766212.
#[test]
fn a_cone_beside_the_lofts_circle_within_the_resolution_is_common_with_it() {
    with_proofs(Proofs::Sample, |cx| {
        let (w, c) = (walls(0.0, cx), cone_beside(3e-6, cx));
        holds(&w, &c, &[BooleanOp::Intersect], cx);
    });
}

/// The same cone cut out of the loft: the walls' second curve ends at the touch and splits the
/// circle there, where the two faces change sides. Run on past it, the body had them in the
/// wrong order round the circle's arc.
#[test]
fn a_cone_beside_the_lofts_circle_within_the_resolution_is_cut_out_of_it() {
    with_proofs(Proofs::Sample, |cx| {
        let (w, c) = (walls(0.0, cx), cone_beside(3e-6, cx));
        holds(&w, &c, &[BooleanOp::Subtract], cx);
    });
}

#[test]
fn the_tapered_join_holds_two_metres_from_the_origin() {
    with_proofs(Proofs::Sample, |cx| {
        let (w, c) = (walls(2000.0, cx), cone(2000.0, end_arcs(-5.471e-12), cx));
        holds(&w, &c, &[BooleanOp::Union], cx);
    });
}

#[test]
fn the_tapered_join_holds_on_nurbs_walls() {
    with_proofs(Proofs::Sample, |cx| {
        let (w, c) = (walls(0.0, cx), cone(0.0, end_arcs(-5.471e-12), cx));
        let twin = |b: &Brep| nurbs_twin(b, &[]).unwrap().body;
        holds(&twin(&w), &twin(&c), &[BooleanOp::Union], cx);
    });
}

/// Under `Prove` the loft's cone on its corners' arcs builds too, and says what is not proved:
/// the walls' second curves are re-traced and sampled there as well, and recorded so, never as
/// a certified bound.
#[test]
fn under_prove_the_crossings_are_recorded_as_sampled() {
    with_proofs(Proofs::Prove, |cx| {
        let (w, c) = (walls(0.0, cx), cone(0.0, end_arcs(0.0), cx));
        let got = boolean(&w, &c, BooleanOp::Intersect, cx).unwrap().body;
        assert!(rel(vol(&got), COMMON) < 1e-10, "{}", vol(&got));
        let climbing: Vec<Basis> = got
            .edges()
            .filter_map(|e| {
                let a = e.accuracy()?;
                (a.acc.length().mm() > 1e-6).then_some(a.basis)
            })
            .collect();
        assert_eq!(climbing.len(), 4);
        assert!(
            climbing.iter().all(|b| matches!(b, Basis::Sampled { .. })),
            "{climbing:?}"
        );
    });
}
