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
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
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
    circle(1.0, 0.0)
}

/// The circle of radius 100 `k`, its centre at `by`.
fn circle(k: f64, by: f64) -> Segment {
    let r = 100.0 * k;
    Segment::circle_seamed_at(p(by, 0.0), r, p(r + by, 0.0), Sense::Forward).unwrap()
}

/// The circle of radius 100 lofted to a slot 600 x 80 lifted 300.
fn walls(x: f64, cx: &mut Cx<'_>) -> Brep {
    walls_of(1.0, x, cx)
}

/// [`walls`] at `k` times the size.
fn walls_of(k: f64, x: f64, cx: &mut Cx<'_>) -> Brep {
    let p = |x: f64, y: f64| p(k * x, k * y);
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
        Section::new(at(x, 0.0), vec![circle(k, 0.0)]),
        Section::new(at(x, 300.0 * k), slot),
    ];
    loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
        .unwrap()
        .body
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
    cone_of(1.0, x, foot, cx)
}

/// `foot` extruded 600 `k` up, leaning in by [`HALF_ANGLE`].
fn cone_of(k: f64, x: f64, foot: Vec<Segment>, cx: &mut Cx<'_>) -> Brep {
    let foot = Region::new(foot, vec![], cx.doc.resolution()).unwrap();
    let tall = Span::new(Length::ZERO, Length::from_mm(600.0 * k));
    let lean = Taper::new(HALF_ANGLE.to_radians(), Corner::Extend);
    extrude(&foot, &at(x, 0.0), tall, lean, cx).unwrap().body
}

const ALL: [BooleanOp; 3] = [BooleanOp::Intersect, BooleanOp::Union, BooleanOp::Subtract];

/// The cone off a whole circle of the loft's radius, its axis `by` beside the loft's.
fn cone_beside(by: f64, cx: &mut Cx<'_>) -> Brep {
    cone(0.0, vec![circle(1.0, by)], cx)
}

/// Each of `ops` Full clean at the quadrature's volume, with every edge known
/// within the resolution's zone (as marched the walls' second curves were known to `3.2e-4`).
fn holds(walls: &Brep, cone: &Brep, ops: &[BooleanOp], cx: &mut Cx<'_>) {
    let zone = cx.doc.resolution().zone().mm();
    holds_at(1.0, zone, walls, cone, ops, cx);
}

/// [`holds`] at `k` times the size, with every edge known within `bar`.
fn holds_at(k: f64, bar: f64, walls: &Brep, cone: &Brep, ops: &[BooleanOp], cx: &mut Cx<'_>) {
    let common = COMMON * k * k * k;
    let top = 100.0 - 600.0 * scx_num::fmath::tan(HALF_ANGLE.to_radians());
    let frustum = PI * 200.0 * (1e4 + 100.0 * top + top * top) * k * k * k;
    assert!(rel(vol(cone), frustum) < 1e-9, "{}", vol(cone));
    let loft = vol(walls);
    for &op in ops {
        let want = match op {
            BooleanOp::Intersect => common,
            BooleanOp::Union => loft + frustum - common,
            BooleanOp::Subtract => loft - common,
        };
        println!("{op:?}");
        let got = boolean(walls, cone, op, cx).unwrap().body;
        let known = got
            .edges()
            .filter_map(|e| Some(e.accuracy()?.acc.length().mm()))
            .fold(0.0, f64::max);
        assert!(known <= bar, "{op:?} {known:e}");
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

/// Row PF7452: the cone's axis a whole resolution beside the loft's, so the loft's circle stands
/// up to that off the cone's wall. It is on both walls to there, and is the curve the two cross
/// in. Refused before (`Pcurve`): the circle past half the resolution was no such curve.
#[test]
fn a_cone_a_whole_resolution_beside_the_lofts_circle_is_common_with_it_and_joined() {
    with_proofs(Proofs::Sample, |cx| {
        let (w, c) = (walls(0.0, cx), cone_beside(1e-5, cx));
        holds(&w, &c, &[BooleanOp::Intersect, BooleanOp::Union], cx);
    });
}

/// Row PF7452 at a tenth and at three tenths of the size, the cone to either side by as much as
/// before: the curves then run a tenth as far off the circle. The loft's corner meets the cone
/// past the resolution of the circle (8e-6), the walls' second curve is taken into the circle in
/// one step past both its touches (8.5e-6), and the circle is on the cone for a part of its
/// length (1.3e-5).
#[test]
fn a_small_cone_beside_the_lofts_circle_is_common_with_it_and_joined() {
    with_proofs(Proofs::Sample, |cx| {
        for (k, by, op, bar) in [
            (0.1, 8e-6, BooleanOp::Intersect, 1e-5),
            (0.1, -8.5e-6, BooleanOp::Union, 1e-5),
            (0.1, 1.3e-5, BooleanOp::Intersect, 1e-5),
            (0.3, -7e-6, BooleanOp::Union, AS_BEFORE),
        ] {
            println!("{k} of the size, {by:e} aside");
            let (w, c) = small(k, by, cx);
            holds_at(k, bar, &w, &c, &[op], cx);
        }
    });
}

/// The same on NURBS walls, both operands.
#[test]
fn a_small_cone_beside_the_lofts_circle_is_common_with_it_and_joined_on_nurbs_walls() {
    with_proofs(Proofs::Sample, |cx| {
        for (by, op, bar) in [
            (9e-6, BooleanOp::Intersect, 1e-5),
            (-7e-6, BooleanOp::Union, AS_BEFORE),
        ] {
            println!("{by:e} aside");
            let (w, c) = small(0.1, by, cx);
            let twin = |b: &Brep| nurbs_twin(b, &[]).unwrap().body;
            holds_at(0.1, bar, &twin(&w), &twin(&c), &[op], cx);
        }
    });
}

/// Under `Prove` the circle stands for the section to half the resolution only: with it for the
/// curve past that, the walls' second curve ended at a touch no span is proved at.
#[test]
fn a_small_cone_beside_the_lofts_circle_is_joined_under_prove() {
    with_proofs(Proofs::Prove, |cx| {
        let (w, c) = small(0.1, 1.3e-5, cx);
        holds_at(0.1, 1e-5, &w, &c, &[BooleanOp::Union], cx);
    });
}

/// How well every edge is known 7e-6 aside: `1.1e-5`, as it was before the circle stood for the
/// section past half the resolution.
const AS_BEFORE: f64 = 1.2e-5;

/// The loft at `k` times the size, and the cone `by` beside it.
fn small(k: f64, by: f64, cx: &mut Cx<'_>) -> (Brep, Brep) {
    let foot = vec![circle(k, by)];
    (walls_of(k, 0.0, cx), cone_of(k, 0.0, foot, cx))
}

/// The same cone cut out of the loft leaves a part of the loft thinner than the resolution beside
/// the circle, which no rule here takes off rightly yet (row PF7964): it is refused, or clean.
/// With the circle for the curve the walls crossed beside it; traced beside it, they stood in
/// the wrong order round it.
#[test]
fn a_cone_a_whole_resolution_beside_the_lofts_circle_is_never_cut_out_of_it_wrong() {
    with_proofs(Proofs::Sample, |cx| {
        let (w, c) = (walls(0.0, cx), cone_beside(1e-5, cx));
        if let Ok(cut) = boolean(&w, &c, BooleanOp::Subtract, cx) {
            let report = check(&cut.body, cx, Scope::Full).unwrap();
            assert!(report.is_clean(), "{report:?}");
        }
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

/// The least of it, with no net (found by row PF8448): a straight post and the cone off its circle, a
/// little beside it. The cone's foot passes the box of the post's flat foot by its start, for
/// `sqrt(2 R by)` to either side, and is on that foot all the same: the common body has the one
/// vertex there, the circle's own. It had a second where the circle came back into the box.
#[test]
fn a_cone_beside_a_post_is_not_cut_where_its_circle_passes_the_posts_box() {
    for mode in [Proofs::Sample, Proofs::Prove] {
        with_proofs(mode, |cx| {
            for (k, by) in [(1.0, 7e-6), (1.0, 1e-5), (0.1, 9e-6), (0.1, -9e-6)] {
                let r = 100.0 * k;
                let foot = Region::new(vec![circle(k, 0.0)], vec![], cx.doc.resolution()).unwrap();
                let tall = Span::new(Length::ZERO, Length::from_mm(3.0 * r));
                let post = scx_make::extrude(&foot, &at(0.0, 0.0), tall, cx).unwrap();
                let cone = cone_of(k, 0.0, vec![circle(k, by)], cx);
                let got = boolean(&post.body, &cone, BooleanOp::Intersect, cx)
                    .unwrap()
                    .body;
                let start = Point3::new(r, 0.0, 0.0);
                let near = 2.0 * (2.0 * r * by.abs()).sqrt();
                let there = got.vertices().filter(|v| v.point().distance(start) < near);
                assert_eq!(there.count(), 1, "{mode:?} {k} {by:e}");
                // the cone to the post's height, but for what stands past the post: of `by` squared
                let top = r - 3.0 * r * scx_num::fmath::tan(HALF_ANGLE.to_radians());
                let want = PI * r * (r * r + r * top + top * top);
                assert!(rel(vol(&got), want) < 1e-10, "{} {want}", vol(&got));
                assert!(check(&got, cx, Scope::Full).unwrap().is_clean());
            }
        });
    }
}
